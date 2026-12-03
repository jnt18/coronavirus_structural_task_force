"""MolProbity all-atom clashscore validation for one model.

Follows the defaults of the ``phenix.clashscore`` / ``phenix.molprobity``
releases that produced the original Task Force results (cctbx 2021):
existing hydrogens are discarded and rebuilt, histidine protonation states
are optimised, and Asn/Gln/His side chains are not flipped (legacy
``reduce -oh -his -flip -keep -allalt -pen9999``). Current cctbx uses
Reduce2/Probe2 instead of the legacy programs; see
docs/source/tfvp/validate/phenix_replication.md for how the numbers compare.
"""

import contextlib
import io
from pathlib import Path

from tfvp.validate.base import Entry, chem_data_missing, Metric, ValidationStep



def reduce2_probe_parameters():
    """Reduce2's current default scoring for hydrogen optimisation.

    Returns:
        The ``probe`` scope of Reduce2's default parameters.

    mmtbx.reduce.Optimizers._philLike (a test helper) still has the pre-2025
    weights (bump 10, H-bond 4) with a 0.25 A probe radius, a combination
    Reduce2 notes breaks hydrogen bonds (cctbx issue #1072). Reduce2's own
    defaults (bump 100, H-bond 40) reproduced the legacy clashscores better.
    """
    from libtbx.phil import parse
    from mmtbx.programs.reduce2 import Program

    return parse(Program.master_phil_str).extract().probe


def add_hydrogens(model, *, do_flips=False, nuclear=False, with_report=False, preference_magnitude=1.0):
    """Rebuild hydrogens as the legacy clashscore did, using Reduce2.

    clashscore2's own hydrogen addition creates no flip movers unless flips
    are allowed, so every histidine keeps both HD1 and HE2. Here flip movers
    are always created; without ``do_flips`` they are held in place, which
    still lets Reduce2 choose each histidine's protonation state.

    Args:
        model: mmtbx model manager; its hydrogens are replaced.
        do_flips: Allow Asn/Gln/His flips (legacy ``reduce -BUILD``/``-flip``).
        nuclear: Use nuclear instead of electron-cloud X-H distances.
        with_report: Also return Reduce2's optimiser report.
        preference_magnitude: Scale of Reduce2's preference energies. At the
            default 1, a histidine often keeps both HD1 and HE2 (that form
            is penalised by only 0.05); 9999, Reduce2's documented ``-noflip``
            setting, gives the single forms legacy reduce chose but also locks
            rotatable groups such as Lys NH3.

    Returns:
        The re-processed model with hydrogens, or ``(model, report)`` when
        ``with_report`` is true.
    """
    from mmtbx.hydrogens.reduce_hydrogen import place_hydrogens
    from mmtbx.model import manager as model_manager
    from mmtbx.reduce.Optimizers import Optimizer

    with contextlib.redirect_stdout(io.StringIO()):
        placer = place_hydrogens(
            model=model,
            use_neutron_distances=nuclear,
            n_terminal_charge="residue_one",
            exclude_water=True,
            stop_for_unknowns=False,
            keep_existing_H=False,
        )
        placer.run()
        model = placer.get_model()
        optimizer = Optimizer(
            reduce2_probe_parameters(),
            True,
            model,
            modelIndex=None,
            flipStates="" if do_flips else _unflipped_states(model),
            preferenceMagnitude=preference_magnitude,
            fillAtomDump=False,
        )
    # Re-process without restraints, as clashscore2 does after optimising.
    model.get_hierarchy().sort_atoms_in_place()
    model.get_hierarchy().atoms().reset_serial()
    params = model_manager.get_default_pdb_interpretation_params()
    interpretation = params.pdb_interpretation
    interpretation.allow_polymer_cross_special_position = True
    interpretation.clash_guard.nonbonded_distance_threshold = None
    interpretation.use_neutron_distances = nuclear
    interpretation.proceed_with_excessive_length_bonds = True
    interpretation.disable_uc_volume_vs_n_atoms_check = True
    interpretation.flip_symmetric_amino_acids = False
    model.process(make_restraints=False, pdb_interpretation_params=params)
    return (model, optimizer.getInfo()) if with_report else model


def _unflipped_states(model) -> str:
    """Reduce2 ``flipStates`` that hold every Asn/Gln/His in its deposited orientation.

    This is the exact equivalent of legacy ``reduce -NOFLIP``/``-pen9999``:
    Reduce2 then creates placement-only movers, which still choose each
    histidine's protonation state but never flip. The alternatives are both
    wrong: ``non_flip_preference=9999`` also blocks the protonation choice
    (every His keeps HD1 and HE2), and ``preference_magnitude=9999`` (Reduce2's
    documented ``-noflip`` mapping) also locks rotatable groups such as Lys NH3.
    """
    states = []
    for chain in model.get_hierarchy().models()[0].chains():
        for group in chain.residue_groups():
            for conformer in group.atom_groups():
                if conformer.resname in ("ASN", "GLN", "HIS"):
                    states.append("0 {} {} {} {}{} Unflipped".format(
                        conformer.altloc.strip() or ".", chain.id, conformer.resname,
                        group.resseq_as_int(), group.icode.strip()))
    return ",".join(states)


def run_clashscore(
    data_manager,
    *,
    keep_hydrogens=False,
    do_flips=False,
    nuclear=False,
    fast=False,
    condensed_probe=True,
):
    """Probe2 clashscore with phenix.clashscore's hydrogen handling.

    Args:
        data_manager: ``iotbx.data_manager.DataManager`` holding the model.
        keep_hydrogens: Keep hydrogens already in the model instead of
            rebuilding them (only if it has any).
        do_flips: Allow Asn/Gln/His flips while adding hydrogens.
        nuclear: Use nuclear instead of electron-cloud X-H distances.
        fast: Only compute the score, not the clash list.
        condensed_probe: Use Probe2's condensed output.

    Returns:
        A ``mmtbx.validation.clashscore2.clashscore2`` result.
    """
    from iotbx.data_manager import DataManager
    from mmtbx.validation.clashscore2 import clashscore2

    model = data_manager.get_model()
    has_hydrogens = model.get_hierarchy().atoms().extract_element().strip().count("H") > 0
    if not (keep_hydrogens and has_hydrogens):
        data_manager = DataManager()
        data_manager.add_model("hydrogenated", add_hydrogens(model, do_flips=do_flips, nuclear=nuclear))
    return clashscore2(
        probe_parameters=reduce2_probe_parameters(),
        data_manager=data_manager,
        keep_hydrogens=True,  # hydrogens are already in place
        nuclear=nuclear,
        fast=fast,
        condensed_probe=condensed_probe,
    )


class ClashscoreStep(ValidationStep):
    """Calculate the all-atom clashscore and save its text report.

    Options: ``keep_hydrogens`` (default False: rebuild hydrogens),
    ``do_flips`` (default False: no Asn/Gln/His flips), ``nuclear``, ``fast``.
    """

    name = "clashscore"

    @classmethod
    def missing_requirements(cls) -> str | None:
        return chem_data_missing()
    metrics = {"clashscore": Metric("Clashscore", better="lower")}

    def output_dir(self, entry: Entry) -> Path:
        return entry.molprobity_dir

    def target(self, entry: Entry) -> Path:
        return entry.molprobity_dir / "clashscore.txt"

    def execute(self, entry: Entry):
        from iotbx.data_manager import DataManager

        data_manager = DataManager()
        data_manager.process_model_file(str(entry.model_path))
        result = run_clashscore(
            data_manager,
            keep_hydrogens=self.options.get("keep_hydrogens", False),
            do_flips=self.options.get("do_flips", False),
            nuclear=self.options.get("nuclear", False),
            fast=self.options.get("fast", False),
        )
        self.target(entry).write_text(self._format_report(result, entry.model_path) + "\n")
        entry.results[self.name] = result
        return result

    def summarize(self, entry: Entry, result) -> dict:
        return {
            "report": entry.rel(self.target(entry)),
            "clashscore": float(result.get_clashscore()),
        }

    def _format_report(self, result, model_path):
        """Text in the layout of the original ``phenix.clashscore`` output."""
        distances = "nuclear" if self.options.get("nuclear", False) else "electron cloud"
        lines = [f"Using {distances} x-H distances and vdW radii", "",
                 "Adding H/D atoms with Reduce2...", "", "Bad Clashes >= 0.4 Angstrom:"]
        lines.extend(clash.format_old() for clash in result.results)
        lines.append(f"clashscore = {result.get_clashscore():.2f}")
        return "\n".join(lines)
