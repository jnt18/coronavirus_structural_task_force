"""
clashscore.py

Open-source replacement for `phenix.clashscore`, built directly on the
mmtbx.validation.clashscore API (the same code phenix.clashscore calls).

Computes the MolProbity all-atom clashscore for a PDB/mmCIF model:
the number of serious steric clashes (>0.4 Angstrom overlap between
non-bonded atoms) per 1000 atoms.

Uses the integrated CCTBX Probe2 implementation; no external `probe`
executable is required.

Usage:
    python clashscore2.py model.pdb
    python clashscore2.py model.pdb --out clashscore.txt

As a library:
    from clashscore2 import run_clashscore
    result = run_clashscore("model.pdb")s
    print(result.get_clashscore())
"""

import argparse

from iotbx.data_manager import DataManager

from mmtbx.reduce.Optimizers import _philLike
from mmtbx.validation.clashscore2 import clashscore2

<<<<<<< Updated upstream
=======
from cstf.validate.base import Entry, chem_data_missing, Metric, ValidationStep
>>>>>>> Stashed changes

def run_clashscore(model_path, nuclear=False, keep_hydrogens=False, fast=False):

    data_manager = DataManager()
    data_manager.process_model_file(model_path)

    # clashscore2 passes this object to mmtbx.reduce.Optimizers.Optimizer
    # when hydrogens need to be placed and optimized.
    probe_parameters = _philLike()

    result = clashscore2(
        probe_parameters=probe_parameters,
        data_manager=data_manager,
        keep_hydrogens=keep_hydrogens,
        nuclear=nuclear,
        fast=fast,
        condensed_probe=True,
    )
    return result


def format_report(result, model_path):

    lines = []

    lines.append("clashscore analysis for {}".format(model_path))
    lines.append("-" * 60)
    lines.append("")

    lines.append("Bad Clashes >= 0.4 Angstrom:")

    for clash in result.results:
        lines.append(clash.format_old())

    lines.append("clashscore = {:.2f}".format(result.get_clashscore()))

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description="Calculate clashscore using CCTBX/mmtbx Probe2"
    )
    parser.add_argument("model", help="Input PDB file")
    parser.add_argument("--nuclear", action="store_true")
    parser.add_argument("--keep-hydrogens", action="store_true")
    parser.add_argument("--fast", action="store_true")

    args = parser.parse_args()

    result = run_clashscore(
        model_path=args.model,
        nuclear=args.nuclear,
        keep_hydrogens=args.keep_hydrogens,
        fast=args.fast,
    )

    print(f"Clashscore: {result.clashscore}")


<<<<<<< Updated upstream
if __name__ == "__main__":
    main()
=======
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
>>>>>>> Stashed changes
