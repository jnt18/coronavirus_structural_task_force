"""Hydrogenated model (``{id}.H.pdb``) for one structure.

Replaces ``phenix.reduce -NOFLIP $c.pdb`` from the original
``run_molprobity.sh`` with Reduce2, run in-process. Hydrogens are rebuilt,
each histidine's protonation state is chosen and Asn/Gln/His are not flipped.
Reduce2's documented ``-noflip`` setting (``preference_magnitude=9999``) is
used because it reproduces the histidine forms of the original files (5rvt:
identical); it also keeps rotatable groups near their preferred angles, so a
few other hydrogens sit differently than legacy reduce would place them.
"""

from __future__ import annotations

from pathlib import Path

from cstf.validate.base import Entry, chem_data_missing, ValidationStep
from cstf.validate.phenix_replication.clashscore import add_hydrogens

NOFLIP_PREFERENCE_MAGNITUDE = 9999.0


class ReduceStep(ValidationStep):
    """Write the model with hydrogens added, like ``reduce -NOFLIP``."""

    name = "reduce"

    @classmethod
    def missing_requirements(cls) -> str | None:
        return chem_data_missing()

    def output_dir(self, entry: Entry) -> Path:
        return entry.molprobity_dir

    def target(self, entry: Entry) -> Path:
        return entry.molprobity_dir / f"{entry.pdb_id}.H.pdb"

    def execute(self, entry: Entry) -> Path:
        from iotbx.data_manager import DataManager

        data_manager = DataManager()
        data_manager.process_model_file(str(entry.model_path))
        model = add_hydrogens(data_manager.get_model(), preference_magnitude=NOFLIP_PREFERENCE_MAGNITUDE)
        self.target(entry).write_text(model.model_as_pdb())
        return self.target(entry)

    def summarize(self, entry: Entry, result: Path) -> dict:
        return {"model": entry.rel(result)}
