"""Run the validation steps over a batch of entries.

The original pipeline was a set of shell scripts in ``utils/validate_pipline``
(``get_pdb_redo.sh``, ``run_xtriage.sh``, ``run_cablam.sh``,
``run_molprobity.sh``, ...) that each walked ``pdb/*/*/*`` and ran Phenix and
locally installed tools. Here each validation is a
``ValidationStep`` (see ``base.py``):

    step          output in {path_in_repo}/                            applies to
    pdb_redo      validation/pdb-redo/                                 X-ray
    auspex        validation/auspex/amplitudes.jpg, intensities.jpg    X-ray
    haruspex      validation/haruspex/                                 EM
    em_map_fit    validation/em_validation/model_map_validation.json   EM
    xtriage       validation/Xtriage_output.log                        X-ray
    cablam        validation/molprobity/cablam.out                     all
    clashscore    validation/molprobity/clashscore.txt                 all
    reduce        validation/molprobity/{id}.H.pdb                     all
    molprobity    validation/molprobity/molprobity.out                 all
    charts        validation/molprobity/{id}_rama.pdf, _multichart.pdf all
    checkmymetal  validation/checkmymetal/                             metals
    readme        README.md                                            all

Every step records its findings in ``validation/validation_summary.json``;
the readme step renders README.md from it, so running more steps later and
re-running the readme keeps earlier results. AUSPEX and Haruspex run in
Docker containers that are started once per batch.

``tfvp.Database.update`` runs them; see ``tfvp.database.validation``.
"""

from __future__ import annotations

import logging
from pathlib import Path

from tfvp.validate import auspex, haruspex
from tfvp.validate.auspex import AuspexStep
from tfvp.validate.checkmymetal import CheckMyMetalStep
from tfvp.validate.em_map_fit import EMMapFitStep
from tfvp.validate.haruspex import HaruspexStep
from tfvp.validate.pdb_redo import PDBRedoStep
from tfvp.validate.phenix_replication.cablam import CablamStep
from tfvp.validate.phenix_replication.charts import ChartsStep
from tfvp.validate.phenix_replication.clashscore import ClashscoreStep
from tfvp.validate.phenix_replication.molprobity import MolprobityStep
from tfvp.validate.phenix_replication.reduce import ReduceStep
from tfvp.validate.phenix_replication.xtriage import XtriageStep
from tfvp.validate.readme import WriteReadmeStep

logger = logging.getLogger("xtal_validation.orchestrator")

# Validation steps in run order (charts reuse MolProbity's result); the README
# reports on each of them and runs last.
VALIDATION_STEP_CLASSES = {
    "pdb_redo": PDBRedoStep,
    "auspex": AuspexStep,
    "haruspex": HaruspexStep,
    "em_map_fit": EMMapFitStep,
    "xtriage": XtriageStep,
    "cablam": CablamStep,
    "clashscore": ClashscoreStep,
    "reduce": ReduceStep,
    "molprobity": MolprobityStep,
    "charts": ChartsStep,
    "checkmymetal": CheckMyMetalStep,
}
STEP_NAMES = [*VALIDATION_STEP_CLASSES, "readme"]
# Steps that run in Docker: name -> (image, platform, extra docker run arguments).
CONTAINERS = {
    "auspex": (auspex.AUSPEX_IMAGE, auspex.AUSPEX_PLATFORM, []),
    "haruspex": (haruspex.HARUSPEX_IMAGE, haruspex.HARUSPEX_PLATFORM, haruspex.HARUSPEX_RUN_ARGS),
}


def _build_steps(steps, *, skip_existing, step_options=None, services=None):
    """Instantiate the named steps with their options and shared containers."""
    step_options, services = step_options or {}, services or {}
    unknown = set(step_options) - set(STEP_NAMES)
    if unknown:
        raise ValueError(f"step_options for unknown step(s): {', '.join(sorted(unknown))}")
    built = {}
    for name in steps:
        options = {"skip_existing": skip_existing, **step_options.get(name, {})}
        if name in services:
            options["service"] = services[name]
        if name == "readme":
            built[name] = WriteReadmeStep(step_classes=VALIDATION_STEP_CLASSES, **options)
        else:
            built[name] = VALIDATION_STEP_CLASSES[name](**options)
    return built


def find_structure_files(path_in_repo) -> dict[str, Path | None]:
    """Find an entry's model and reflection files.

    Matching is by extension only (case-insensitive), so different PDB-ID
    casing conventions work; ``*-sf.cif`` structure-factor files are not taken
    for models. Density maps are found by ``haruspex.find_map``.

    Args:
        path_in_repo: Entry folder.

    Returns:
        ``{"pdb": ..., "cif": ..., "mtz": ...}`` with a Path or ``None`` each.
    """
    found = {"pdb": None, "cif": None, "mtz": None}
    path = Path(path_in_repo)
    for file in sorted(path.iterdir()) if path.is_dir() else []:
        kind = file.suffix.lower().lstrip(".")
        if file.is_file() and kind in found and found[kind] is None and not file.name.lower().endswith("-sf.cif"):
            found[kind] = file
    return found
