"""Run the validation steps over a batch of entries.

The original pipeline was a set of shell scripts in ``utils/validate_pipline``
(``get_pdb_redo.sh``, ``run_xtriage.sh``, ``run_cablam.sh``,
``run_molprobity.sh``, ...) that each walked ``pdb/*/*/*`` and ran Phenix and
locally installed tools. Here the entries to validate are given as a
DataFrame, so any folder layout works, and each validation is a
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

Example::

    df = pd.DataFrame({"path_in_repo": ["pdb/x/y/1abc"], "exp_method": ["X-RAY DIFFRACTION"]},
                      index=["1abc"])
    summary = run_pipeline(df, repo_path=Path("/data/repo"))
"""

from __future__ import annotations

import logging
import sys
from contextlib import ExitStack
from pathlib import Path

import pandas as pd

from cstf.validate import auspex, haruspex
from cstf.validate.auspex import AuspexStep
from cstf.validate.base import Entry
from cstf.validate.checkmymetal import CheckMyMetalStep
from cstf.validate.docker_service import ContainerService
from cstf.validate.em_map_fit import EMMapFitStep
from cstf.validate.haruspex import HaruspexStep
from cstf.validate.pdb_redo import PDBRedoStep
from cstf.validate.phenix_replication.cablam import CablamStep
from cstf.validate.phenix_replication.charts import ChartsStep
from cstf.validate.phenix_replication.clashscore import ClashscoreStep
from cstf.validate.phenix_replication.molprobity import MolprobityStep
from cstf.validate.phenix_replication.reduce import ReduceStep
from cstf.validate.phenix_replication.xtriage import XtriageStep
from cstf.validate.readme import WriteReadmeStep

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


def _selected_steps(steps) -> list[str]:
    unknown = set(steps) - set(STEP_NAMES)
    if unknown:
        raise ValueError(f"Unknown validation step(s): {', '.join(sorted(unknown))}. "
                         f"Choose from: {', '.join(STEP_NAMES)}")
    return [name for name in STEP_NAMES if name in steps]  # always in pipeline order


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


def _process_entry(pdb_id, path, *, exp_method, validators) -> dict[str, str]:
    entry = Entry(pdb_id=str(pdb_id), path=Path(path), exp_method=exp_method, files=find_structure_files(path))
    if entry.model_path is None:
        return {name: "no_input: no .pdb or .cif file found" for name in validators}
    return {name: step.run(entry) for name, step in validators.items()}  # run() never raises


def _configure_log(log_dir) -> None:
    """Send this module's log to ``log_dir/xtal_validation.log`` (one file per run)."""
    log_dir = Path(log_dir)
    log_dir.mkdir(parents=True, exist_ok=True)
    logger.setLevel(logging.INFO)
    logger.propagate = False
    for handler in list(logger.handlers):
        if isinstance(handler, logging.FileHandler):
            logger.removeHandler(handler)
            handler.close()
    handler = logging.FileHandler(log_dir / "xtal_validation.log", mode="w")
    handler.setFormatter(logging.Formatter("%(asctime)s - %(name)s - %(levelname)s - %(message)s"))
    logger.addHandler(handler)


def run_pipeline(df, repo_path, path_column="path_in_repo", exp_method_column="exp_method", steps=STEP_NAMES,
                 skip_existing=True, verbose=True, write_readme=True, step_options=None,
                 log_dir="logs/validation_runs") -> pd.DataFrame:
    """Run the validation pipeline for every entry in ``df``.

    Args:
        df: DataFrame indexed by PDB ID, with a column (``path_column``) giving
            each entry's folder relative to ``repo_path`` and, optionally, an
            experimental-method column.
        repo_path: Root the entry folders are relative to. It is also mounted
            into the AUSPEX/Haruspex containers, so all entries must lie below it.
        path_column: Column holding the entry folders.
        exp_method_column: Column holding the method; EM-only steps run where
            it is ``"ELECTRON MICROSCOPY"``. Without it, they are not applicable.
        steps: Step names (see ``STEP_NAMES``); they always run in pipeline order.
        skip_existing: Skip steps whose output exists and is recorded.
        verbose: Log one line per entry.
        write_readme: Also run the readme step whenever another step runs.
        step_options: Per-step keyword options, e.g.
            ``{"em_map_fit": {"resolution": 3.5}}`` (see each step's docstring).
        log_dir: Folder for ``xtal_validation.log``.

    Returns:
        A DataFrame indexed like ``df`` with one status column per step
        (``done ...``, ``skipped``, ``no_input: ...``, ``not_applicable: ...``
        or ``error: ...``). Failures of single entries never raise.

    Raises:
        ValueError: For a missing path column or unknown step names.
    """
    if path_column not in df.columns:
        raise ValueError(f"df must have a '{path_column}' column")
    selected = list(steps)
    if write_readme and set(selected) - {"readme"}:
        selected.append("readme")
    selected = _selected_steps(selected)
    _configure_log(log_dir)
    if exp_method_column not in df.columns:
        logger.warning("No '%s' column in df; EM-only validation steps will be skipped", exp_method_column)
    repo_path = Path(repo_path).resolve()
    records = {}
    with ExitStack() as stack:  # one container per tool for the batch; started on first use
        services = {name: stack.enter_context(ContainerService(image, platform, repo_path, run_args=run_args))
                    for name, (image, platform, run_args) in CONTAINERS.items() if name in selected}
        validators = _build_steps(selected, skip_existing=skip_existing, step_options=step_options,
                                  services=services)
        for number, (pdb_id, row) in enumerate(df.iterrows(), start=1):
            if verbose:
                logger.info("[%d/%d] processing %s", number, len(df), pdb_id)
            try:
                records[pdb_id] = _process_entry(pdb_id, repo_path / row[path_column],
                                                 exp_method=row.get(exp_method_column), validators=validators)
            except Exception as exc:  # e.g. permission errors; never abort the batch
                logger.exception("Unhandled failure for %s", pdb_id)
                records[pdb_id] = {name: f"error: unhandled failure - {exc}" for name in selected}
    summary = pd.DataFrame.from_dict(records, orient="index")
    summary.index.name = df.index.name or "pdb_id"
    return summary[selected]


def main() -> None:
    """Command-line entry point: validate the entries listed in a CSV file.

    The CSV has the PDB ID as first column plus ``path_in_repo`` and,
    optionally, ``exp_method`` columns; see ``--help`` for the options.
    """
    import argparse

    parser = argparse.ArgumentParser(description=main.__doc__.splitlines()[0])
    parser.add_argument("csv", help="CSV with pdb_id (as index), path_in_repo and exp_method columns")
    parser.add_argument("--repo-path", required=True, help="Root the path_in_repo values are relative to")
    parser.add_argument("--path-column", default="path_in_repo")
    parser.add_argument("--exp-method-column", default="exp_method")
    parser.add_argument("--steps", nargs="*", choices=STEP_NAMES, default=STEP_NAMES,
                        help="Validation steps to run (default: all)")
    parser.add_argument("--no-skip-existing", action="store_true", help="Recompute steps even if output exists")
    parser.add_argument("--out", default="validation_run_summary.csv")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", stream=sys.stderr)
    summary = run_pipeline(pd.read_csv(args.csv, index_col=0), repo_path=Path(args.repo_path),
                           path_column=args.path_column, exp_method_column=args.exp_method_column,
                           steps=args.steps, skip_existing=not args.no_skip_existing)
    summary.to_csv(args.out)
    errors = int(summary.apply(lambda column: column.str.startswith("error").sum()).sum())
    print(f"Summary written to {args.out}; {errors} step errors", file=sys.stderr)


if __name__ == "__main__":
    main()
