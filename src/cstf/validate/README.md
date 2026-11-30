# `cstf.validate`

Validation of PDB entries, reproducing the pipeline of the Coronavirus
Structural Task Force ([Croll et al. 2021, *Nat. Struct. Mol. Biol.*
28, 404–408](https://doi.org/10.1038/s41594-021-00593-7)). The original
pipeline is in `utils/validate_pipline/` of
<https://github.com/thorn-lab/coronavirus_structural_task_force>.

This package does the same validations with open-source software that
installs with the package: cctbx, servalcat, BioTEMPy and gemmi. AUSPEX and
Haruspex run from Docker images. Phenix and CCP-EM are not needed. It works
on any folder layout and any organism, not only SARS-CoV/SARS-CoV-2.

## Usage

Normally the steps are run by a project: `cstf.Project.update()` (see
`../README.md`). The project decides which steps each entry
still needs, records results and numbers in its database, and skips steps
whose tools are missing (`ValidationStep.missing_requirements`). Each step
also declares a `version` and the numbers it reports (`metrics`; see
`base.py`).

`run_pipeline` below runs the steps over entry folders listed in a pandas
DataFrame, without a project. It relies on the output files to skip
finished work.

```python
import pandas as pd
from pathlib import Path
from cstf.validate.orchestrator import run_pipeline

df = pd.DataFrame(
    {"path_in_repo": ["pdb/3c_like_proteinase/SARS-CoV-2/5rl4"],
     "exp_method": ["X-RAY DIFFRACTION"]},
    index=["5rl4"],
)
summary = run_pipeline(df, repo_path=Path("data"))  # all steps
summary = run_pipeline(df, Path("data"), steps=["xtriage", "molprobity"])
```

Each entry folder needs a model (`{id}.pdb` and/or `{id}.cif`). X-ray
entries also need reflections (`{id}.mtz`), and cryo-EM entries a map
(`emd_*.map`/`.mrc`), ideally with the EMDB header `emd-*.xml`. The update
pipeline in `cstf/update` downloads all of these. `run_pipeline` returns one
status per entry and step (`done`, `skipped`, `no_input: …`,
`not_applicable: …` or `error: …`) and never stops for a failing entry.
There is also a command-line entry point:

```bash
python -m cstf.validate.orchestrator entries.csv --repo-path data
```

AUSPEX and Haruspex need Docker and images that are built on request. The
script states the download and disk size before building anything:

```bash
scripts/setup_validation_containers.sh --auspex            # ~2.9 GB image
scripts/setup_validation_containers.sh --haruspex cpu      # ~1.6 GB image
scripts/setup_validation_containers.sh --haruspex gpu      # ~7 GB, Linux + NVIDIA only
```

To use the GPU image, set `HARUSPEX_GPU=1` before running the pipeline.
Without the images, those two steps fail and everything else runs. The
cctbx-based steps (clashscore, reduce, molprobity, cablam, charts) need
cctbx's `chem_data` reference data (1.1 GB download, 4.6 GB on disk):
`uv run --with zstandard python scripts/setup_chem_data.py`.

## How it works

- **`orchestrator.py`** builds the requested steps, starts one Docker
  container per containerised tool for the whole batch, and runs the steps
  over every entry in a fixed order.
- **`base.py`** defines `Entry`, which holds an entry's paths and metadata,
  and `ValidationStep`. `ValidationStep.run` handles the lifecycle shared by
  all steps: check the inputs, skip finished work, run, clean up after a
  failure, and record the outcome.
- **Results.** Every step stores its findings in the entry's
  `validation/validation_summary.json`. A later failure never overwrites an
  earlier success, so results from earlier runs are kept.
- **README.** `readme.py` renders each entry's `README.md` from that JSON
  file alone, never by parsing tool output. It runs automatically after any
  other step. Steps that have not run, or failed, are listed in the README.

| Step | Module | Output in the entry folder | Applies to |
|---|---|---|---|
| `pdb_redo` | `pdb_redo.py` | `validation/pdb-redo/` | X-ray |
| `auspex` | `auspex.py` | `validation/auspex/amplitudes.jpg`, `intensities.jpg` | X-ray |
| `haruspex` | `haruspex.py` | `validation/haruspex/` | EM |
| `em_map_fit` | `em_map_fit.py` | `validation/em_validation/model_map_validation.json` | EM |
| `xtriage` | `phenix_replication/xtriage.py` | `validation/Xtriage_output.log` | X-ray |
| `cablam` | `phenix_replication/cablam.py` | `validation/molprobity/cablam.out` | all |
| `clashscore` | `phenix_replication/clashscore.py` | `validation/molprobity/clashscore.txt` | all |
| `reduce` | `phenix_replication/reduce.py` | `validation/molprobity/{id}.H.pdb` | all |
| `molprobity` | `phenix_replication/molprobity.py` | `validation/molprobity/molprobity.out` | all |
| `charts` | `phenix_replication/charts.py` | `validation/molprobity/{id}_rama.pdf`, `{id}_multichart.pdf` | all |
| `checkmymetal` | `checkmymetal.py` | `validation/checkmymetal/` | models with metals |
| `readme` | `readme.py` | `README.md` | all |

Step options are passed per step, for example
`run_pipeline(..., step_options={"em_map_fit": {"resolution": 3.5}})`. Each
step's docstring lists its options.

## Differences from the original pipeline

All comparisons below used entries from the original repository, run on
their own input files. Details and numbers are in
`docs/source/validate/phenix_replication.md` (X-ray and geometry) and
`docs/source/validate/em_validation.md` (cryo-EM).

| Area | Original | Here | Effect on the numbers |
|---|---|---|---|
| Programs | Phenix (~1.19), CCP-EM 1.5, local AUSPEX/Haruspex | cctbx, servalcat, BioTEMPy; AUSPEX/Haruspex in Docker | See below |
| Folder layout | `pdb/<protein>/<organism>/<id>`, SARS-CoV/SARS-CoV-2 only | Any folder, given in a DataFrame | — |
| Reflection data for xtriage | REFMAC map coefficients from RCSB EDMaps (amplitudes only; the service no longer exists) | Deposited structure factors (`-sf.cif` converted to MTZ) | xtriage sees intensities where deposited; identical xtriage results on the same MTZ |
| AUSPEX | `--single-figure` plots of the deposited data (`cif2mtz`), copy of the MTZ, hand-written `*_auspex_comments.txt` | Same plots of the same data, titles without the file path; no MTZ copy or comments | Same plots (5rl4); ice-ring scores and beamstop-shadow outliers (NEMOs) printed by AUSPEX are shown in the README |
| xtriage | `phenix.xtriage` | `mmtbx.scaling.xtriage` | Identical on the same input |
| CaBLAM | `phenix.cablam` | `mmtbx.validation.cablam` | `cablam.out` byte-identical (5rvt) |
| Ramachandran, rotamers, Cβ | `phenix.molprobity` | `mmtbx.validation.molprobity` | Identical |
| Clashscore, MolProbity score | Legacy `reduce`/`probe` | Reduce2/Probe2 with the same protocol | Clashscore within 0.1–0.8 (5rvt exact, 5rl4 2.52 vs 2.53); MolProbity score within 0.06 |
| R-work/R-free | Header values, repeated by MolProbity run without data | Recalculated against the data | Usually a little higher than deposited (5rl4: 0.195/0.222 vs 0.180/0.205) |
| Hydrogenated model `{id}.H.pdb` | `phenix.reduce -NOFLIP` | Reduce2, no flips | Same histidine forms (5rvt); 6ezp differs in 1 of 3 |
| Asn/Gln/His flip list in `molprobity.out` | Legacy `reduce -BUILD` | Reduce2 with flips allowed | Reduce2 reports flips legacy reduce did not (5rvt: 5 vs 0) |
| Ramachandran chart | `rama_chart_pdf` | matplotlib re-implementation | Same content; slightly larger panels |
| Multichart | `multichart` (no output in the original repository) | matplotlib strip chart | No reference |
| PDB-REDO | `get_pdb_redo.sh` + `pdbredo_cleanup.py` | Same download, layout and cleanup | Today's databank entries (PDB-REDO 8.x) replace the old ones (7.x) |
| Cryo-EM model-map fit | CCP-EM 1.5 (REFMAC FSCavg, TEMPy 1) | CCP-EM 2's job settings with servalcat and TEMPy 2 | Every number matches the CCP-EM 2 job (6nur); per-residue SMOC equals the 2021 run; FSCavg, CCC, MI not comparable to 2021 |
| CheckMyMetal | Results page (PDF) and plots saved from the web server | Same web server: a job is run if needed, and the per-site table (JSON) and plots are downloaded | Same analysis; the site table is shown in the README |
| README | Fixed-position text slicing; header values; GitHub links | Measured values only; missing steps listed; relative links | Some original READMEs contained garbage or empty values |

## Known gaps

- **Exact clashscores.** Reproducing the 2020–21 clashscores exactly would
  need the old Phenix release. Today's legacy `reduce`/`probe` differ from
  that version too.
- **Haruspex image.** The Haruspex maps are identical to the original ones
  (6nur). The image uses the original's colours and viewing direction, but
  its contour levels only approximate the original ChimeraX thresholds, which
  were not recorded.
