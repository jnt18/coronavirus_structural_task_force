# `tfvp.validate`

Validation of PDB entries, reproducing the pipeline of the Coronavirus
Structural Task Force ([Croll et al. 2021, *Nat. Struct. Mol. Biol.*
28, 404–408](https://doi.org/10.1038/s41594-021-00593-7)). The original
pipeline is in `utils/validate_pipline/` of
<https://github.com/thorn-lab/coronavirus_structural_task_force>.

This package does the same validations with open-source software that
installs with pip (the `validate` extra): cctbx, servalcat, BioTEMPy and gemmi. AUSPEX and
Haruspex run from Docker images. Phenix and CCP-EM are not needed. It works
on any folder layout and any organism, not only SARS-CoV/SARS-CoV-2.

```{toctree}
:maxdepth: 1

pdb_redo
auspex
haruspex
em_map_fit
phenix_replication
checkmymetal
```

## Validation steps

`steps` takes the names of the built-in steps (`tfvp.database.ALL_STEPS`) and
your own `ValidationStep` classes. A step that cannot run on this machine is
skipped once with the reason, instead of failing every entry. Examples are
the cctbx steps without `chem_data`, or AUSPEX and Haruspex without their
Docker images:

```text
Skipping auspex: Docker image auspex:amd64 not found; build it with tfvp.build_containers(auspex=True)
```

`status()` shows the reason in its `missing` column. The steps, their
numbers (see Results) and what they need:

| Step | Applies to | Numbers (`metrics`) | Needs |
|---|---|---|---|
| `pdb_redo` | X-ray | — | network |
| `auspex` | X-ray | `ice_ring_score_max`, `nemo_count` | `validate`, Docker image |
| `haruspex` | EM | — | Docker image |
| `em_map_fit` | EM | `resolution`, `fsc_avg`, `ccc_mask`, `mi_mask`, `smoc_outlier_percent` | `validate` |
| `xtriage` | X-ray | `d_min`, `completeness`, `i_over_sigma` | `validate` |
| `cablam` | all | `outliers_percent`, `disfavored_percent`, `ca_geom_outliers_percent` | `validate`, `chem_data` |
| `clashscore` | all | `clashscore` | `validate`, `chem_data` |
| `reduce` | all | — | `validate`, `chem_data` |
| `molprobity` | all | `molprobity_score`, `clashscore`, `rama_favored_percent`, `rama_outliers_percent`, `rota_outliers_percent`, `cbeta_outliers`, `r_work`, `r_free` | `validate`, `chem_data` |
| `charts` | all | — | `validate`, `chem_data` |
| `checkmymetal` | models with metals | `metal_sites` | network |

Your own step is a subclass of `tfvp.validate.base.ValidationStep`, passed
in `steps`:

```python
from tfvp.validate.base import Metric, ValidationStep

class ResolutionCheck(ValidationStep):
    name = "resolution_check"
    version = 1                                   # raise it to redo the step everywhere
    metrics = {"resolution": Metric("Resolution from the header", better="lower", unit="Å")}

    def execute(self, entry):                     # entry.path, entry.files, entry.exp_method, ...
        import gemmi
        return gemmi.read_structure(str(entry.model_path)).resolution

    def summarize(self, entry, result):           # stored in validation_summary.json and the database
        return {"resolution": result}

db.update(validate=True, steps=[*tfvp.database.ALL_STEPS, ResolutionCheck])
```

Optional hooks: `check_input` (skip entries the step does not apply to),
`missing_requirements` (tools it needs) and `output_dir` (removed again if
the step fails). See `validate/base.py`.

## Usage

Normally the steps are run by `tfvp.Database.update()` (see
`../README.md`). The database decides which steps each entry
still needs, records results and numbers in the database, and skips steps
whose tools are missing (`ValidationStep.missing_requirements`). Each step
also declares a `version` and the numbers it reports (`metrics`; see
`base.py`).

Each entry folder needs a model (`{id}.pdb` and/or `{id}.cif`). X-ray
entries also need reflections (`{id}.mtz`), and cryo-EM entries a map
(`emd_*.map`/`.mrc`), ideally with the EMDB header `emd-*.xml`; the database
downloads all of these. Each step returns a status (`done`, `skipped`,
`no_input: …`, `not_applicable: …` or `error: …`) and never raises.

All steps except `pdb_redo` and `checkmymetal` need the `validate` extra
(`pip install "tfvp[validate] @ git+…"`). The cctbx-based steps (clashscore,
reduce, molprobity, cablam, charts) also need cctbx's `chem_data` reference
data (1.1 GB download, 4.6 GB on disk), and AUSPEX and Haruspex need Docker
images. Both are set up from Python and state their size before
downloading anything:

```python
import tfvp
tfvp.install_chem_data()
tfvp.build_containers(auspex=True)        # ~2.9 GB image
tfvp.build_containers(haruspex="cpu")     # ~1.6 GB image
tfvp.build_containers(haruspex="gpu")     # ~7 GB, Linux + NVIDIA only
```

To use the GPU image, set `HARUSPEX_GPU=1` before running. Without what a
step needs, the step is skipped with the reason and everything else runs.
The Dockerfiles are in `docker/`.

## How it works

- **`orchestrator.py`** lists the steps in their fixed order
  (`VALIDATION_STEP_CLASSES`) with the Docker images they run in, and finds
  an entry's model and reflection files.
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
`db.update(validate=True, step_options={"em_map_fit": {"resolution": 3.5}})`. Each
step's docstring lists its options. The cctbx imports happen inside the
steps' functions, so the step classes load without the `validate` extra.

## Differences from the original pipeline

All comparisons below used entries from the original repository, run on
their own input files. Details and numbers are in
[](phenix_replication.md) (X-ray and geometry) and
[](em_map_fit.md) (cryo-EM).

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

## API

### `tfvp.validate.base`

```{eval-rst}
.. automodule:: tfvp.validate.base
   :members:
```

### `tfvp.validate.orchestrator`

```{eval-rst}
.. automodule:: tfvp.validate.orchestrator
   :members:
```

### `tfvp.validate.docker_service`

```{eval-rst}
.. automodule:: tfvp.validate.docker_service
   :members:
```

### `tfvp.validate.readme`

```{eval-rst}
.. automodule:: tfvp.validate.readme
   :members:
```
