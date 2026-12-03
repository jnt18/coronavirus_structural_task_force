# Validation steps

The validation steps are the Coronavirus Structural Task Force's checks,
done with open-source software: cctbx, servalcat, BioTEMPy and gemmi, with
AUSPEX and Haruspex in Docker containers. Phenix and CCP-EM are not needed.
`update(validate=True)` runs the steps given in `steps` (default: all of
them) on every entry that needs them:

```python
db.update(download=True, validate=True, steps=["xtriage", "cablam", "clashscore", "molprobity", "charts"])
```

Each step writes its output into the entry's `validation/` folder, records
its findings in `validation/validation_summary.json` and the database, and
reports the numbers worth comparing as metrics (`db.metrics()`, see
[Results](results.md)).

| Step | Applies to | Output in the entry folder | Metrics | Needs |
|---|---|---|---|---|
| `pdb_redo` | X-ray | `validation/pdb-redo/` | — | network |
| `auspex` | X-ray | `validation/auspex/amplitudes.jpg`, `intensities.jpg` | `ice_ring_score_max`, `nemo_count` | `validate`, Docker image |
| `haruspex` | EM | `validation/haruspex/` | — | Docker image |
| `em_map_fit` | EM | `validation/em_validation/model_map_validation.json` | `resolution`, `fsc_avg`, `ccc_mask`, `mi_mask`, `smoc_outlier_percent` | `validate` |
| `xtriage` | X-ray | `validation/Xtriage_output.log` | `d_min`, `completeness`, `i_over_sigma` | `validate` |
| `cablam` | all | `validation/molprobity/cablam.out` | `outliers_percent`, `disfavored_percent`, `ca_geom_outliers_percent` | `validate`, `chem_data` |
| `clashscore` | all | `validation/molprobity/clashscore.txt` | `clashscore` | `validate`, `chem_data` |
| `reduce` | all | `validation/molprobity/{id}.H.pdb` | — | `validate`, `chem_data` |
| `molprobity` | all | `validation/molprobity/molprobity.out` | `molprobity_score`, `clashscore`, `rama_favored_percent`, `rama_outliers_percent`, `rota_outliers_percent`, `cbeta_outliers`, `r_work`, `r_free` | `validate`, `chem_data` |
| `charts` | all | `validation/molprobity/{id}_rama.pdf`, `{id}_multichart.pdf` | — | `validate`, `chem_data` |
| `checkmymetal` | models with metals | `validation/checkmymetal/` | `metal_sites` | network |

The steps run in this order. Each entry's `README.md` reports on all of
them, listing those that have not run.

## What the steps need

- **`validate`**: the pip extra, `pip install "tfvp[validate] @ git+…"`
  (cctbx, servalcat, BioTEMPy and their numeric libraries).
- **`chem_data`**: cctbx's reference data (restraint libraries,
  Ramachandran, rotamer and CaBLAM tables), 1.1 GB to download and 4.6 GB on
  disk: `tfvp.install_chem_data()`.
- **Docker images**: `tfvp.build_containers(auspex=True)` (~2.9 GB) and
  `tfvp.build_containers(haruspex="cpu")` (~1.6 GB; `"gpu"`, ~7 GB, needs
  Linux with an NVIDIA GPU and is used with the environment variable
  `HARUSPEX_GPU=1`). AUSPEX and Haruspex then run in one container each per
  run.

`tfvp.remove_chem_data()` and `tfvp.remove_containers()` delete them again.
A step whose requirements are missing is skipped once per run with the
reason, instead of failing every entry, and `db.status()` shows the reason
in its `missing` column:

```text
Skipping auspex: Docker image auspex:amd64 not found; build it with tfvp.build_containers(auspex=True)
```

Each step returns a status per entry: `done`, `skipped`, `no_input: …`
(e.g. no reflection file), `not_applicable: …` (e.g. xtriage on a cryo-EM
entry) or `error: …`. A later failure never replaces an earlier success.

## The steps

### `pdb_redo`: PDB-REDO re-refinement

Downloads the entry's archive from the PDB-REDO databank and unpacks the
re-refined model, maps and reports into `validation/pdb-redo/`, leaving out
Coot scripts, compressed copies and other duplicates. The databank keeps
only the latest PDB-REDO run of each entry. X-ray entries only. Option:
`timeout` (seconds, default 120).

### `auspex`: diffraction data diagnostics

[AUSPEX](https://www.auspex.de) plots the deposited amplitudes and
intensities, their sigmas and their ratio against resolution, and flags ice
rings and other pathologies, in one three-panel image per data type. Its
ice-ring scores and its count of beamstop-shadow outliers (NEMOs) are
recorded and shown in the README. Runs in Docker on the MTZ converted from
the deposited structure factors. Options: `timeout` (seconds, default
1800), `extra_args`.

### `haruspex`: secondary structure in cryo-EM maps

[Haruspex](https://github.com/thorn-lab/haruspex), a neural network, splits
a cryo-EM map into helix, sheet and RNA/DNA maps, stored in
`validation/haruspex/`, with an image of them (`haruspex_render.jpg`; needs
the `render` extra). Runs in Docker. Options: `timeout` (seconds, default
3600), `extra_args`, `render` (default `True`).

### `em_map_fit`: model-map fit of cryo-EM structures

Scores the model against its map as CCP-EM's "Atomic model validation" job
does: the model-map FSC and FSCavg (servalcat), the global fit (CCC, mutual
information, overlap; TEMPy) and the per-residue SMOC with its outliers
(TEMPy). The contour level is the one the authors recommend in the EMDB
header. Options: `resolution` (Å, used when neither the model nor the EMDB
header gives one), `timeout` (seconds per program, default 3600). See
[Cryo-EM model-map fit](validation/cryo_em.md) for how it compares with
CCP-EM.

### `xtriage`: X-ray data analysis

cctbx's xtriage analyses the deposited data for Wilson plot adherence,
diffraction strength, completeness and twinning. The observed array is
chosen explicitly (merged intensities, else amplitudes) and named on the
first line of the log.

### `cablam`: backbone conformation

CaBLAM checks the protein backbone (Cα geometry and peptide orientation)
against high-quality structures; the report is the `phenix.cablam` text.

### `clashscore`: all-atom contacts

Rebuilds the hydrogens (Reduce2, histidine protonation optimised, no
Asn/Gln/His flips) and counts serious overlaps per 1000 atoms (Probe2), as
the task force's Phenix release did. Options: `keep_hydrogens`, `do_flips`,
`nuclear`, `fast` (all default `False`).

### `reduce`: hydrogenated model

Writes the model with hydrogens added (`{id}.H.pdb`), as `reduce -NOFLIP`
did.

### `molprobity`: MolProbity summary

The MolProbity score, clashscore, Ramachandran favoured and outlier
percentages, rotamer outliers and Cβ deviations. With an MTZ, R-work and
R-free are recalculated against the data.

### `charts`: MolProbity charts

A Ramachandran page with six panels, the Top8000 contours, labelled
outliers and an outlier list (`{id}_rama.pdf`), and a per-residue strip
chart of Ramachandran, rotamer, Cβ, clash and CaBLAM results with the mean
B-factor (`{id}_multichart.pdf`). Reuses MolProbity's result when both run.

### `checkmymetal`: metal sites

[CheckMyMetal](https://cmm.minorlab.org) checks each metal and ion site
(ligands, geometry, valence, vacancy, better-fitting metals) with its web
server: results the server already holds are downloaded, otherwise a job is
run first. The per-site table (JSON) and plots are kept. Options: `submit`
(default `True`), `timeout` (seconds, default 600).

See [X-ray and geometry validation](validation/xray_geometry.md) for how
the cctbx steps compare with the task force's Phenix results.

## Your own steps

A step is a subclass of `tfvp.validate.base.ValidationStep` with a `name`,
an `execute` method that does the work and a `summarize` method that
returns what to keep, passed in `steps` next to the built-in ones:

```python
import tfvp
from tfvp.validate.base import Metric, ValidationStep

class ResolutionCheck(ValidationStep):
    name = "resolution_check"
    version = 1                       # raise it when the step changes, to redo it for every entry
    metrics = {"resolution": Metric("Resolution from the header", better="lower", unit="Å")}

    def execute(self, entry):         # entry.path, entry.files, entry.model_path, entry.exp_method, ...
        import gemmi
        return gemmi.read_structure(str(entry.model_path)).resolution

    def summarize(self, entry, result):   # stored in validation_summary.json and the database
        return {"resolution": result}

db.update(search=False, validate=True, steps=[*tfvp.database.ALL_STEPS, ResolutionCheck])
db.metrics(["resolution_check.resolution"])
```

- **Metrics.** The values named in `metrics` (or computed from the summary
  by a `Metric`'s `extract`) go to the `metric` table; `better` says which
  direction is better.
- **Optional hooks:** `check_input(entry)` returns a `no_input: …` or
  `not_applicable: …` reason to skip an entry; `missing_requirements()` (a
  class method) returns why the step cannot run on this machine;
  `output_dir(entry)` is removed again if the step fails; `target(entry)`
  names the file whose existence marks the step as done.
- **Options** passed in `step_options={"resolution_check": {...}}` are in
  `self.options`.
- A step class does not need to be importable later: steps are run
  options, not part of the definition.

## Differences from the original pipeline

All comparisons used entries from the original repository, run on their own
input files.

| Area | Original | Here | Effect on the numbers |
|---|---|---|---|
| Programs | Phenix (~1.19), CCP-EM 1.5, local AUSPEX/Haruspex | cctbx, servalcat, BioTEMPy; AUSPEX/Haruspex in Docker | See below |
| Reflection data for xtriage | REFMAC map coefficients from RCSB EDMaps (amplitudes only; the service no longer exists) | Deposited structure factors (`-sf.cif` converted to MTZ) | xtriage sees intensities where deposited; identical results on the same MTZ |
| AUSPEX | `--single-figure` plots, copy of the MTZ, hand-written comments | Same plots of the same data; no MTZ copy or comments | Same plots (5rl4); ice-ring scores and NEMOs shown in the README |
| xtriage | `phenix.xtriage` | `mmtbx.scaling.xtriage` | Identical on the same input |
| CaBLAM | `phenix.cablam` | `mmtbx.validation.cablam` | `cablam.out` byte-identical (5rvt) |
| Ramachandran, rotamers, Cβ | `phenix.molprobity` | `mmtbx.validation.molprobity` | Identical |
| Clashscore, MolProbity score | Legacy `reduce`/`probe` | Reduce2/Probe2 with the same protocol | Clashscore within 0.1–0.8 (5rvt exact, 5rl4 2.52 vs 2.53); MolProbity score within 0.06 |
| R-work/R-free | Header values, repeated by MolProbity run without data | Recalculated against the data | Usually a little higher than deposited (5rl4: 0.195/0.222 vs 0.180/0.205) |
| Hydrogenated model | `phenix.reduce -NOFLIP` | Reduce2, no flips | Same histidine forms (5rvt); 6ezp differs in 1 of 3 |
| Charts | `rama_chart_pdf`; `multichart` | matplotlib re-implementations | Same content; slightly larger panels |
| PDB-REDO | `get_pdb_redo.sh` + cleanup | Same download, layout and cleanup | Today's databank entries (PDB-REDO 8.x) replace the old ones (7.x) |
| Cryo-EM model-map fit | CCP-EM 1.5 (REFMAC FSCavg, TEMPy 1) | CCP-EM 2's job settings with servalcat and TEMPy 2 | Every number matches the CCP-EM 2 job (6nur); per-residue SMOC equals the 2021 run |
| CheckMyMetal | Results page (PDF) and plots | Same server; per-site table (JSON) and plots | Same analysis |
| README | Text slicing; header values; GitHub links | Measured values only; missing steps listed; relative links | Some original READMEs contained garbage or empty values |

Known gaps:
- **Exact clashscores.** Reproducing the 2020–21 clashscores exactly would
  need the old Phenix release; today's legacy `reduce`/`probe` differ from
  it too.
- **Ligands without restraints.** cctbx cannot add hydrogens to a ligand
  that is neither in its monomer library nor buildable with rdkit, so
  clashscore and MolProbity fail on such entries.
- **Haruspex image.** The maps are identical to the original ones (6nur);
  the image's contour levels only approximate the original ChimeraX
  thresholds, which were not recorded.

```{toctree}
:hidden:

validation/cryo_em
validation/xray_geometry
```
