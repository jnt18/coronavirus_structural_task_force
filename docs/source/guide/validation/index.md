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
[Results](../results/index.md)).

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
| `sequence` | all (mmCIF) | `validation/sequence_alignment.txt` | `identity`, `mutations`, `unmodelled` | — |
| `rmsd` | all (mmCIF) | `validation/rmsd.csv`; `heatmap.png` in the compared folder | `rmsd_min`, `rmsd_median`, `compared` | the other entries' models; matplotlib for the heatmap |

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

The pages below describe [each built-in step](steps.md), [writing your own](own_steps.md) and [how the results compare with the original pipeline](differences.md).

```{toctree}
:hidden:

steps
own_steps
differences
cryo_em
xray_geometry
```
