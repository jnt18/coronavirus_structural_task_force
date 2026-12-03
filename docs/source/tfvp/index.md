# `tfvp`

`tfvp`, the task force validation pipeliner, validates every PDB entry that
matches your RCSB queries and keeps the results up to date. It generalises
the pipeline of the Coronavirus Structural Task Force
([Croll et al. 2021](https://doi.org/10.1038/s41594-021-00593-7)) to any
organism, any folder layout and any set of validation steps.

A `tfvp.Database` is an SQLite file (`*.sqlite`) and a data root, the
folder for the downloaded data and validation results. The file holds the
definition (queries, attributes, folder layout) and records which entries
your queries matched, which files were downloaded, and the outcome of each
validation step for each entry. Every run picks up where the last one
stopped.

The [tutorial](../tutorial.md) introduces everything step by step; the pages of this section describe each module of the package, followed by its API.

`tfvp` exports `Database`, `MissingDataRoot`, `SettingsChanged` (see [](database.md)) and `install_chem_data`, `build_containers`, `remove_chem_data` and `remove_containers` (see [](install.md)).

## Quick start

Write the search with rcsb-api, or build it on <https://www.rcsb.org>
(Advanced Search), click **Search API** and save the JSON. Then define the
database and search:

```python
import tfvp
from rcsbapi.search import AttributeQuery

sars2 = AttributeQuery("rcsb_entity_source_organism.taxonomy_lineage.name", "exact_match",
                       "Severe acute respiratory syndrome coronavirus 2")
db = tfvp.Database("sars.sqlite", queries={"SARS-CoV-2": sars2})
db.update(start="beginning")   # search everything (only search, by default)
db.entries()                   # what was found, and where it would go
```

To download and validate, give the database a data root, the folder the
entries' files go to. It is stored, so later sessions need not repeat it:

```python
db = tfvp.Database.open("sars.sqlite", data_root="data")
db.update(search=False, download=True, validate=True)
```

Without a data root, `download=True` or `validate=True` raises
`tfvp.MissingDataRoot`, which says how to set it. By default each entry
goes to `data/<query>/<protein>/<entry>`, for example
`data/SARS-CoV-2/3C-like_proteinase_nsp5/39kl/`, named after the UniProt
protein each entity comes from (see [](attributes.md)). Progress bars appear
in the terminal and in Jupyter notebooks.

A new database is announced (`Creating new database at …`), so a mistyped
path is noticed. Paths you pass are relative to the current working
directory; the database stores the data root relative to itself, so both
can be moved together.

Without a file, `tfvp.Database(queries=...)` keeps the database in memory,
for trying a search out; `db.save("sars.sqlite")` copies it to a file,
which `tfvp.Database.open` opens like any other.

The Coronavirus Structural Task Force's definitions are presets: each
returns the queries, attributes (proteins named after the task force's
FASTA files, shipped with `tfvp`) and folder layout as `Database` arguments:

```python
from tfvp import presets

db = tfvp.Database("covid.sqlite", **presets.covid())          # SARS-CoV and SARS-CoV-2
db = tfvp.Database("influenza.sqlite", **presets.influenza())  # H1N1, H3N2, H5N1 and H5N8
```

Later, for example every week, open the database and run again:

```python
db = tfvp.Database.open("sars.sqlite")
db.update(download=True, validate=True)   # start="last_update": continue where the last search ended
```

`Database.open` fails if the file does not exist, so it never creates a
database by mistake. Anything passed to it is added to the stored
definition, so adding a query or an attribute does not mean repeating the
others:

```python
db = tfvp.Database.open("sars.sqlite", queries={"SARS-CoV": sars1})
db = tfvp.Database.open("sars.sqlite", attributes={"kind": Antibody()})
```

`db.config()` returns the stored definition (database path, data root,
queries, attributes, layout) as a dict; `tfvp.Database(**config)` defines
the same database again.

## Modules

| Module | Contents |
|---|---|
| `database/` | `Database`, one file per part: `definition.py` (creating, opening, `config()`), `search.py` (search, attributes, folders), `files.py` (downloads), `validation.py` (steps, `reindex`), `run.py` (`update`), `results.py` (views, `tables`, `sql`), `website.py` (`website()`) and `readme.py` (each entry's README) |
| `store.py` | The SQLite database: schema, upgrades, records |
| `settings.py` | The definition as stored in the database, and which changes are structural |
| `rcsb.py` | RCSB search and metadata through rcsb-api (queries plus a date window; data API records) |
| `attributes.py` | Attributes (`UniProtMatch`, `RcsbAttribute`, `FastaMatch`) and their cache |
| `layout.py` | Folder templates |
| `fetch.py` | Which files an entry needs; downloads |
| `install.py` | `install_chem_data` and `build_containers` (data and Docker images some steps need), and `remove_chem_data` and `remove_containers` |
| `presets.py`, `fasta/` | The task force's definitions, `covid()` and `influenza()`, and their reference sequences |
| `validate/` | The validation steps (see [](validate/index.md)) and the Dockerfiles of AUSPEX and Haruspex |

## What is reused from the previous code

`tfvp` replaces the previous `update` pipeline and keeps the previous
validation steps:

- **Used as they are:** the step classes in `validate/` (`xtriage`, `cablam`,
  `clashscore`, `reduce`, `molprobity`, `charts`, `pdb_redo`, `auspex`,
  `haruspex`, `em_map_fit`, `checkmymetal`), with their shared base
  (`validate/base.py`: `Entry`, `ValidationStep`, `validation_summary.json`),
  the Docker containers (`validate/docker_service.py`) and the per-entry
  README (`validate/readme.py`, now written by `update()` with the
  Overview taken from the database). `Database` creates the step objects, runs
  each on an entry and records the outcome. The steps themselves only gained
  `version`, `metrics` and `missing_requirements`.
- **Removed:** `validate/orchestrator.py`'s `run_pipeline`, which walked a
  pandas DataFrame. `Database` uses only its list of steps
  (`VALIDATION_STEP_CLASSES`), its container settings and
  `find_structure_files`.
- **Replaced and removed:** the old `update/` pipeline. The RCSB search (`query.get_ids`)
  became `rcsb.py`; protein assignment (`query.get_proteins`) became
  `attributes.FastaMatch`; `query.get_df` became the database; downloads and
  the structure-factor conversion (`io.py`) became `fetch.py`. Superseded
  entries are now marked from RCSB metadata instead of being deleted.
- **Moved into the package:** `scripts/setup_chem_data.py` became
  `install.install_chem_data` and `scripts/setup_validation_containers.sh`
  became `install.build_containers`; the Dockerfiles are in
  `validate/docker/`.

## Not yet done

- The old pipeline's weekly reports, sequence alignment and RMSD.

See [the design](../design.md) for the plan.
