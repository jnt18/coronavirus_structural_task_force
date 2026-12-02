# `tfvp`

`tfvp`, the task force validation pipeliner, validates every PDB entry that
matches your RCSB queries and keeps the results up to date. It generalises the pipeline of the Coronavirus Structural Task Force
([Croll et al. 2021](https://doi.org/10.1038/s41594-021-00593-7)) to any
organism, any folder layout and any set of validation steps.

A **project** is a database (`*.sqlite`) and a data root, the folder for
the downloaded data. The database holds the project's definition and records
which entries your queries matched, which files were downloaded, and the
outcome of each validation step for each entry. Every run picks up where the
last one stopped.

A step-by-step introduction is in the documentation (`docs/source/tutorial.md`).

## Installation

```bash
pip install "tfvp @ git+https://github.com/thorn-lab/coronavirus_structural_task_force"
```

This is enough to search, download, keep the database, write the entries'
READMEs and the website table, and run the validation steps `pdb_redo` and
`checkmymetal`. The other built-in steps need the `validate` extra (cctbx,
servalcat, BioTEMPy and their numeric libraries, about 0.4 GB):

```bash
pip install "tfvp[validate] @ git+https://github.com/thorn-lab/coronavirus_structural_task_force"
```

Some of them also need data or Docker images that pip cannot install. Set
them up once, from Python; each states the size and asks before downloading:

```python
import tfvp
tfvp.install_chem_data()                            # cablam, clashscore, reduce, molprobity, charts: 1.1 GB download
tfvp.build_containers(auspex=True, haruspex="cpu")  # auspex, haruspex: Docker images, ~4.5 GB
```

Downloads go to `~/.cache/tfvp`, or the folder in the environment variable
`TFVP_CACHE`. `install_chem_data(path)` uses chem_data already unpacked in
`path` without downloading; run it once in every new Python environment.
The extra `render` (pyvista, which brings VTK) adds pictures of the
Haruspex maps; the step works without them. A step whose requirements are
missing is skipped with the reason and the command that fixes it.
`tfvp.remove_chem_data()` and `tfvp.remove_containers()` delete what these
downloaded and built, after listing it and asking; data you passed to
`install_chem_data(path)` is only unlinked, never deleted.

To work on tfvp itself, clone the repository and run `uv sync` (installs
both extras and pytest), then `uv run pytest`.

## Quick start

Write the search with rcsb-api, or build it on <https://www.rcsb.org>
(Advanced Search), click **Search API** and save the JSON. Then define the
project:

```python
import tfvp
from rcsbapi.search import AttributeQuery

sars2 = AttributeQuery("rcsb_entity_source_organism.taxonomy_lineage.id", "exact_match", "2697049")
project = tfvp.Project("myproject/sars.sqlite", data_root="myproject", queries={"sars-cov-2": sars2})
project.update(start="beginning")   # search everything; per entry download and validate
```

By default each entry goes to `myproject/<query>/<protein>/<entry>`, for
example `myproject/sars-cov-2/3C-like_proteinase_nsp5/39kl/`, named after
the UniProt protein each entity comes from (see Attributes below).
Progress bars appear in the terminal and in Jupyter notebooks.

A new database is announced (`Creating new database at …`), so a mistyped
path is noticed. Paths you pass are relative to the current working
directory; the database stores the data root relative to itself, so the
project can be moved.

Without a database file, `tfvp.Project(data_root="myproject", queries=...)`
keeps the database in memory, for trying a search out;
`project.save("myproject/sars.sqlite")` copies it to a file, which
`tfvp.Project.open` opens like any other.

The Coronavirus Structural Task Force's queries (SARS-CoV, SARS-CoV-2 and
the influenza A subtypes H1N1, H3N2, H5N1, H5N8), RCSB attributes, reference
FASTA files and folder layout are in `tfvp.presets`:

```python
from tfvp import presets
from tfvp.attributes import FastaMatch

project = tfvp.Project("influenza.sqlite", data_root="data", queries=presets.queries("H1N1", "H3N2"),
                       attributes={"protein": FastaMatch(presets.fasta("H3N2")), **presets.attributes("gene")},
                       layout=presets.LAYOUT)
```

Later, for example every week, open the project from its database and run
again:

```python
project = tfvp.Project.open("myproject/sars.sqlite")
project.update()     # start="last_update": continue where the last search ended
```

`Project.open` fails if the file does not exist, so it never creates a
project by mistake. Anything passed to it is added to the stored
definition, so adding a query or an attribute does not mean repeating the
others:

```python
project = tfvp.Project.open("myproject/sars.sqlite", queries={"sars-cov": sars1})
project = tfvp.Project.open("myproject/sars.sqlite", attributes={"kind": Antibody()})
```

`project.config()` returns the definition stored in the database
(database, data root, queries, attributes, layout) as a dict;
`tfvp.Project(**config)` defines the same project again.

## Definition and runs

The **definition** says what the project contains and where it goes. It is
given to `tfvp.Project` and stored in the database:

| Argument | Default | Meaning |
|---|---|---|
| `database` | required | Database file |
| `data_root` | required | Folder for the downloaded data |
| `queries` | required | `{name: query}`, all queries of the project: rcsb-api queries, Search API JSON files, or that JSON as dicts |
| `attributes` | `{"protein": UniProtMatch()}` | One column each, of the `entity` or `entry` table, usable in the layout (`UniProtMatch`, `RcsbAttribute`, `FastaMatch` or your own), computed in order |
| `layout` | `"{query}/{protein}/{entry}"` | Folder of each entry inside `data_root` |

Queries are stored in the database as the JSON node RCSB's Search API
takes. So a query built with rcsb-api and one copied from rcsb.org are the
same thing, and reopening a project does not need the original file.

**Runs** go through `update()`. It searches first: every query in batched
requests, then the attributes, then the folders. Only then does it go
through the entries, downloading each one's files and validating them, with
downloads a few entries ahead of validation. Each of the three stages can
be switched off, so you can look before you download:

```python
project.update(start="beginning", download=False, validate=False)  # only search
project.entries()                                                  # what was found, and where it would go
project.update(search=False)                                       # download and validate it
```

Its arguments, with their defaults:

| Argument | Default | Meaning |
|---|---|---|
| `start`, `end` | `"last_update"`, `"today"` | Dates to search (see below) |
| `queries`, `entries` | `"all"` | Queries to search; entries to download and validate |
| `file_types` | `FILE_TYPES` (`cif`, `pdb`, `mtz`, `em_map`) | Files to download |
| `steps`, `step_options` | `ALL_STEPS`, `{}` | Validation steps and their options |
| `search` | `True` | `False`: no search; work on the entries already found |
| `download` | `True` | `False`: no downloads; only validate files already downloaded |
| `validate` | `True` | `False`: only search and/or download |
| `keep_files` | `True` | `False`: delete the input files this run downloaded once the entry is validated, keeping only the validation outputs and the database |
| `readme` | `True` | Write `README.md` for each entry validated in this run; `"all"` also rewrites every other entry's (e.g. after adding an attribute, which the Overview lists); `False` none |
| `force`, `retry_failed` | `False`, `False` | Re-run up-to-date steps; re-run failed steps |
| `connections`, `prefetch` | `20`, `2` | Concurrent downloads; entries downloaded ahead of validation |

What a run does:
- **Dates.** `start` is `"last_update"` (the last day each query was searched
  up to), `"beginning"`, or a date. `"last_update"` is an error for a query
  that has never been searched, so a new query is always started
  deliberately, for example `update(start="beginning",
  queries=["new-query"])`. If the dates searched for a query leave a gap, you
  get a warning that names the missing days.
- **Adding later.** Downloading and validating cover every entry that still
  needs it, not only those found in this run's dates. To add a file type or
  a step, run again with it included: only what is missing is done. With
  `search=False, download=False` that is just the new step on the files you
  have. A step
  that had no input or did not apply is run again when a file is downloaded
  after it.
- **Resuming.** Interrupting a run is safe. Downloads go to `*.part` files
  first. A file is downloaded again only if it is missing, failed, or belongs
  to an older revision of the entry, or was deleted by `keep_files=False`
  and a step needs it. A step runs again only if it has no result, the
  entry was revised, the step's `version` went up, a file arrived after it
  lacked input, or you pass `force=True` (or `retry_failed=True` for steps
  that failed).
- **Superseded entries** are kept and marked; they are not downloaded or
  validated again.

The stages of the search are also methods (`select`, `fetch_attributes`,
`layout`), for running them one at a time in a notebook.

### Changing the definition

`tfvp.Project.open(database, ...)` adds to the stored definition: a query
or attribute under a new name is added, one under a stored name replaces
it, and `layout` or `data_root` replace the stored ones. To remove
something, call `tfvp.Project(database, ...)` with the full new
definition (`project.config()` is a starting point). Adding a query or an
attribute just applies; the new attribute is fetched
for the existing entries. Other changes raise `SettingsChanged`, which lists
them: changing, removing or reordering attributes (an attribute and the
ones after it are then computed again, since they may use it), changing or
removing a query, or changing the layout or data root. Pass `accept_changes=True` to apply them. A changed query is
searched again from the beginning, and folders move to the new layout.

### Attributes and layout

Attributes are what the project stores about its entries, one column
each. They name the entry folders through `layout` and are columns of
`entries()`. Each attribute is an object that says where its values come
from, and belongs to a **level**: an `"entity"` attribute is a column of
the `entity` table (a value per polymer entity), an `"entry"` attribute a
column of the `entry` table. A value is a single number or text, or a list
(stored as JSON) for attributes with several values, such as the source
organisms of an entity. For an `RcsbAttribute` the path decides all of
this:

```python
from tfvp.attributes import FastaMatch, RcsbAttribute, UniProtMatch

tfvp.Project(..., attributes={
    "protein": UniProtMatch(),
    "organism": RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name"),
    "journal": RcsbAttribute("rcsb_primary_citation.journal_abbrev"),   # an entry field: stored per entry
}, layout="{organism}/{journal}/{protein}/{entry}")
```

- **`UniProtMatch()`** (the default `protein`) names each entity after the
  UniProt protein it comes from. It needs no setup:
  - RCSB records which UniProt entry each entity comes from and which of
    its residues it covers.
  - Only the UniProt entries the project's entities point to are
    downloaded, once, and kept in the database.
  - Polyproteins and other proteins cut into pieces are split into their
    mature products. So the SARS-CoV-2 main protease is "3C-like
    proteinase nsp5", not "Replicase polyprotein 1ab". A full-length spike
    is "Spike glycoprotein", its receptor-binding domain "Spike protein
    S1", and a fused construct gets both names ("Non-structural protein 7"
    and "8").
  - Other proteins get UniProt's protein name, for example
    "Angiotensin-converting enzyme 2". Other polymers get their polymer
    type (`rna`, `dna`).
  - Entities RCSB has not mapped (yet) are aligned with the UniProt entries
    the project already knows.

  Options:
  - `unmatched="not_assigned"` names entities that match nothing, such as
    antibodies; `""` leaves them out of folder names.
  - `rename={"3C-like proteinase nsp5": "mpro"}` uses your own names.
  - `min_identity=0.5` is the identity needed when aligning unmapped
    entities.
- **`RcsbAttribute(path)`** is any field of RCSB's data API. The fields
  are listed at <https://data.rcsb.org/data-attributes.html>. The path
  decides where the values are stored: polymer entities and entries share
  no fields in RCSB's schema (except `rcsb_id`), so a polymer entity field
  (`rcsb_polymer_entity.pdbx_description`) is stored per entity, and an
  entry field is stored once per entry, whether written from the entry
  (`struct.title`) or from the entity (`entry.struct.title`). rcsb-api
  checks the path against RCSB's schema as soon as you create the
  attribute, without a request, so a mistake shows before any project sees
  it; a path that is too short gets the full ones suggested. To look paths
  up first:

  ```python
  from tfvp.rcsb import find_paths
  find_paths("ncbi_scientific_name")   # ['rcsb_entity_host_organism.ncbi_scientific_name', 'rcsb_entity_source_organism.ncbi_scientific_name']
  find_paths("journal_abbrev")         # [..., 'entry.citation.journal_abbrev', 'entry.rcsb_primary_citation.journal_abbrev', ...]
  RcsbAttribute("struct.title").level  # 'entry'
  ```

- **`FastaMatch(paths)`** uses RCSB's sequence search against your own FASTA
  files, as the original task force pipeline did. The original repository's
  layout is `attributes={"protein": FastaMatch(["seq_SARS-CoV-2.fasta"])}`
  with `layout="pdb/{protein}/{query}/{entry}"`.
- **Your own attribute** is a class with a `compute(records)` method that
  returns `{id: value}`. Optionally it sets `level = "entry"` (default
  `"entity"`) and `many = True` if it gives several values (a list) per
  entity or entry. Attributes are computed in the order they are defined,
  and each record carries the values of the attributes before it, so a
  rule can build on what is stored:

  ```python
  class Antibody:
      def compute(self, records):
          return {r["id"]: "antibody" if "Fab" in (r["description"] or "") else "other" for r in records}

  attributes = {"description": RcsbAttribute("rcsb_polymer_entity.pdbx_description"),
                "kind": Antibody()}
  ```

  A record is `{"id", "entry_id", <earlier attributes>}` for an entity and
  `{"id", <earlier attributes>}` for an entry. An entity sees its entry's
  entry-level values; an entry sees the list of its entities' values.
  - **Data from elsewhere.** Give `compute` a second argument, `context`.
    `context.cache` keeps fetched data in the database
    (`get(namespace, keys)`, `set(namespace, values)`), and `context.rcsb`
    is the project's RCSB client (for example
    `context.rcsb.attributes("entity", ids, {"name": path})` or
    `context.rcsb.polymers(ids)` for polymer types and sequences).
  - **Checking.** An optional `check(context)` method runs when the
    attribute is added and raises `ValueError` if it cannot work.
  - **Reopening.** The database records the class's import path, its level
    and the arguments from its `settings()` method, and `Project.open`
    recreates it. If that fails (for example a class defined in a notebook
    cell), pass it when opening:
    `Project.open(database, attributes={"kind": Antibody()})`. See
    `attributes.py`.

How attributes behave:
- **When they are computed.** Values are computed once per entity or
  entry: for new ones, for those of revised entries, and for all of them
  when an attribute is added or changed (or one before it changed).
- **Folder names.** An entry's value is its entry-level values, or the
  sorted, unique values of its entities, joined with `-` in folder names. Folder names keep only
  letters, digits and `._+-`.
- **Layout fields.** Every attribute, plus `entry`, `query`, `method` and
  `year`. A layout must contain `{entry}`. Fields can share a folder name:
  `"{query}_{protein}/{entry}"` gives `sars-cov-2_3C-like_proteinase_nsp5/39kl`,
  while `"{query}/{protein}/{entry}"` nests them. Python format syntax
  works, for example `"{entry[1:3]}/{entry}"` (wwPDB style).
- **What a query brings in.** A query only stores the entities it matches.
  A taxonomy query such as "SARS-CoV-2" never stores an antibody bound to
  the spike, so that entry is named after the spike alone. To separate
  kinds of structures, use one query per kind, or an attribute of your own
  like `Antibody` above in the layout. For `Antibody` to see an antibody,
  a query has to match it.
- **What is fixed.** Besides the attribute columns, the `entry` table
  only has the title, fetched with every entry, and what tfvp itself needs
  to run: method (which files), release and revision dates and version
  (revisions), EMDB IDs (maps), `has_experimental_data`, `path` (the
  folder) and `superseded_by`. The
  `entity` table only links entities to their entry. Numbers as deposited
  (resolution, R-work, R-free) are metrics of the step `deposited`, next to
  the validation numbers.

## Validation steps

`steps` takes the names of the built-in steps (`tfvp.project.ALL_STEPS`) and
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

project.update(steps=[*tfvp.project.ALL_STEPS, ResolutionCheck])
```

Optional hooks: `check_input` (skip entries the step does not apply to),
`missing_requirements` (tools it needs) and `output_dir` (removed again if
the step fails). See `validate/base.py`.

## Results

Views that answer the common questions, as polars DataFrames:

```python
project.entries()   # one row per entry: method, dates, queries, one column per attribute, folder
project.metrics()   # one row per entry, one column per number, e.g. "molprobity.r_free"
project.metrics(["deposited.r_free", "molprobity.r_free"])   # selected numbers; a bare name if it is unique
project.website()   # the table of insidecorona.net/our-database (see below)
project.status()    # per step: how many entries are done, failed or still to do
project.coverage()  # date ranges each query has been searched for
project.config()    # the definition: database, data_root, queries, attributes, layout
```

Each entry folder holds the downloaded files (unless `update()` deleted them),
a `README.md`, and a `validation/` folder with every tool's output and
`validation_summary.json`.

### Tables

Everything is in the database. `project.tables()` lists the tables, and
`project.sql(query, params)` reads them, as a polars DataFrame:

```python
project.tables()                          # ['meta', 'query', 'coverage', 'entry', 'entity', ...]
project.sql("SELECT * FROM validation")   # a whole table
```

| Table | One row per |
|---|---|
| `entry` | PDB entry: what tfvp needs (method, dates, version, folder `path`, `superseded_by`), then one column per entry-level attribute |
| `entity` | polymer entity a query matched: `id`, `entry_id`, then one column per entity-level attribute |
| `entity_query` | query that matched an entity |
| `file` | file an entry needs: kind, URL, revision, status |
| `validation` | step run on an entry: status and full result (JSON) |
| `metric` | number: from a validation step, or as deposited (step `deposited`: `resolution`, `r_work`, `r_free`) |
| `attribute_done` | which attribute values have been computed (bookkeeping) |
| `query`, `coverage` | query (its Search API JSON); date range searched |
| `run` | `update()` run and its counts (JSON) |
| `cache` | data an attribute fetched elsewhere (UniProt entries) |
| `meta` | the definition and bookkeeping |

Attributes with several values and validation results are JSON text;
decode them with `pl.col("protein").str.json_decode()`, or in SQL with
SQLite's `json_each`. The schema is in `store.py`.

**Combining tables** is a job for SQL too. For example, each entry's title
and deposited R-free next to the clashscore:

```python
project.sql("""
    SELECT e.id, e.title, d.value AS deposited_r_free, c.value AS clashscore
    FROM entry e
    LEFT JOIN metric d ON d.entry_id = e.id AND d.step = 'deposited' AND d.name = 'r_free'
    LEFT JOIN metric c ON c.entry_id = e.id AND c.step = 'clashscore' AND c.name = 'clashscore'
    WHERE e.superseded_by IS NULL
""")
```

and one row per entity and UniProt name (`protein` has several values, so
`json_each` unpacks it):

```python
project.sql("SELECT en.entry_id, p.value AS protein FROM entity en, json_each(en.protein) p")
```

The database is an ordinary SQLite file (`project.database`), so any SQLite
client works too, for example `sqlite3 myproject/sars.sqlite` in a terminal,
or Python's `sqlite3`.

**pandas** instead of polars: read the database with pandas directly, which
needs nothing else:

```python
import sqlite3
import pandas as pd

with sqlite3.connect(project.database) as db:
    validation = pd.read_sql_query("SELECT * FROM validation", db)
    clashscores = pd.read_sql_query("SELECT entry_id, value FROM metric WHERE step = ? AND name = ?", db,
                                    params=("clashscore", "clashscore"))
```

Any polars DataFrame above also converts with `.to_pandas()`, which needs
`pyarrow` (`pip install pyarrow`).

`project.reindex()` rebuilds the database's file and validation records from
the entry folders. Use it, for example, after copying folders into a new
project, or if the database was lost. Interrupted downloads need nothing:
complete files left on disk are recorded the next time they are needed,
instead of being downloaded again.

## The website table

`project.website()` returns the table of insidecorona.net/our-database, one
row per entry, with the columns of the original `stats` table (`pdbid`,
`datapath`, `github`, `protein`, `virus`, `method`, `hasRerefinement`,
`resolution`, `rmsd`, `rwork`, `rfree`, `description`). Given a path, it
also writes it: `.db`/`.sqlite` gives a SQLite file with a `stats` table,
which the site's `statsdb.php` can serve, and `.json` the list that page
loads.

```python
project.website("site/stats.db",
                github="https://github.com/thorn-lab/coronavirus_structural_task_force/tree/master/{path}")
```

Each column's source is an option: an entry field, `"query"`, an
attribute, or a metric. The defaults are `protein="protein"`,
`virus="query"`, `description="title"` (the entry's title), `resolution="deposited.resolution"`,
`rwork="deposited.r_work"` and `rfree="deposited.r_free"`, as on the site;
`rfree="molprobity.r_free"` shows recalculated values instead.
`hasRerefinement` is 1 where `pdb_redo` succeeded.

Anything else is a query away: `project.entries().join(project.metrics(),
on="id")` is one row per entry with all its numbers, and polars writes it
as CSV, Parquet or JSON.

## What is reused from the previous code

`tfvp` replaces the previous `update` pipeline and keeps the previous
validation steps:

- **Used as they are:** the step classes in `validate/` (`xtriage`, `cablam`,
  `clashscore`, `reduce`, `molprobity`, `charts`, `pdb_redo`, `auspex`,
  `haruspex`, `em_map_fit`, `checkmymetal`), with their shared base
  (`validate/base.py`: `Entry`, `ValidationStep`, `validation_summary.json`),
  the Docker containers (`validate/docker_service.py`) and the per-entry
  README (`validate/readme.py`, now written by `update()` with the
  Overview taken from the database). `Project` creates the step objects, runs
  each on an entry and records the outcome. The steps themselves only gained
  `version`, `metrics` and `missing_requirements`.
- **Removed:** `validate/orchestrator.py`'s `run_pipeline`, which walked a
  pandas DataFrame. `Project` uses only its list of steps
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

## Modules

| Module | Contents |
|---|---|
| `project/` | `Project`, one file per part: `definition.py` (creating, opening, `config()`), `search.py` (search, attributes, folders), `files.py` (downloads), `validation.py` (steps, `reindex`), `run.py` (`update`), `results.py` (views, `tables`, `sql`), `website.py` (`website()`) and `readme.py` (each entry's README) |
| `store.py` | The SQLite database: schema, upgrades, records |
| `settings.py` | The definition as stored in the database, and which changes are structural |
| `rcsb.py` | RCSB search and metadata through rcsb-api (queries plus a date window; data API records) |
| `attributes.py` | Attributes (`UniProtMatch`, `RcsbAttribute`, `FastaMatch`) and their cache |
| `layout.py` | Folder templates |
| `fetch.py` | Which files an entry needs; downloads |
| `install.py` | `install_chem_data` and `build_containers` (data and Docker images some steps need), and `remove_chem_data` and `remove_containers` |
| `presets.py`, `fasta/` | The task force's queries, attributes, layout and reference sequences |
| `validate/` | The validation steps (see `validate/README.md`) and the Dockerfiles of AUSPEX and Haruspex |

## Not yet done

- The old pipeline's weekly reports, sequence alignment and RMSD.

See `docs/source/design.md` for the plan.
