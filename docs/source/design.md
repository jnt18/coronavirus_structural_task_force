# Design: the database, its definition and the user interface

Status: steps 1 to 8 of the order of work are implemented (`tfvp.database`,
`tfvp.store`, `tfvp.rcsb`, `tfvp.attributes`, `tfvp.layout`, `tfvp.fetch`,
`tfvp.settings`, `tfvp.install`); step 9 is a proposal. There is no command
line: a database is used from Python, and a scheduled job is a short script
that opens the database and calls `update()`. Backward compatibility with the
pickled DataFrames and the original `stats.db` is not a goal.

## Goals

1. **The main product is the validation numbers** described in Croll et al.
   (2021), "Making the invisible enemy visible": per-entry quality indicators
   for every structure that matches a query, kept up to date weekly. They live in
   one SQLite database per repository. Structure files and per-entry folders
   (for example on GitHub) are an optional, second product.
2. **Anyone can set up their own pipeline.** The defaults work with almost no
   configuration. Every part can be replaced on its own (the query, the
   attributes stored per entity, the folder layout, which files are downloaded, the
   validation steps, the exports) without rewriting the rest.
3. **No wasted work.** Each stage asks the database what still needs doing
   instead of walking folders or re-processing a whole DataFrame.

## Concepts

| Concept | What it is | Default | How to change it |
|---|---|---|---|
| Database | An SQLite file (`*.sqlite`, or in memory), which holds the definition, and a data root for the downloads | Created by `Database(database_path, queries=)`; reopened by `Database.open(database_path)`, which also sets the data root before the first download | Define again with `Database(...)` |
| Query | An rcsb-api search query or Search API JSON, with a name; stored in the database as JSON | None; at least one is required | Add any time; change or remove with `accept_changes` |
| Attributes | Values stored per entity, each from an attribute class (`UniProtMatch`, `RcsbAttribute`, `FastaMatch`, your own) | `protein` = `UniProtMatch()` | `{name: object}`; add any time |
| Layout | Path template for an entry's folder | `{query}/{protein}/{entry}` | Any template over attributes and entry fields |
| Files | Which input files are downloaded (a run option) | Model, reflections, EM map | `file_types=` of each run |
| Step | One validation (a `ValidationStep`) that declares its metrics | All built-in steps whose tools are installed | Choose steps, pass options, or add your own class |
| Output | The database, plus fixed formats | README per entry (written by `update`), the website table (`website()`) | Anything else: `sql()`, `entries()`, `metrics()` as DataFrames |

Custom classes are passed to `Database` as objects, so extending the
pipeline never means editing `tfvp`.

## Queries

A query is an rcsb-api search query (`AttributeQuery(...) & TextQuery(...)`),
or the JSON rcsb.org shows under "Search API" (a file or a dict). Both are the
same thing underneath: rcsb-api's `to_dict()` gives the Search API's JSON node.
That node is what the database stores (`query` table), so reopening a database
needs neither the Python code nor the file that defined the query.

Searches run through rcsb-api (paging, retries, rate limits). A stored node
is wrapped as an rcsb-api query (`tfvp.rcsb.StoredQuery`) and combined with
the date window:
- the window is `&`-ed on: release date or revision date in range;
- the search asks for `polymer_entity` results (entities are needed for
  per-entity attributes), whatever the copied JSON says;
- copied `request_options` such as paging and sorting are ignored, except
  `results_content_type`.

Originally queries were JSON files only: that is what rcsb.org's query
builder exports, it is plain data that a database file could reference, and
it kept `tfvp` independent of rcsb-api's object model. With the definition
in the database, the JSON is still the stored form, but users can write
queries in Python with rcsb-api instead of copying files.

Queries can be added after the database is created. Each query records the
date ranges it has been searched for (`coverage` table). Entries matching
several queries are stored once and linked to each query. If a query
changes, its coverage is reset and it is searched again from the beginning.

## Date ranges and resuming

`update()` takes `start` and `end`.

- **Values.** `end` is `"today"` (default) or a date. `start` is
  `"last_update"` (default: the last day each query was searched up to; that
  day is searched again, to catch later releases on the same day),
  `"beginning"`, or a date. `"last_update"` is an error for a query that has
  never been searched, so the default never silently means "everything";
  `queries=` restricts a run to some queries, e.g. a newly added one.
- **Gaps.** After a run, the searched ranges of each query are merged. If
  they do not join up (for example 1 January–1 February, then 1
  March–1 April), a warning names the missing days and how to fill them.
- **Resuming.** A range is recorded as searched only after its entries are
  stored. Downloading and validating are driven by the database, not by the
  date range: every run finishes what earlier runs left. A file is downloaded
  again only if it is missing, failed, or belongs to an older revision of
  the entry. A step runs again only if it has no result, the entry was
  revised, the step's `version` went up, it had no input (or did not apply)
  and a file was downloaded after it, or `force`/`retry_failed` asks for
  it. So adding a file type or a step later is just running again with it.
  Files are written to `*.part` first, so an interrupted download never
  leaves a truncated file.
- **`search=False, download=False`** validates every downloaded entry that
  needs a step (or only `entries=`), without contacting RCSB.

The presets of the old update pipeline (`update/config.py`, now removed)
become rcsb-api queries that ship with the package.

## Attributes and layout

Attributes are what the database knows about its entries beyond what tfvp
itself needs, and what names things. Attributes are part of the definition,
so each one is a column: an `"entity"` attribute a column of the `entity`
table (a value per polymer entity), an `"entry"` attribute a column of the
`entry` table. Columns are added, dropped or emptied as the definition
changes (`Store.sync_attribute_columns`); `attribute_done` records which
values were computed, since a computed value may be NULL. A value is a
single number or text (typed: RCSB's schema gives `RcsbAttribute`'s type),
or for attributes with `many = True` a JSON list. This replaced two
name/value tables of JSON lists, which needed `json_each` and a join for
every question.

Besides the attribute columns, `entry` only keeps what tfvp needs to run:
method (which files), dates and version (revisions), EMDB IDs (maps),
`has_experimental_data`, folder and supersession, plus the title, which
is fetched with every entry because READMEs and the website show it;
`entity` only links entities to entries. Descriptions, organisms and so on
are attributes (the default is `protein`). Numbers as
deposited (resolution, R-work, R-free) are metrics of the step `deposited`,
in the same `metric` table as the validation numbers, so deposited and
recalculated values compare in one place. The layout turns an entry's
attributes and fields into a path.

Every attribute is an object with `compute(records[, context])`, so each
source of values is its own class, and the database treats them all the
same. Attributes are computed in definition order, and each record carries
the values of the attributes before it (an entity sees its entry's
entry-level values, an entry the union of its entities' values), so rules
build on stored values instead of on a fixed set of entity fields. Changing
an attribute recomputes it and every attribute after it; so does
reordering, which is a structural change.

- **`RcsbAttribute(path)`**: a field of RCSB's data API, for example
  `"rcsb_polymer_entity.pdbx_description"` (RCSB's macromolecule name),
  `"rcsb_entity_source_organism.rcsb_gene_name.value"` or
  `"rcsb_primary_citation.journal_abbrev"`. The path decides the level:
  RCSB's `CoreEntry` and `CorePolymerEntity` types share only `rcsb_id`
  (and `entry`), so a path that exists only from an entry, or starts with
  `entry.` (the entry seen from an entity), is an entry field and is
  stored once per entry; any other is an entity field. The path is checked
  with rcsb-api when the attribute is created, without a request; rcsb-api
  silently completes a unique short path, so tfvp also requires the full
  one (the values are only found there). `tfvp.rcsb.find_paths(name)` lists
  the full paths of a field name.
- **`UniProtMatch()`** (the default `protein`): the UniProt protein, see below.
- **`FastaMatch(paths)`**: the original pipeline's sequence-similarity search
  against curated FASTA files (then entity-to-entity similarity for the rest).
- **Your own class**, for example a category from the description ("Fab
  heavy chain" → `antibody`). RCSB has no antibody annotation, and a
  query only stores the entities it matches, so categories are left to
  queries and attributes of your own rather than built in. Other databases
  with their own fields would each get a class like `RcsbAttribute`.

`UniProtMatch` needs no configuration. RCSB already maps each entity to a
UniProt entry and the residues it covers (`rcsb_polymer_entity_align`), so
only the UniProt entries the database's entities point to are fetched; the
"proteome" builds itself from the queries.

- **Split proteins.** Proteins cut into separate products (polyproteins:
  SARS-CoV-2 nsp1–16 all come from ORF1ab; spike S1/S2) are named after
  the "Chain" feature that best matches the covered residues (overlap over
  union). Any other product that lies mostly inside the region is added,
  for fused constructs. All other proteins get UniProt's protein name
  (nested features such as "Processed angiotensin-converting enzyme 2" are
  ignored).
- **Unmapped entities** (new or engineered) are aligned locally with the
  UniProt entries already known; the rest get `unmatched`.
- **Cache.** Attributes whose `compute` takes a `context` get the RCSB
  client and a cache in the database (`cache` table). Fetched UniProt
  entries are stored there. Nothing is fetched twice, and names stay
  stable: a later UniProt rename does not split a protein's entries over
  two folders. Products shared by several entries (pp1a and pp1ab) keep
  the first name used.

This replaces separate "labellers": a label is just an attribute that is
computed rather than fetched. An entry's value is its entry-level values,
or its entities' values, sorted and unique. Layout templates can use every attribute plus `{entry}`,
`{query}`, `{method}`, `{year}` and Python format specs;
`{query}_{protein}/{entry}` puts two fields in one folder name,
`{entry[1:3]}/{entry}` gives the wwPDB-style split layout, and the original
repository is `pdb/{protein}/{query}/{entry}` with a `FastaMatch` protein.
A path is stored in `entry.path`; when the layout or an attribute changes,
the folders move.

## Validation

`ValidationStep` (in `tfvp.validate.base`) has three class-level hooks
besides `name`, `execute` and `summarize`:

```python
class ClashscoreStep(ValidationStep):
    name = "clashscore"
    version = 1                                    # raise to redo the step everywhere
    metrics = {"clashscore": Metric("Clashscore", better="lower")}

    @classmethod
    def missing_requirements(cls):                 # None, or why it cannot run here
        return chem_data_missing()
```

`summarize()` keeps returning a dict. The values named in `metrics` (or
computed from the dict by a `Metric`'s `extract`) are also written to the
`metric` table, so the numbers from the paper can be compared across all
entries without parsing JSON; `Database.metrics()` returns them as one wide
table. Results already in the database get numbers when metric definitions
change, without re-running anything. A step that cannot run (no `chem_data`,
no Docker image) is reported once per run and left out; `status()` shows why.
`steps` accepts built-in names and `ValidationStep` subclasses alike.

A step is re-run for an entry when:

- it has no result for that entry;
- the entry was revised after the result;
- the step's `version` is higher than the one recorded;
- it had no input or did not apply, and a file was downloaded since;
- it failed earlier and `retry_failed=True` is given (or `force=True`).

The per-entry `validation/` folders, including `validation_summary.json`,
are always kept: they are the verifiable source of every number in the
database. `Database.reindex()` rebuilds the database's records from them (and
records complete downloaded files), for example after copying folders into a
new database.

## One way to run

`update()` does everything. It searches first, completely: each query in
batched rcsb-api requests (search, then entry metadata), then the
attributes, then the folders. Then, for each entry that needs it, it
downloads its files and validates them. A background thread downloads at
most `prefetch` (default 2) entries ahead of the one being validated;
validation and all database writes stay on the main thread. Four switches
cover the other cases:

| Argument | Default | `False` means |
|---|---|---|
| `search` | `True` | No search: work on the entries already found (e.g. after a search-only run) |
| `download` | `True` | No downloads: validate files already downloaded that need a step |
| `validate` | `True` | Only search and/or download |
| `keep_files` | `True` | Delete the input files this run downloaded once the entry is validated; disk use stays at a few entries' files |

`keep_files=True` is the default, so nothing is deleted unless asked for:
- **Kept files.** A repository like the original keeps them, and later
  steps (`search=False, download=False`) need them.
- **Deleted files.** `keep_files=False` deletes only the input files the run
  downloaded itself, so files from earlier runs are kept. Deleted inputs
  stay in the `file` table (with their source URL and revision) and are
  downloaded again when a later step needs them.
- **Search first.** `download=False, validate=False` only searches, so the
  entries, their attributes and their planned folders can be looked at
  (`entries()`) before anything is downloaded; `search=False` then
  downloads and validates them.
- **Contradictions.** All three off has nothing to do, and
  `validate=False, keep_files=False` would delete what it downloads; both
  raise `ValueError`.

Superseded entries are kept and marked (`entry.superseded_by`), with their
numbers, because those numbers may already be cited. They are excluded from
the default views and from new validation runs.

## Interfaces

### Python

The **definition** (what the database contains and where it goes) is given
to `Database` and stored in its SQLite file (`meta` and `query` tables),
with the data root relative to the file. There is no separate project
file: the first time, the database path comes with the definition; after
that, `Database.open(database_path)` is enough. The data root is needed
only to download and validate, so it can come later, with
`Database.open(database_path, data_root=...)`. **Run options** (file types,
validation steps, step options) are arguments of `update`, so adding a step
later is just running again with it. All defaults are explicit values, not
`None`. Custom classes are passed as objects and stored as import path plus
settings. The Coronavirus Structural Task Force setup (also `tfvp.presets.covid()`):

```python
import tfvp
from tfvp.attributes import FastaMatch
from tfvp.presets import FASTA_DIR
from rcsbapi.search import AttributeQuery

lineage = "rcsb_entity_source_organism.taxonomy_lineage.name"
sars2 = AttributeQuery(lineage, "exact_match", "Severe acute respiratory syndrome coronavirus 2")
sars = AttributeQuery(lineage, "exact_match", "Severe acute respiratory syndrome-related coronavirus") & ~sars2

db = tfvp.Database(
    "data/tfvp.sqlite", data_root="data",
    queries={"SARS-CoV": sars, "SARS-CoV-2": sars2},
    attributes={"protein": FastaMatch([FASTA_DIR / "SARS-CoV.fasta", FASTA_DIR / "SARS-CoV-2.fasta"])},
    layout="pdb/{protein}/{query}/{entry}",
)                                             # prints when it creates the database
db = tfvp.Database.open("data/tfvp.sqlite")   # later sessions; fails if the file is missing

steps = ["pdb_redo", "xtriage", "molprobity", "cablam", "clashscore", "em_map_fit", "auspex", "haruspex"]
run = dict(download=True, validate=True, steps=steps)
db.update(start="beginning", **run, step_options={"em_map_fit": {"timeout": 7200}})
db.update(**run)                              # weekly: start="last_update"
db.update(search=False, validate=True, steps=[*steps, "checkmymetal"])   # a new step on the files there are

db.entries()                                 # polars DataFrame, one row per entry
db.status(steps)                             # counts per step: done / to do / failed
db.metrics(["clashscore.clashscore", "deposited.r_free"])   # wide table, one row per entry
db.website("site/stats.db")                  # the insidecorona.net table (also returned)
db.sql("SELECT id, title FROM entry")        # anything else
```

`start` is `"last_update"` (default), `"beginning"` or a date;
`"last_update"` is an error for a query never searched, so a new query is
started deliberately (`update(start="beginning", queries=["new"])`).

`Database.open(database_path, ...)` adds what is passed to the stored definition
(new names added, stored names replaced, `layout`/`data_root` replaced), so
adding a query does not mean repeating every other one; `Database(...)`
gives the full definition, which is how something is removed. Either way,
the result is compared with what the database holds. Additions (a query, an attribute) apply; changing or
removing a query or attribute, reordering attributes, or changing the layout or data root raises
`SettingsChanged`, listing the changes, unless `accept_changes=True` is
passed. `Store` only records; the comparison is done by `Database` and
`tfvp.settings`.

A computed attribute is saved as its import path plus the arguments from
its `settings()` method and is recreated by `Database.open`; if that fails
(for example a class defined in a notebook), it is passed when opening,
`Database.open(database_path, attributes={"kind": Antibody()})`.

Attribute values are computed once per entity or entry: for new ones, those
of revised entries, and all of them when an attribute (or one before it) is
added or changed. An attribute's optional `check(context)` runs when it is
added. Every attribute is a layout field and an `entries()` column.

RCSB metadata (entries, UniProt mappings, polymer sequences, `RcsbAttribute` values)
is fetched with rcsb-api's `DataQuery`, in concurrent batches. It calls
`asyncio.run`, which fails inside Jupyter's running loop, so `tfvp` runs it in
a worker thread. Downloads also run in a background thread with their own event
loop and hand results to the caller's thread, which alone writes to the
database. Progress bars use `tqdm.auto` (widgets in notebooks, text in
terminals).

The stages of the search are also methods (`select`, `fetch_attributes`,
`layout`), so a notebook can run them one at a time.

### The website table

There is no general export: `entries()`, `metrics()` and `sql()` return
DataFrames, which write themselves. The one fixed format is the table of
insidecorona.net/our-database, so it has its own method:
`db.website(path="", **sources)` returns it (the columns of the
original `stats` table, each filled from an entry field, `query`, an
attribute or a metric; R values default to the deposited ones, as on the
site) and with a path writes it as SQLite (`stats` table) or JSON. Each
entry's `README.md` is written by `update()` (`tfvp.database.readme`) for
every entry it validates; `readme="all"` rewrites the others too.

## Database schema

```text
query(name PK, json, added, watermark)
entry(id PK, title, method, release_date, revision_date, version, emdb_ids,
      has_experimental_data, path, superseded_by, added, updated,
      <one column per entry-level attribute>)
entity(id PK, entry_id FK, <one column per entity-level attribute>)
entity_query(entity_id FK, query FK)                 -- many-to-many
attribute_done(level, id, name)                      -- which values were computed
cache(namespace, key, value JSON, fetched)           -- e.g. UniProt entries
file(entry_id FK, kind, path, source_url, revision, fetched)
validation(entry_id FK, step, step_version, entry_version, status,
           result JSON, error, started, finished)
metric(entry_id FK, step, name, value REAL)          -- one row per number; step "deposited" for header values
run(id PK, kind, started, finished, start_date, end_date, summary JSON)
schema_version(version)
```

Views give the common shapes: entries with their entities' attributes
combined (replacing `aggregate=True`), `metrics_wide` (one column per metric)
and `website` (the columns the insidecorona.net table needs). The website
reads the database directly. Entries whose entities have several values go
in one folder, with the values sorted and joined (`proteinA-proteinB`), as in
the original. Dates are ISO
text. Only `sqlite3` from the standard library is used; schema changes go
through numbered migrations.

## DataFrames

Inside `tfvp`, stages talk to the database and pass plain Python objects.
DataFrames only appear in what users get back: the views (`entries()`,
`metrics()`, `status()`) and `db.sql(...)`, which reads a table or
combines several (`db.tables()` lists their names).
SQL is the way to join tables, rather than a DataFrame API of tfvp's own;
pandas users read the same SQL with `pandas.read_sql_query` on
`db.database_path`.
They are polars DataFrames: polars avoids pandas' date handling and is
stricter about types, and `.to_pandas()` remains one call away. At about
10,000 entries the choice makes no difference to speed; the time goes to
RCSB, downloads and the validators.

## Order of work

1. **Done.** Storage layer and `Project`, now `Database` (schema, migrations, query
   coverage), with select, attributes (from RCSB and computed, e.g.
   `FastaMatch`), layout, fetch, `update()`, `entries()` and `status()` (folders move when the layout or
   an attribute changes). Validation reuses `tfvp.validate`'s steps; a step's
   optional `version` attribute (default 1) already triggers re-runs.
2. **Done.** Validation scheduling: `version`, `metrics` and
   `missing_requirements` on each step, the `metric` table and
   `Database.metrics()`, custom step classes in `steps`, skipping (and
   reporting) steps whose tools are not installed, `reindex()`, and
   recording complete files left by interrupted downloads.
3. **Done.** A `UniProtMatch` computed attribute.
4. **Done.** Command line, exporters (`readme` moved here from the
   validation steps; `website`, `table`).
5. **Done.** One run method, `update(search, download, validate, keep_files)`; the
   definition in the database instead of a project file; rcsb-api for
   queries and data API requests.
6. **Done.** Tables and SQL (`db.tables()`, `db.sql`), `config()`,
   `Database` split into the `tfvp/database/` package, command line removed.
7. **Done.** Attributes as columns (typed single values, lists only for
   `many`), deposited numbers as metrics, `Database.open` adding to the
   definition, `website()` instead of exports.
8. **Done.** Installable with pip: core dependencies only for searching,
   downloading and the database; the extras `validate` (cctbx-base instead
   of cctbx, servalcat, BioTEMPy) and `render` (pyvista); cctbx imported
   only inside the steps; the setup scripts became `tfvp.install_chem_data`
   and `tfvp.build_containers`, with the Dockerfiles in the package; the old
   `update/` pipeline and `run_pipeline` removed.
9. **Partly done.** `Project` renamed `Database` (`database_path`); the
   data root is needed only to download and validate; `update()` only
   searches unless `download`/`validate` are set. The presets
   `tfvp.presets.covid()` and `influenza()` are the task force's
   definitions with their FASTA files; databases can live in memory
   (`Database()` without a file, `save()`), and
   `remove_chem_data`/`remove_containers` undo the setup. Still to do: the
   weekly reports, sequence alignment and RMSD of the old pipeline, and
   retiring the remaining scripts and pickles.

## Decisions

- `entries()` and `metrics()` return polars DataFrames.
- An entry whose entities have several values goes in one folder, `proteinA-proteinB`.
- Labels are attributes; there are no separate labellers.
- Superseded entries are kept and marked, not deleted.
- The website reads the database file itself.
- Input files are deleted only by `update()`; validation outputs are always kept.
