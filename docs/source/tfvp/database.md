# `tfvp.database`

`tfvp.Database` is defined once and run again and again: its definition (queries, attributes, layout) is stored in its SQLite file, and `update()` searches, downloads and validates. The class is put together from one mixin per part, in the modules of `tfvp.database`; all of their public methods are listed under API below.

## Definition and runs

The **definition** says what the database contains and where it goes. It is
given to `tfvp.Database` and stored in the SQLite file:

| Argument | Default | Meaning |
|---|---|---|
| `database_path` | `None` | The SQLite file; `None` keeps the database in memory |
| `data_root` | `None` | Folder for the downloaded data and validation results; needed only to download and validate, so it can be given later to `Database.open` |
| `queries` | required | `{name: query}`, all queries of the database: rcsb-api queries, Search API JSON files, or that JSON as dicts |
| `attributes` | `{"protein": UniProtMatch()}` | One column each, of the `entity` or `entry` table, usable in the layout (`UniProtMatch`, `RcsbAttribute`, `FastaMatch` or your own), computed in order |
| `layout` | `"{query}/{protein}/{entry}"` | Folder of each entry inside `data_root` |

Queries are stored in the database as the JSON node RCSB's Search API
takes. So a query built with rcsb-api and one copied from rcsb.org are the
same thing, and reopening a database does not need the original file.

**Runs** go through `update()`. It searches first: every query in batched
requests, then the attributes, then the folders. Only then does it go
through the entries, downloading each one's files and validating them, with
downloads a few entries ahead of validation. Only the search is on by
default, so you look before you download:

```python
db.update(start="beginning")                            # only search
db.entries()                                            # what was found, and where it would go
db.update(search=False, download=True, validate=True)   # download and validate it
```

Its arguments, with their defaults:

| Argument | Default | Meaning |
|---|---|---|
| `start`, `end` | `"last_update"`, `"today"` | Dates to search (see below) |
| `queries`, `entries` | `"all"` | Queries to search; entries to download and validate |
| `file_types` | `FILE_TYPES` (`cif`, `pdb`, `mtz`, `em_map`) | Files to download |
| `steps`, `step_options` | `ALL_STEPS`, `{}` | Validation steps and their options |
| `search` | `True` | `False`: no search; work on the entries already found |
| `download` | `False` | `True`: download the files the entries need (needs a data root) |
| `validate` | `False` | `True`: run the validation `steps` (needs a data root); without `download`, on the files already downloaded |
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
  `search=False, validate=True` that is just the new step on the files you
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

`tfvp.Database.open(database_path, ...)` adds to the stored definition: a query
or attribute under a new name is added, one under a stored name replaces
it, and `layout` or `data_root` replace the stored ones (giving a data root
to a database without one is not a change). To remove something, call
`tfvp.Database(database_path, ...)` with the full new
definition (`db.config()` is a starting point). Adding a query or an
attribute just applies; the new attribute is fetched
for the existing entries. Other changes raise `SettingsChanged`, which lists
them: changing, removing or reordering attributes (an attribute and the
ones after it are then computed again, since they may use it), changing or
removing a query, or changing the layout or data root. Pass `accept_changes=True` to apply them. A changed query is
searched again from the beginning, and folders move to the new layout.

## Results

Views that answer the common questions, as polars DataFrames:

```python
db.entries()   # one row per entry: method, dates, queries, one column per attribute, folder
db.metrics()   # one row per entry, one column per number, e.g. "molprobity.r_free"
db.metrics(["deposited.r_free", "molprobity.r_free"])   # selected numbers; a bare name if it is unique
db.website()   # the table of insidecorona.net/our-database (see below)
db.status()    # per step: how many entries are done, failed or still to do
db.coverage()  # date ranges each query has been searched for
db.config()    # the definition: database_path, data_root, queries, attributes, layout
```

Each entry folder holds the downloaded files (unless `update()` deleted them),
a `README.md`, and a `validation/` folder with every tool's output and
`validation_summary.json`.

### Tables

Everything is in the database. `db.tables()` lists the tables, and
`db.sql(query, params)` reads them, as a polars DataFrame:

```python
db.tables()                          # ['meta', 'query', 'coverage', 'entry', 'entity', ...]
db.sql("SELECT * FROM validation")   # a whole table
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
db.sql("""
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
db.sql("SELECT en.entry_id, p.value AS protein FROM entity en, json_each(en.protein) p")
```

The database is an ordinary SQLite file (`db.database_path`), so any SQLite
client works too, for example `sqlite3 sars.sqlite` in a terminal,
or Python's `sqlite3`.

**pandas** instead of polars: read the database with pandas directly, which
needs nothing else:

```python
import sqlite3
import pandas as pd

with sqlite3.connect(db.database_path) as connection:
    validation = pd.read_sql_query("SELECT * FROM validation", connection)
    clashscores = pd.read_sql_query("SELECT entry_id, value FROM metric WHERE step = ? AND name = ?",
                                    connection, params=("clashscore", "clashscore"))
```

Any polars DataFrame above also converts with `.to_pandas()`, which needs
`pyarrow` (`pip install pyarrow`).

`db.reindex()` rebuilds the database's file and validation records from
the entry folders. Use it, for example, after copying folders into a new
db, or if the database was lost. Interrupted downloads need nothing:
complete files left on disk are recorded the next time they are needed,
instead of being downloaded again.

## The website table

`db.website()` returns the table of insidecorona.net/our-database, one
row per entry, with the columns of the original `stats` table (`pdbid`,
`datapath`, `github`, `protein`, `virus`, `method`, `hasRerefinement`,
`resolution`, `rmsd`, `rwork`, `rfree`, `description`). Given a path, it
also writes it: `.db`/`.sqlite` gives a SQLite file with a `stats` table,
which the site's `statsdb.php` can serve, and `.json` the list that page
loads.

```python
db.website("site/stats.db",
                github="https://github.com/thorn-lab/coronavirus_structural_task_force/tree/master/{path}")
```

Each column's source is an option: an entry field, `"query"`, an
attribute, or a metric. The defaults are `protein="protein"`,
`virus="query"`, `description="title"` (the entry's title), `resolution="deposited.resolution"`,
`rwork="deposited.r_work"` and `rfree="deposited.r_free"`, as on the site;
`rfree="molprobity.r_free"` shows recalculated values instead.
`hasRerefinement` is 1 where `pdb_redo` succeeded.

Anything else is a query away: `db.entries().join(db.metrics(),
on="id")` is one row per entry with all its numbers, and polars writes it
as CSV, Parquet or JSON.

## API

```{eval-rst}
.. autoclass:: tfvp.Database
   :members:
   :inherited-members:
```

```{eval-rst}
.. autoexception:: tfvp.MissingDataRoot

.. autoexception:: tfvp.SettingsChanged
```

```{eval-rst}
.. autodata:: tfvp.database.ALL_STEPS

.. autodata:: tfvp.database.DEFAULT_ATTRIBUTES

.. autodata:: tfvp.database.DEFAULT_LAYOUT
```

### `tfvp.database.readme`

```{eval-rst}
.. automodule:: tfvp.database.readme
   :members:
```
