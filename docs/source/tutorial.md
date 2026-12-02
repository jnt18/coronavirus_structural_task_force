# Tutorial: your own validation project

This tutorial sets up a project that validates SARS-CoV-2 structures, runs it,
looks at the results, and then changes it. The same steps work for any
organism or any other RCSB search, in a script or in a Jupyter notebook.

## 1. Install

```bash
pip install "cstf[validate] @ git+https://github.com/thorn-lab/coronavirus_structural_task_force"
```

Without `[validate]` you get searching, downloading and the database, and
only the validation steps `pdb_redo` and `checkmymetal`; the extra adds
cctbx, servalcat and BioTEMPy for the others. Some steps also need data or
Docker images that pip cannot install. Both functions state the size and
ask before downloading anything:

```python
import cstf
cstf.install_chem_data()                            # clashscore, molprobity, cablam, reduce, charts
cstf.build_containers(auspex=True, haruspex="cpu")  # Docker images for auspex and haruspex
```

Steps whose tools are missing are skipped with a message saying how to
install them, so the defaults work on any machine.

## 2. Write a query

Write the search with rcsb-api's search classes. For this tutorial: every
entity whose source organism is SARS-CoV-2 (taxonomy ID `2697049`):

```python
from rcsbapi.search import AttributeQuery, TextQuery

sars2 = AttributeQuery("rcsb_entity_source_organism.taxonomy_lineage.id", "exact_match", "2697049")
```

Queries combine with `&`, `|` and `~`, for example
`sars2 & TextQuery("protease")`; see
<https://rcsbapi.readthedocs.io/en/latest/search_api/query_construction.html>.

You can also build the search on <https://www.rcsb.org> (**Advanced
Search**), click **Search API** above the results and save the JSON as
`sars-cov-2.json`. That file works as a query too, unchanged. `cstf` uses
its `query` part and ignores paging and sorting. It keeps
`results_content_type`, so computed models stay excluded.

Either way, `cstf` adds a date range itself and stores the query in the
database, so the file is not needed again after the project is defined.

## 3. Define the project

```python
import cstf

project = cstf.Project(
    "myproject/sars.sqlite",                 # the database
    data_root="myproject",                   # the downloaded data go here
    queries={"sars-cov-2": sars2},           # or {"sars-cov-2": "sars-cov-2.json"}
)
```

```text
Creating new database at /…/myproject/sars.sqlite
```

The database and the data root can be anywhere and have any name. Paths are
relative to the current working directory. The database stores the
definition, with the data root relative to itself, so the project can be
reopened from it, and moved.

Two optional arguments decide how the entry folders are named:

- `attributes` are values stored for every polymer entity. By default,
  `protein` is the UniProt protein each entity comes from, with polyproteins
  split, so the main protease is "3C-like proteinase nsp5".
- `layout` is a template over the attributes and `entry`, `query`, `method`
  and `year`. The default is `"{query}/{protein}/{entry}"`.

## 4. First run

```python
project.update(start="2026-11-11", end="2026-11-12", file_types=["cif", "pdb", "mtz"],
               steps=["xtriage", "cablam", "clashscore"])
```

`update` first searches for entities released or revised in those two days,
names them (the `protein` attribute) and gives each entry a folder, such as
`myproject/sars-cov-2/3C-like_proteinase_nsp5/39kl/`. Only then does it work
through the entries one by one: it downloads the chosen file types (no EM
maps here) and runs the three steps. Downloads run a couple of entries ahead
of validation. A progress bar shows each stage.

To see what a search finds before downloading anything, switch the other
two stages off, look, and then run without searching again:

```python
project.update(start="2026-11-11", end="2026-11-12", download=False, validate=False)
project.entries().select("id", "protein", "path")
project.update(search=False, file_types=["cif", "pdb", "mtz"], steps=["xtriage", "cablam", "clashscore"])
```

`start="beginning"` searches everything (about 7,000 SARS-CoV-2 entries). A
short range is a quicker way to try things out.

## 5. Look at the results

```python
project.status(["xtriage", "cablam", "clashscore"])
```

```text
┌────────────┬──────┬───────┬──────────┬────────────────┬───────┐
│ step       ┆ done ┆ error ┆ no_input ┆ not_applicable ┆ to_do │
╞════════════╪══════╪═══════╪══════════╪════════════════╪═══════╡
│ xtriage    ┆ 10   ┆ 0     ┆ 0        ┆ 1              ┆ 0     │
│ cablam     ┆ 11   ┆ 0     ┆ 0        ┆ 0              ┆ 0     │
│ clashscore ┆ 10   ┆ 1     ┆ 0        ┆ 0              ┆ 0     │
└────────────┴──────┴───────┴──────────┴────────────────┴───────┘
```

xtriage is not applicable to the one cryo-EM entry. A failed step is not run
again automatically. Once you have fixed the cause, run
`project.update(steps=[...], search=False, download=False, retry_failed=True)` with the
same steps.
The error message is in the database (see below) and in the entry's
`validation/validation_summary.json`.

The numbers, one row per entry:

```python
project.metrics(["xtriage.d_min", "cablam.outliers_percent", "clashscore.clashscore"])
```

```text
┌──────┬───────────────┬─────────────────────────┬───────────────────────┐
│ id   ┆ xtriage.d_min ┆ cablam.outliers_percent ┆ clashscore.clashscore │
╞══════╪═══════════════╪═════════════════════════╪═══════════════════════╡
│ 39kl ┆ 1.53          ┆ …                       ┆ null                  │
│ 7vbd ┆ 1.94          ┆ …                       ┆ 2.61                  │
└──────┴───────────────┴─────────────────────────┴───────────────────────┘
```

A metric is named `step.metric`, or just `metric` where only one step has it
(`clashscore` alone is ambiguous: MolProbity reports one too).
`project.metrics()` gives all of them. Each step's `metrics` says what the
numbers are and which direction is better (see `src/cstf/README.md`).

`project.entries()` is a polars DataFrame with one row per entry: its
title, method, dates, revision, queries, a column per attribute (by
default the UniProt names) and folder. The resolution and R values as
deposited are metrics too, of the step `deposited`:
`project.metrics(["deposited.resolution", "deposited.r_free", "molprobity.r_free"])`.

Each entry folder has a `README.md` and a `validation/` folder with every
tool's output. Everything is also in the database, one table per kind of
record. `project.tables()` lists them, and `project.sql` reads them as a
polars DataFrame:

```python
project.tables()                          # ['meta', 'query', 'coverage', 'entry', 'entity', ...]
project.sql("SELECT * FROM validation")   # each step's outcome per entry, with the full result as JSON
```

Each attribute is a column: entry-level ones of the `entry` table (which
also has each entry's title), entity-level ones such as the UniProt names
(`protein`) of the `entity` table. To combine tables, write a join:

```python
project.sql("""
    SELECT e.id, e.title, m.value AS r_free
    FROM entry e JOIN metric m ON m.entry_id = e.id
    WHERE m.step = 'molprobity' AND m.name = 'r_free'
""")
```

If you prefer pandas, read the database with pandas directly:

```python
import sqlite3
import pandas as pd

with sqlite3.connect(project.database) as db:
    r_free = pd.read_sql_query("SELECT entry_id, value AS r_free FROM metric "
                               "WHERE step = 'molprobity' AND name = 'r_free'", db)
```

(`.to_pandas()` on any polars DataFrame works too, with `pyarrow`
installed.) `project.config()` shows the project's definition: database,
data root, queries, attributes and layout.

## 6. Run it again

In a new session, for example once a week, open the project from its
database and run again:

```python
project = cstf.Project.open("myproject/sars.sqlite")
project.update(file_types=["cif", "pdb", "mtz"], steps=["xtriage", "cablam", "clashscore"])
```

`start` defaults to `"last_update"`: each query continues from the last day it
was searched up to, today. Only new or revised entries are downloaded, and
only entries without an up-to-date result are validated. If a run is
interrupted, by a crash, Ctrl-C or a lost connection, run it again and it
continues where it stopped; files that finished downloading are kept.
`Project.open` fails if the file does not exist, so a mistyped path never
creates a new project.

To add a step or a file type, run again with it included. Only what is
missing is done. `search=False, download=False` skips the search and the
downloads and only validates the files you have, so this runs just
MolProbity:

```python
project.update(steps=["xtriage", "cablam", "clashscore", "molprobity"], search=False, download=False)
```

Steps that had no input, such as xtriage before the `mtz` file type was
downloaded, run again once the file is there. `validate=False` is the
opposite: it only searches and downloads.

If you give dates that leave a gap, you get a warning, for example:

```text
UserWarning: Query 'sars-cov-2' has never been searched for 2026-11-13 to 2026-11-19; entries
released or revised then are missing. Run with start/end set to fill the gap.
```

To fill everything before your first range, run once with
`project.update(start="beginning", end="2026-11-10")`.

## 7. Keep only the numbers

The validation outputs in each entry's `validation/` folder and the
database are the results; the downloaded files are only inputs. With
`keep_files=False`, `update()` deletes each entry's input files once it is
validated, so only a few entries' files are on disk at a time:

```python
project.update(file_types=["cif", "pdb", "mtz"], steps=["xtriage", "cablam", "clashscore"], keep_files=False)
```

It deletes only files it downloaded itself, so files from earlier runs are
kept. If you later add a step that needs the deleted files, `update()`
downloads them again.

## 8. Organise by RCSB attributes

Any field of RCSB's data API can be an attribute, as an `RcsbAttribute`. For example, to sort
entries by journal and then by protein, add the journal and a layout that
uses it when opening the project; what you pass is added to the stored
definition:

```python
from cstf.attributes import RcsbAttribute

project = cstf.Project.open(
    "myproject/sars.sqlite",
    attributes={"journal": RcsbAttribute("rcsb_primary_citation.journal_abbrev")},
    layout="{journal}/{protein}/{entry}",
    accept_changes=True,                    # the layout changes, see below
)
project.update(validate=False)              # fetches the journal for existing entries and moves the folders
project.entries().select("id", "journal", "protein", "path")
```

The path says where the values belong. The journal is a field of the
entry, so it is stored once per entry (`project.attributes["journal"].level`
is `"entry"`); the protein belongs to each polymer entity. Entry fields can
also be written as seen from an entity, `entry.rcsb_primary_citation.journal_abbrev`.
The fields are listed at <https://data.rcsb.org/data-attributes.html>, and
`find_paths` looks up the full paths of a field name in RCSB's schema:

```python
from cstf.rcsb import find_paths

find_paths("journal_abbrev")   # [..., 'entry.citation.journal_abbrev', 'entry.rcsb_primary_citation.journal_abbrev', ...]
```

rcsb-api checks the path when you create the `RcsbAttribute`, without a
request, so a mistake shows before the project sees it:
`RcsbAttribute("ncbi_scientific_name")` fails and lists the two full paths
that end in that name. An entry's value in the layout is its entry-level
value, or the values of its entities, sorted and joined with `-`.

Fields can also share one folder name: `layout="{journal}_{protein}/{entry}"`
gives folders such as `Nature_Spike_protein_S1/7kmg`.

## 9. Change the definition

`cstf.Project.open(database, ...)` adds what you pass to the stored
definition; `cstf.Project(database, ...)` replaces it with the full
definition you give (the way to remove something).

- **Additions just work:** a new query or a new attribute. A new query
  must be searched from the beginning once:

  ```python
  sars1 = AttributeQuery("rcsb_entity_source_organism.taxonomy_lineage.id", "exact_match", "694009")
  project = cstf.Project.open("myproject/sars.sqlite", queries={"sars-cov": sars1})
  project.update(start="beginning", queries=["sars-cov"])
  ```

- **Changes to what is stored need confirmation:** changing or removing a
  query or an attribute, or changing the layout, data root or database.
  Defining the project then fails and says what would change:

  ```text
  cstf.project.SettingsChanged: The definition changes what this project was built with:
    - the layout changed from '{query}/{protein}/{entry}' to '{journal}/{protein}/{entry}' (folders will move)
  Undo the changes, or pass accept_changes=True to apply them.
  ```

  With `accept_changes=True` the changes apply. `project.layout()` moves the
  entry folders; the next `update()` also does it.

## 10. Compute your own attributes

An attribute is any object with a `compute` method that returns a value
per entity (or per entry, with `level = "entry"`; a list of values, with
`many = True`). Attributes are computed in the
order they are defined, and each one sees the values of those before it.
For example, a category of your own that separates antibody fragments from
the rest, using RCSB's description of each entity:

```python
# my_attributes.py
class Antibody:
    def compute(self, records):
        return {r["id"]: "antibody" if "Fab" in (r["description"] or "") else "other" for r in records}
```

```python
from cstf.attributes import RcsbAttribute
from my_attributes import Antibody

project = cstf.Project.open("myproject/sars.sqlite", attributes={
    "description": RcsbAttribute("rcsb_polymer_entity.pdbx_description"),
    "kind": Antibody(),
}, layout="{query}/{kind}/{protein}/{entry}", accept_changes=True)
```

`compute` gets one dict per entity, `{"id", "entry_id"}` plus the value of
each attribute defined before it (for an entry-level attribute, one per
entry: `{"id"}` plus the list of its entities' values). It is called
only for those with no value yet: new ones, those of revised entries, and
all of them when the attribute, or one before it, is added or changed. A
query only stores the entities it matches. The SARS-CoV-2 taxonomy query,
for example, stores no antibodies at all, so a category like this matters
for queries that match whole complexes.

The database records the attribute as `my_attributes:Antibody`, and
`Project.open` recreates it, as long as `my_attributes` can be imported. If
your class takes arguments, give it a `settings()` method that returns them
as a dict. A class defined in a notebook cell cannot be recreated; pass it
when opening, `cstf.Project.open("myproject/sars.sqlite", attributes={"kind": Antibody()})`.

An attribute that fetches data from elsewhere can take a second argument,
`compute(records, context)`. `context.cache` keeps the data in the project
database, so it is fetched only once, and `context.rcsb` is the project's
RCSB client (`context.rcsb.polymers(ids)` gives polymer types and
sequences). That is how the built-in ones work:

- **`UniProtMatch()`**, the default `protein`, has these options:
  `unmatched=""` leaves out entities with no UniProt entry, such as
  antibodies, so an RBD-antibody complex (with a query that matches both)
  goes to `Spike_protein_S1/`. `rename={"3C-like proteinase nsp5": "mpro"}`
  uses your own names.
- **`FastaMatch`** names each entity after the reference sequence it
  matches in your own FASTA files. With it, the original task force folders
  are:

  ```python
  from cstf.attributes import FastaMatch

  cstf.Project(..., attributes={"protein": FastaMatch(["fasta/seq_SARS-CoV-2.fasta"])},
               layout="pdb/{protein}/{query}/{entry}")
  ```

## 11. Your own validation steps

A step is a subclass of `ValidationStep` with a `name`, an `execute` method
that does the work, and a `summarize` method that returns what to keep.
`metrics` names the numbers worth comparing across entries:

```python
import cstf
from cstf.validate.base import Metric, ValidationStep

class ResolutionCheck(ValidationStep):
    name = "resolution_check"
    version = 1      # raise it when the step changes, to redo it for every entry
    metrics = {"resolution": Metric("Resolution from the header", better="lower", unit="Å")}

    def execute(self, entry):
        import gemmi
        return gemmi.read_structure(str(entry.model_path)).resolution

    def summarize(self, entry, result):
        return {"resolution": result}

project.update(steps=["xtriage", "cablam", "clashscore", ResolutionCheck], search=False, download=False)
project.metrics(["resolution_check.resolution", "xtriage.d_min"])
```

The step runs only on entries that have no result from it yet. Its result
goes to each entry's `validation/validation_summary.json` and to the
database, like the built-in steps' results. Steps are run options, not part
of the definition, so a step class does not need to be importable later.

## 12. The website table

```python
project.website("stats.db", github="https://github.com/me/my-structures/tree/main/{path}")
```

`website()` returns the table of insidecorona.net/our-database as a polars
DataFrame, with the columns of the original website table, and with a path
also writes it, as a SQLite file with a `stats` table or as `.json`. Its
R values are the deposited ones, as on the site; `rfree="molprobity.r_free"`
takes MolProbity's recalculated values instead. Any metric, attribute or
entry field works as a source.

For anything else, the DataFrames write themselves: for example
`project.entries().join(project.metrics(), on="id").write_parquet("results.parquet")`
(lists become text with `.with_columns(pl.col(pl.List(pl.String)).list.join("; "))`
before `write_csv`).

`update()` writes each entry's `README.md` as it validates it.
`project.update(search=False, download=False, validate=False, readme="all")`
rewrites all of them, for example after adding an attribute: the Overview
lists the entry's attributes and queries.
