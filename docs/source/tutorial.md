# Tutorial: your own validation project

This tutorial follows the latest structures of two subtypes of influenza A,
H1N1 and H3N2, with the queries, attributes and reference sequences of the
Coronavirus Structural Task Force (the presets in `tfvp.presets`). It
searches them, names their proteins, downloads and validates them, and then
changes the project. The same steps work for any organism or any other RCSB
search, in a script or in a Jupyter notebook. The last section maps the old
`update` pipeline's functions to `tfvp`.

## 1. Install

```bash
pip install "tfvp[validate] @ git+https://github.com/thorn-lab/coronavirus_structural_task_force"
```

Without `[validate]` you get searching, downloading and the database, and
only the validation steps `pdb_redo` and `checkmymetal`; the extra adds
cctbx, servalcat and BioTEMPy for the others. Some steps also need data or
Docker images that pip cannot install. Both functions state the size and
ask before downloading anything:

```python
import tfvp
tfvp.install_chem_data()                            # clashscore, molprobity, cablam, reduce, charts: 1.1 GB
tfvp.build_containers(auspex=True, haruspex="cpu")  # Docker images for auspex and haruspex: ~4.5 GB
```

Steps whose tools are missing are skipped with a message saying how to
install them, so the defaults work on any machine. If you only wanted to try
`tfvp` out, `tfvp.remove_chem_data()` and `tfvp.remove_containers()` delete
again what these downloaded and built (they list it and ask first).

## 2. Choose the queries

The task force's queries match polymer entities by the name in their source
organism's taxonomy lineage:

```python
from tfvp import presets

queries = presets.queries("H1N1", "H3N2")   # also "SARS-CoV", "SARS-CoV-2", "H5N1", "H5N8"
```

They are rcsb-api queries, so your own are written the same way, for
example every entity from the H5N1 lineage that is a hemagglutinin:

```python
from rcsbapi.search import AttributeQuery, TextQuery

h5n1_ha = AttributeQuery("rcsb_entity_source_organism.taxonomy_lineage.name", "exact_match", "H5N1") \
    & TextQuery("hemagglutinin")
```

Queries combine with `&`, `|` and `~`; see
<https://rcsbapi.readthedocs.io/en/latest/search_api/query_construction.html>.
You can also build the search on <https://www.rcsb.org> (**Advanced
Search**), click **Search API** above the results and save the JSON. That
file works as a query too, unchanged. `tfvp` uses its `query` part and
ignores paging and sorting.

## 3. Try it out in memory

A project without a database file keeps its database in memory. Nothing is
written except the data root, so it is a good way to see what a search
finds:

```python
import tfvp

project = tfvp.Project(data_root="data", queries=queries)
project.update(start="2026-10-28", end="2026-11-25", download=False, validate=False)
project.entries()
```

`update` searches for the entities released or revised between `start` and
`end` (dates as `"YYYY-MM-DD"`), fetches their metadata and attributes and
gives each entry a folder. `download=False, validate=False` stops there.
`start="beginning"` searches everything. `project.entries()` is a polars
DataFrame with one row per entry: its title, method, release and revision
dates, version (major and minor revision, e.g. `3.4`), the queries it
matched, its attributes and its folder.

To keep what you found, save the database to a file; the project goes on in
memory, and the file is opened again with `tfvp.Project.open`:

```python
project.save("influenza.sqlite")
```

## 4. Name the proteins

If you have FASTA files of a reference proteome, each entity can be named
after the protein it is most similar to. `FastaMatch` searches each
reference sequence with RCSB's sequence search. The presets include the task
force's files for SARS-CoV, SARS-CoV-2 and H3N2 (`presets.fasta()` lists
them); H3N2's proteins also name most H1N1 entities:

```python
from tfvp.attributes import FastaMatch

project = tfvp.Project(data_root="data", queries=queries,
                       attributes={"protein": FastaMatch(presets.fasta("H3N2"))})
```

Your own files work the same way: `FastaMatch(["my_proteome.fasta"])`, one
record per protein. Without FASTA files, leave `attributes` out: by default
`protein` is the UniProt protein each entity comes from
(`tfvp.attributes.UniProtMatch()`), with polyproteins split.

## 5. Add attributes

Attributes are values stored for every polymer entity (or entry), named
after RCSB's data API fields. The task force's are presets:

```python
presets.attributes()   # gene, source_gene, common_names, scientific_name
```

Title, version, method, dates and the deposited resolution and R values are
always stored, so they are not attributes. To find a field, search RCSB's
schema for its name and pick one of the full paths:

```python
from tfvp.rcsb import find_paths
from tfvp.attributes import RcsbAttribute

find_paths("journal_abbrev")   # [..., 'entry.rcsb_primary_citation.journal_abbrev', ...]
journal = RcsbAttribute("rcsb_primary_citation.journal_abbrev")
```

The fields are listed at <https://data.rcsb.org/data-attributes.html>.
rcsb-api checks the path when you create the `RcsbAttribute`, without a
request, so a mistake shows before the project sees it:
`RcsbAttribute("ncbi_scientific_name")` fails and lists the two full paths
that end in that name. The path also says where the value belongs: the
journal is a field of the entry, so it is stored once per entry
(`journal.level` is `"entry"`); the gene names belong to each entity.

Attributes are computed in the order given, after the protein names:

```python
attributes = {"protein": FastaMatch(presets.fasta("H3N2")), **presets.attributes("gene")}
```

## 6. Choose the folders and download

`layout` is a template for each entry's folder, over the attributes and
`entry`, `query`, `method` and `year`. The task force's folders,
`pdb/<protein>/<taxonomy>/<entry>`, are a preset. Now define the project
with a database file:

```python
project = tfvp.Project("influenza.sqlite", data_root="data", queries=queries,
                       attributes=attributes, layout=presets.LAYOUT)
project.update(start="2026-10-28", end="2026-11-25", file_types=["cif", "pdb", "mtz"],
               steps=["xtriage", "cablam", "clashscore"])
```

```text
Creating new database at /…/influenza.sqlite
```

This searches as before and then works through the entries one by one: it
downloads the chosen file types (no EM maps here; `file_types=["pdb"]` gets
only models) into folders such as `data/pdb/Neuraminidase/H3N2/9z45/`, and
runs the three validation steps. Downloads run a couple of entries ahead of
validation. A progress bar shows each stage.

The database and the data root can be anywhere and have any name. Paths are
relative to the current working directory. The database stores the
definition, with the data root relative to itself, so the project can be
reopened from it, and moved. An entry whose entities have several proteins
goes in one folder, such as `Hemagglutinin-Neuraminidase`.

Superseded entries need no extra step: an entry that a newer one supersedes
is marked (`superseded_by` in `project.entries()`) and left out of the
results, and its files are kept.

## 7. Look at the results

```python
project.status(["xtriage", "cablam", "clashscore"])
```

```text
┌────────────┬──────┬───────┬──────────┬────────────────┬───────┐
│ step       ┆ done ┆ error ┆ no_input ┆ not_applicable ┆ to_do │
╞════════════╪══════╪═══════╪══════════╪════════════════╪═══════╡
│ xtriage    ┆ 4    ┆ 0     ┆ 0        ┆ 3              ┆ 0     │
│ cablam     ┆ 7    ┆ 0     ┆ 0        ┆ 0              ┆ 0     │
│ clashscore ┆ 3    ┆ 4     ┆ 0        ┆ 0              ┆ 0     │
└────────────┴──────┴───────┴──────────┴────────────────┴───────┘
```

xtriage is not applicable to the three cryo-EM entries. The clashscore
errors come from cctbx: the inhibitor bound in 9z46 to 9z48 has no
restraints, so no hydrogens can be added to it. A failed step is not run
again automatically. Once you have fixed the cause, run
`project.update(steps=[...], search=False, download=False, retry_failed=True)`
with the same steps. The error message is in the database (see below) and in
the entry's `validation/validation_summary.json`.

The numbers, one row per entry:

```python
project.metrics(["deposited.resolution", "xtriage.d_min", "cablam.outliers_percent", "clashscore.clashscore"])
```

```text
┌──────┬──────────────────────┬───────────────┬─────────────────────────┬───────────────────────┐
│ id   ┆ deposited.resolution ┆ xtriage.d_min ┆ cablam.outliers_percent ┆ clashscore.clashscore │
╞══════╪══════════════════════╪═══════════════╪═════════════════════════╪═══════════════════════╡
│ 32qc ┆ 2.60                 ┆ null          ┆ 2.12                    ┆ null                  │
│ 9umy ┆ 2.21                 ┆ null          ┆ 3.42                    ┆ 2.58                  │
│ 9un0 ┆ 2.32                 ┆ null          ┆ 1.99                    ┆ 6.99                  │
│ 9z45 ┆ 2.49                 ┆ 2.49          ┆ 2.87                    ┆ 3.11                  │
│ 9z46 ┆ 2.50                 ┆ 2.50          ┆ 2.87                    ┆ null                  │
│ 9z47 ┆ 2.20                 ┆ 2.20          ┆ 2.35                    ┆ null                  │
│ 9z48 ┆ 2.07                 ┆ 2.07          ┆ 3.13                    ┆ null                  │
└──────┴──────────────────────┴───────────────┴─────────────────────────┴───────────────────────┘
```

A metric is named `step.metric`, or just `metric` where only one step has it
(`clashscore` alone is ambiguous: MolProbity reports one too).
`project.metrics()` gives all of them. Each step's `metrics` says what the
numbers are and which direction is better (see `src/tfvp/README.md`). The
resolution and R values as deposited are the metrics of the step
`deposited`.

Each entry folder has a `README.md` and a `validation/` folder with every
tool's output. Everything is also in the database, one table per kind of
record. `project.tables()` lists them, and `project.sql` reads them as a
polars DataFrame:

```python
project.tables()                          # ['meta', 'query', 'coverage', 'entry', 'entity', ...]
project.sql("SELECT * FROM validation")   # each step's outcome per entry, with the full result as JSON
```

Each attribute is a column: entry-level ones of the `entry` table (which
also has each entry's title), entity-level ones such as `protein` and
`gene` of the `entity` table. To combine tables, write a join:

```python
project.sql("""
    SELECT e.id, e.title, m.value AS clashscore
    FROM entry e JOIN metric m ON m.entry_id = e.id
    WHERE m.step = 'clashscore' AND m.name = 'clashscore'
""")
```

If you prefer pandas, read the database with pandas directly:

```python
import sqlite3
import pandas as pd

with sqlite3.connect(project.database) as db:
    clashscores = pd.read_sql_query("SELECT entry_id, value AS clashscore FROM metric "
                                    "WHERE step = 'clashscore' AND name = 'clashscore'", db)
```

(`.to_pandas()` on any polars DataFrame works too, with `pyarrow`
installed.) `project.config()` shows the project's definition: database,
data root, queries, attributes and layout.

## 8. Run it again

In a new session, for example once a week, open the project from its
database and run again:

```python
project = tfvp.Project.open("influenza.sqlite")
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
UserWarning: Query 'H1N1' has never been searched for 2026-11-13 to 2026-11-19; entries
released or revised then are missing. Run with start/end set to fill the gap.
```

To fill everything before your first range, run once with
`project.update(start="beginning", end="2026-11-10")`.

## 9. Keep only the numbers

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

## 10. Organise by RCSB attributes

To sort the entries by journal and then by protein, add the journal (see
section 5) and a layout that uses it when opening the project; what you
pass is added to the stored definition:

```python
from tfvp.attributes import RcsbAttribute

project = tfvp.Project.open(
    "influenza.sqlite",
    attributes={"journal": RcsbAttribute("rcsb_primary_citation.journal_abbrev")},
    layout="{journal}/{protein}/{entry}",
    accept_changes=True,                    # the layout changes, see below
)
project.update(validate=False)              # fetches the journal for existing entries and moves the folders
project.entries().select("id", "journal", "protein", "path")
```

An entry's value in the layout is its entry-level value, or the values of
its entities, sorted and joined with `-`. Fields can also share one folder
name: `layout="{journal}_{protein}/{entry}"`.

## 11. Change the definition

`tfvp.Project.open(database, ...)` adds what you pass to the stored
definition; `tfvp.Project(database, ...)` replaces it with the full
definition you give (the way to remove something).

- **Additions just work:** a new query or a new attribute. A new query
  must be searched from the beginning once:

  ```python
  project = tfvp.Project.open("influenza.sqlite", queries=presets.queries("H5N1"))
  project.update(start="beginning", queries=["H5N1"])
  ```

- **Changes to what is stored need confirmation:** changing or removing a
  query or an attribute, or changing the layout, data root or database.
  Defining the project then fails and says what would change:

  ```text
  tfvp.project.SettingsChanged: The definition changes what this project was built with:
    - the layout changed from 'pdb/{protein}/{query}/{entry}' to '{journal}/{protein}/{entry}' (folders will move)
  Undo the changes, or pass accept_changes=True to apply them.
  ```

  With `accept_changes=True` the changes apply. `project.layout()` moves the
  entry folders; the next `update()` also does it.

## 12. Compute your own attributes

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
from tfvp.attributes import RcsbAttribute
from my_attributes import Antibody

project = tfvp.Project.open("influenza.sqlite", attributes={
    "description": RcsbAttribute("rcsb_polymer_entity.pdbx_description"),
    "kind": Antibody(),
}, layout="{query}/{kind}/{protein}/{entry}", accept_changes=True)
```

`compute` gets one dict per entity, `{"id", "entry_id"}` plus the value of
each attribute defined before it (for an entry-level attribute, one per
entry: `{"id"}` plus the list of its entities' values). It is called
only for those with no value yet: new ones, those of revised entries, and
all of them when the attribute, or one before it, is added or changed. A
query only stores the entities it matches. The taxonomy queries, for
example, store no antibodies at all, so a category like this matters
for queries that match whole complexes.

The database records the attribute as `my_attributes:Antibody`, and
`Project.open` recreates it, as long as `my_attributes` can be imported. If
your class takes arguments, give it a `settings()` method that returns them
as a dict. A class defined in a notebook cell cannot be recreated; pass it
when opening, `tfvp.Project.open("influenza.sqlite", attributes={"kind": Antibody()})`.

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
- **`FastaMatch(paths)`** names each entity after the reference sequence
  it matches in FASTA files (section 4). Its options are `evalue` (the
  sequence search's cutoff, default 1) and `workers` (concurrent searches).

## 13. Your own validation steps

A step is a subclass of `ValidationStep` with a `name`, an `execute` method
that does the work, and a `summarize` method that returns what to keep.
`metrics` names the numbers worth comparing across entries:

```python
import tfvp
from tfvp.validate.base import Metric, ValidationStep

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

## 14. The website table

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

## 15. Coming from the update pipeline

| `update` pipeline | `tfvp` |
|---|---|
| `config.Presets().queries("H1N1", "H3N2")` | `presets.queries("H1N1", "H3N2")` |
| `config.Presets().attributes(...)` | `presets.attributes(...)`; title, version, method and resolution are always stored |
| `config.Presets().functions(...)` | Not needed: the version is combined, `layout=presets.LAYOUT` replaces `path_in_repo` |
| `utils.get_time()` for `start` and `end` | `update()` continues from the last search (`start="last_update"`) |
| `query.get_ids(start, end, queries)` | `project.update(start, end, download=False, validate=False)` |
| `query.get_proteins(ids, fasta_paths)` | `attributes={"protein": FastaMatch(fasta_paths)}` |
| `query.get_df(ids, attributes, functions)` | `project.entries()`, updated in place by every `update()` |
| `io.download_files(df, start, end, repo_path, extensions)` | `project.update(file_types=[...])` |
| `io.delete_superseded(...)` | Automatic: superseded entries are marked, not deleted |
| `report.write_reports`, `align.sequence_alignment`, `RMSD.calculate_rmsd` | Not in `tfvp` yet |
