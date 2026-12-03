# Quickstart

This quickstart follows the latest structures of two subtypes of influenza A,
H1N1 and H3N2, the way the Coronavirus Structural Task Force followed
SARS-CoV-2: it searches them, names their proteins, downloads and validates
them, and then changes what is stored. The same steps work for any organism
or any other RCSB search, in a script or in a Jupyter notebook. The last
section shows the task force's ready-made definitions (presets). The
[user guide](database/index.md) explains each step in more detail.

## 1. Install

```bash
pip install "tfvp[validate] @ git+https://github.com/jnt18/task-force-validation-pipeliner"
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

## 2. Write the queries

A query says which polymer entities belong in the database. These match the
entities whose source organism's taxonomy lineage includes the subtype:

```python
from rcsbapi.search import search_attributes as attrs

queries = {
    "H1N1": attrs.rcsb_entity_source_organism.taxonomy_lineage.name == "H1N1",
    "H3N2": attrs.rcsb_entity_source_organism.taxonomy_lineage.name == "H3N2",
}
```

The names (`H1N1`, `H3N2`) are yours; they appear in the folders and in the
results. `search_attributes` has every field of RCSB's search, compared
with `==`, `<`, `<=`, `>`, `>=` or methods such as `.contains_phrase(...)`,
and queries combine with `&`, `|` and `~`, for example
`(attrs.rcsb_entity_source_organism.taxonomy_lineage.name == "H3N2") & (attrs.rcsb_entry_info.resolution_combined <= 3.0)`;
see <https://rcsbapi.readthedocs.io/en/latest/search_api/query_construction.html>.
You can also build the search on <https://www.rcsb.org> (**Advanced
Search**), click **Search API** above the results and save the JSON. That
file works as a query too, unchanged. `tfvp` uses its `query` part and
ignores paging and sorting.

## 3. Search, in memory

A `Database` without a file keeps everything in memory, which is a good way
to see what a search finds:

```python
import tfvp

db = tfvp.Database(queries=queries)
db.update(start="2026-10-28", end="2026-11-25")
db.entries()
```

`update` searches for the entities released or revised between `start` and
`end` (dates as `"YYYY-MM-DD"`; `start="beginning"` searches everything),
fetches their metadata and attributes and gives each entry a folder name.
That is all it does by default: it downloads and validates only when asked
to (section 6). `db.entries()` is a polars DataFrame with one row per entry:
its title, method, release and revision dates, version (major and minor
revision, e.g. `3.4`), the queries it matched, its attributes and its folder.

To keep what you found, save it to a file, which `tfvp.Database.open` opens
again:

```python
db.save("influenza.sqlite")
```

## 4. Name the proteins

If you have FASTA files of a reference proteome, each entity can be named
after the protein it is most similar to. `FastaMatch` searches each
reference sequence with RCSB's sequence search. `tfvp` ships the task
force's FASTA files (SARS-CoV, SARS-CoV-2 and H3N2) in `tfvp.presets.FASTA_DIR`;
H3N2's proteins also name most H1N1 entities:

```python
from tfvp.attributes import FastaMatch
from tfvp.presets import FASTA_DIR

protein = FastaMatch([FASTA_DIR / "H3N2.fasta"])   # or FastaMatch(["my_proteome.fasta"])
```

A FASTA file has one record per protein. Without FASTA files, leave the
`protein` attribute out: by default it is the UniProt protein each entity
comes from (`tfvp.attributes.UniProtMatch()`), with polyproteins split.

## 5. Add attributes

Attributes are values stored for every polymer entity (or entry), from
RCSB's data API or computed (like `protein`). These are the fields the
task force recorded for each entity: the gene names (UniProt's and the
depositors'), the entity's names, the source organism and the entity's
chains:

```python
from tfvp.attributes import RcsbAttribute

attributes = {
    "protein": protein,
    "gene": RcsbAttribute("uniprots.rcsb_uniprot_protein.gene.name.value"),
    "source_gene": RcsbAttribute("rcsb_entity_source_organism.rcsb_gene_name.value"),
    "common_names": RcsbAttribute("rcsb_polymer_entity.rcsb_macromolecular_names_combined.name"),
    "scientific_name": RcsbAttribute("rcsb_entity_source_organism.scientific_name"),
    "chains": RcsbAttribute("rcsb_polymer_entity_container_identifiers.auth_asym_ids"),
}
```

The task force also recorded each entry's title, method, version (major
and minor revision) and resolution. `tfvp` always stores these, so they
need no attribute: `title`, `method` and `version` are columns of
`db.entries()`, and the deposited resolution (and R-work, R-free) are the
metrics `deposited.resolution`, `deposited.r_work` and `deposited.r_free`.

To find a field, search RCSB's schema for its name and pick one of the full
paths:

```python
from tfvp.rcsb import find_paths

find_paths("scientific_name")
# ['rcsb_entity_host_organism.scientific_name', 'rcsb_entity_source_organism.scientific_name', ...]
```

The fields are listed at <https://data.rcsb.org/data-attributes.html>.
rcsb-api checks the path when you create the `RcsbAttribute`, without a
request, so a mistake shows before the database sees it:
`RcsbAttribute("ncbi_scientific_name")` fails and lists the two full paths
that end in that name. The path also says where the value belongs: a field
of the entry, such as `rcsb_entry_info.resolution_combined`, is stored once
per entry; the fields above belong to each entity. Attributes are computed
in the order given, and each sees the values of those before it.

## 6. Choose the folders, then download and validate

`layout` is a template for each entry's folder, over the attributes and
`entry`, `query`, `method` and `year`. The task force's folders were
`pdb/<protein>/<taxonomy>/<entry>`. Define the database with a file and
search:

```python
db = tfvp.Database("influenza.sqlite", queries=queries, attributes=attributes,
                   layout="pdb/{protein}/{query}/{entry}")
db.update(start="2026-10-28", end="2026-11-25")
```

```text
Creating new database at /…/influenza.sqlite
```

```python
db.entries().select("id", "title", "method", "version", "gene", "chains", "path")
db.metrics(["deposited.resolution"])
```

```text
┌──────┬─────────────────────────────────┬─────────────────────┬─────────┬────────┬─────────────────┬──────────────────────────────────────┐
│ id   ┆ title                           ┆ method              ┆ version ┆ gene   ┆ chains          ┆ path                                 │
╞══════╪═════════════════════════════════╪═════════════════════╪═════════╪════════╪═════════════════╪══════════════════════════════════════╡
│ 32qc ┆ Structure of 3' cRNA bound avi… ┆ ELECTRON MICROSCOPY ┆ 1.0     ┆ ["NS"] ┆ ["D"]           ┆ pdb/Nuclear_export_protein/H1N1/32qc │
│ 9umy ┆ Cryo-EM structure of hemagglut… ┆ ELECTRON MICROSCOPY ┆ 1.0     ┆ ["HA"] ┆ ["A", "B", "C"] ┆ pdb/Hemagglutinin/H1N1/9umy          │
│ 9un0 ┆ Cryo-EM structure of hemagglut… ┆ ELECTRON MICROSCOPY ┆ 1.0     ┆ ["HA"] ┆ ["A", "B", "C"] ┆ pdb/Hemagglutinin/H1N1/9un0          │
│ 9z45 ┆ Crystal structure of H3N2 in c… ┆ X-RAY DIFFRACTION   ┆ 1.0     ┆ ["NA"] ┆ ["A"]           ┆ pdb/Neuraminidase/H3N2/9z45          │
│ …    ┆ …                               ┆ …                   ┆ …       ┆ …      ┆ …               ┆ …                                    │
└──────┴─────────────────────────────────┴─────────────────────┴─────────┴────────┴─────────────────┴──────────────────────────────────────┘
```

Downloads need a folder to go to, the data root. Give it when opening the
database to download for the first time; it is stored (relative to the
database file), so later sessions need not repeat it:

```python
db = tfvp.Database.open("influenza.sqlite", data_root="data")
db.update(search=False, download=True, validate=True, file_types=["cif", "pdb", "mtz"],
          steps=["xtriage", "cablam", "clashscore"])
```

Without a data root, `download=True` or `validate=True` stops before doing
anything and says how to set it:

```text
tfvp.database.definition.MissingDataRoot: This database has no data_root, the folder for downloads and
validation results; give it one with tfvp.Database.open('/…/influenza.sqlite', data_root=...)
```

`search=False` works on the entries already found. `update` then works
through them one by one: it downloads the chosen file types (no EM maps
here; `file_types=["pdb"]` gets only models) into folders such as
`data/pdb/Neuraminidase/H3N2/9z45/`, and runs the three validation steps.
Downloads run a couple of entries ahead of validation, and a progress bar
shows each stage. An entry whose entities have several proteins goes in one
folder, such as `Hemagglutinin-Neuraminidase`.

The database file and the data root can be anywhere and have any name.
Paths are relative to the current working directory. Superseded entries
need no extra step: an entry that a newer one supersedes is marked
(`superseded_by` in `db.entries()`) and left out of the results, and its
files are kept.

## 7. Look at the results

```python
db.status(["xtriage", "cablam", "clashscore"])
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
`db.update(search=False, validate=True, retry_failed=True, steps=[...])`
with the same steps. The error message is in the database (see below) and
in the entry's `validation/validation_summary.json`.

The numbers, one row per entry:

```python
db.metrics(["deposited.resolution", "xtriage.d_min", "cablam.outliers_percent", "clashscore.clashscore"])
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
`db.metrics()` gives all of them. Each step's `metrics` says what the
numbers are and which direction is better (see [](validation/index.md)). The
resolution and R values as deposited are the metrics of the step
`deposited`.

Each entry folder has a `README.md` and a `validation/` folder with every
tool's output. Everything is also in the database, one table per kind of
record. `db.tables()` lists them, and `db.sql` reads them as a polars
DataFrame:

```python
db.tables()                          # ['meta', 'query', 'coverage', 'entry', 'entity', ...]
db.sql("SELECT * FROM validation")   # each step's outcome per entry, with the full result as JSON
```

Each attribute is a column: entry-level ones of the `entry` table (which
also has each entry's title), entity-level ones such as `protein` and
`gene` of the `entity` table. To combine tables, write a join:

```python
db.sql("""
    SELECT e.id, e.title, m.value AS clashscore
    FROM entry e JOIN metric m ON m.entry_id = e.id
    WHERE m.step = 'clashscore' AND m.name = 'clashscore'
""")
```

If you prefer pandas, read the SQLite file with pandas directly:

```python
import sqlite3
import pandas as pd

with sqlite3.connect(db.database_path) as connection:
    clashscores = pd.read_sql_query("SELECT entry_id, value AS clashscore FROM metric "
                                    "WHERE step = 'clashscore' AND name = 'clashscore'", connection)
```

(`.to_pandas()` on any polars DataFrame works too, with `pyarrow`
installed.) `db.config()` shows the definition: database path, data root,
queries, attributes and layout.

## 8. Run it again

In a new session, for example once a week, open the database and run
again:

```python
db = tfvp.Database.open("influenza.sqlite")
db.update(download=True, validate=True, file_types=["cif", "pdb", "mtz"],
          steps=["xtriage", "cablam", "clashscore"])
```

`start` defaults to `"last_update"`: each query continues from the last day it
was searched up to, today. Only new or revised entries are downloaded, and
only entries without an up-to-date result are validated. If a run is
interrupted, by a crash, Ctrl-C or a lost connection, run it again and it
continues where it stopped; files that finished downloading are kept.
`Database.open` fails if the file does not exist, so a mistyped path never
creates a new database.

To add a step or a file type, run again with it included. Only what is
missing is done. Without `search` and `download`, `update` validates the
files you have, so this runs just MolProbity:

```python
db.update(search=False, validate=True, steps=["xtriage", "cablam", "clashscore", "molprobity"])
```

Steps that had no input, such as xtriage before the `mtz` file type was
downloaded, run again once the file is there.

If you give dates that leave a gap, you get a warning, for example:

```text
UserWarning: Query 'H1N1' has never been searched for 2026-11-26 to 2026-12-02; entries
released or revised then are missing. Run with start/end set to fill the gap.
```

To fill everything before your first range, run once with
`db.update(start="beginning", end="2026-10-27")`.

## 9. Keep only the numbers

The validation outputs in each entry's `validation/` folder and the
database are the results; the downloaded files are only inputs. With
`keep_files=False`, `update()` deletes each entry's input files once it is
validated, so only a few entries' files are on disk at a time:

```python
db.update(download=True, validate=True, keep_files=False, file_types=["cif", "pdb", "mtz"],
          steps=["xtriage", "cablam", "clashscore"])
```

It deletes only files it downloaded itself, so files from earlier runs are
kept. If you later add a step that needs the deleted files, `update()`
downloads them again.

## 10. Change the definition

`tfvp.Database.open(database_path, ...)` adds what you pass to the stored
definition; `tfvp.Database(database_path, ...)` replaces it with the full
definition you give (the way to remove something).

- **Additions just work:** a new query or a new attribute. A new query
  must be searched from the beginning once:

  ```python
  h5n1 = attrs.rcsb_entity_source_organism.taxonomy_lineage.name == "H5N1"
  db = tfvp.Database.open("influenza.sqlite", queries={"H5N1": h5n1})
  db.update(start="beginning", queries=["H5N1"])
  ```

- **Changes to what is stored need confirmation:** changing or removing a
  query or an attribute, or changing the layout or the data root.
  Defining the database then fails and says what would change:

  ```text
  tfvp.database.SettingsChanged: The definition changes what this database was built with:
    - the layout changed from 'pdb/{protein}/{query}/{entry}' to 'pdb/{protein}/{query}/{year}/{entry}' (folders will move)
  Undo the changes, or pass accept_changes=True to apply them.
  ```

  With `accept_changes=True` the changes apply. `db.layout()` moves the
  entry folders; the next `update()` also does it. Giving a data root to a
  database that has none is not a change.

## 11. Compute your own attributes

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
from my_attributes import Antibody

db = tfvp.Database.open("influenza.sqlite", attributes={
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
`Database.open` recreates it, as long as `my_attributes` can be imported. If
your class takes arguments, give it a `settings()` method that returns them
as a dict. A class defined in a notebook cell cannot be recreated; pass it
when opening, `tfvp.Database.open("influenza.sqlite", attributes={"kind": Antibody()})`.

An attribute that fetches data from elsewhere can take a second argument,
`compute(records, context)`. `context.cache` keeps the data in the
database, so it is fetched only once, and `context.rcsb` is the database's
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

## 12. Your own validation steps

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

db.update(search=False, validate=True, steps=["xtriage", "cablam", "clashscore", ResolutionCheck])
db.metrics(["resolution_check.resolution", "xtriage.d_min"])
```

The step runs only on entries that have no result from it yet. Its result
goes to each entry's `validation/validation_summary.json` and to the
database, like the built-in steps' results. Steps are run options, not part
of the definition, so a step class does not need to be importable later.

## 13. The website table

```python
db.website("stats.db", github="https://github.com/me/my-structures/tree/main/{path}")
```

`website()` returns the table of insidecorona.net/our-database as a polars
DataFrame, with the columns of the original website table, and with a path
also writes it, as a SQLite file with a `stats` table or as `.json`. Its
R values are the deposited ones, as on the site; `rfree="molprobity.r_free"`
takes MolProbity's recalculated values instead. Any metric, attribute or
entry field works as a source.

For anything else, the DataFrames write themselves: for example
`db.entries().join(db.metrics(), on="id").write_parquet("results.parquet")`
(lists become text with `.with_columns(pl.col(pl.List(pl.String)).list.join("; "))`
before `write_csv`).

`update()` writes each entry's `README.md` as it validates it.
`db.update(search=False, readme="all")`
rewrites all of them, for example after adding an attribute: the Overview
lists the entry's attributes and queries.

## 14. Presets

The task force's definitions are ready-made: `tfvp.presets.covid()` (the
queries SARS-CoV and SARS-CoV-2, proteins named after their FASTA files) and
`tfvp.presets.influenza()` (H1N1, H3N2, H5N1 and H5N8, proteins named after
the H3N2 file). Each returns the `queries`, `attributes` and `layout` of
sections 2 to 6, as arguments of `Database`:

```python
from tfvp import presets

db = tfvp.Database("covid.sqlite", **presets.covid())
db.update(start="beginning")
```

Like any definition, a preset can be added to, for example
`tfvp.Database("covid.sqlite", **presets.covid(), data_root="data")`, or
changed by editing the dict before passing it.
