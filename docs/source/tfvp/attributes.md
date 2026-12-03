# `tfvp.attributes`

Attributes are what the database stores about its entries, one column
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

tfvp.Database(..., attributes={
    "protein": UniProtMatch(),
    "organism": RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name"),
    "journal": RcsbAttribute("rcsb_primary_citation.journal_abbrev"),   # an entry field: stored per entry
}, layout="{organism}/{journal}/{protein}/{entry}")
```

- **`UniProtMatch()`** (the default `protein`) names each entity after the
  UniProt protein it comes from. It needs no setup:
  - RCSB records which UniProt entry each entity comes from and which of
    its residues it covers.
  - Only the UniProt entries the database's entities point to are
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
    the database already knows.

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
  attribute, without a request, so a mistake shows before any database sees
  it; a path that is too short gets the full ones suggested. To look paths
  up first:

  ```python
  from tfvp.rcsb import find_paths
  find_paths("ncbi_scientific_name")   # ['rcsb_entity_host_organism.ncbi_scientific_name', 'rcsb_entity_source_organism.ncbi_scientific_name']
  find_paths("journal_abbrev")         # [..., 'entry.citation.journal_abbrev', 'entry.rcsb_primary_citation.journal_abbrev', ...]
  RcsbAttribute("struct.title").level  # 'entry'
  ```

- **`FastaMatch(paths)`** uses RCSB's sequence search against your own FASTA
  files, as the original task force pipeline did. The task force's FASTA
  files ship with `tfvp` (`tfvp.presets.FASTA_DIR`), and its definitions
  are the presets `tfvp.presets.covid()` and `influenza()` (see [](presets.md)).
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
    is the database's RCSB client (for example
    `context.rcsb.attributes("entity", ids, {"name": path})` or
    `context.rcsb.polymers(ids)` for polymer types and sequences).
  - **Checking.** An optional `check(context)` method runs when the
    attribute is added and raises `ValueError` if it cannot work.
  - **Reopening.** The database records the class's import path, its level
    and the arguments from its `settings()` method, and `Database.open`
    recreates it. If that fails (for example a class defined in a notebook
    cell), pass it when opening:
    `Database.open(database_path, attributes={"kind": Antibody()})`. See
    `attributes.py`.

How attributes behave:

- **When they are computed.** Values are computed once per entity or
  entry: for new ones, for those of revised entries, and for all of them
  when an attribute is added or changed (or one before it changed).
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

## API

```{eval-rst}
.. automodule:: tfvp.attributes
   :members:
```
