"""Queries, attributes, reference sequences and the folder layout used by the Coronavirus Structural Task Force.

Example::

    import tfvp
    from tfvp import presets
    from tfvp.attributes import FastaMatch

    project = tfvp.Project(
        "influenza.sqlite", data_root="data",
        queries=presets.queries("H1N1", "H3N2"),
        attributes={"protein": FastaMatch(presets.fasta("H3N2")), **presets.attributes("gene")},
        layout=presets.LAYOUT,
    )

Each function returns everything when called without names.
"""

from __future__ import annotations

from pathlib import Path

FASTA_DIR = Path(__file__).parent / "fasta"
# The task force's folders: pdb/<protein>/<taxonomy>/<entry>.
LAYOUT = "pdb/{protein}/{query}/{entry}"

_ORGANISM = "rcsb_entity_source_organism.taxonomy_lineage.name"
_QUERIES = {
    # (name, organism to match, organism to exclude)
    "SARS-CoV": ("Severe acute respiratory syndrome-related coronavirus",
                 "Severe acute respiratory syndrome coronavirus 2"),
    "SARS-CoV-2": ("Severe acute respiratory syndrome coronavirus 2", "Octopus"),
    "H1N1": ("H1N1", None),
    "H3N2": ("H3N2", None),
    "H5N1": ("H5N1", None),
    "H5N8": ("H5N8", None),
}
_ATTRIBUTES = {
    "gene": "uniprots.rcsb_uniprot_protein.gene.name.value",
    "source_gene": "rcsb_entity_source_organism.rcsb_gene_name.value",
    "common_names": "rcsb_polymer_entity.rcsb_macromolecular_names_combined.name",
    "scientific_name": "rcsb_entity_source_organism.scientific_name",
}


def _pick(available: dict, names: tuple[str, ...], kind: str) -> list[str]:
    unknown = [name for name in names if name not in available]
    if unknown:
        raise KeyError(f"No preset {kind} {', '.join(map(repr, unknown))}; choose from {', '.join(available)}")
    return list(names or available)


def queries(*names: str) -> dict:
    """RCSB queries for the organisms the task force followed.

    Each matches the polymer entities whose source organism's taxonomy
    lineage has the name; SARS-CoV excludes SARS-CoV-2.

    Args:
        *names: Any of ``SARS-CoV``, ``SARS-CoV-2``, ``H1N1``, ``H3N2``,
            ``H5N1`` and ``H5N8``; none for all.

    Returns:
        ``{name: rcsbapi.search.AttributeQuery}``, ready for ``Project(queries=...)``.
    """
    from rcsbapi.search import AttributeQuery

    chosen = {}
    for name in _pick(_QUERIES, names, "query"):
        organism, excluded = _QUERIES[name]
        query = AttributeQuery(_ORGANISM, "exact_match", organism)
        if excluded:
            query = query & ~AttributeQuery(_ORGANISM, "exact_match", excluded)
        chosen[name] = query
    return chosen


def attributes(*names: str) -> dict:
    """RCSB fields the task force recorded for each polymer entity.

    Title, revision, method, dates and the deposited resolution are always
    stored, so they are not among these.

    Args:
        *names: Any of ``gene`` (UniProt gene names), ``source_gene`` (the
            depositors' gene names), ``common_names`` (the entity's names)
            and ``scientific_name`` (of the source organism); none for all.

    Returns:
        ``{name: tfvp.attributes.RcsbAttribute}``, ready for ``Project(attributes=...)``.
    """
    from tfvp.attributes import RcsbAttribute

    return {name: RcsbAttribute(_ATTRIBUTES[name]) for name in _pick(_ATTRIBUTES, names, "attribute")}


def fasta(*names: str) -> list[Path]:
    """Reference sequences, one FASTA record per protein, for ``FastaMatch``.

    Args:
        *names: Any of ``SARS-CoV``, ``SARS-CoV-2`` and ``H3N2``; none for all.

    Returns:
        The FASTA files' paths.
    """
    available = {path.stem: path for path in sorted(FASTA_DIR.glob("*.fasta"))}
    return [available[name] for name in _pick(available, names, "FASTA file")]
