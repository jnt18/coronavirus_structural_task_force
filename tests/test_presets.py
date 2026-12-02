"""The task force presets: queries, attributes and the FASTA files shipped with the package."""

import pytest

from tfvp import presets
from tfvp.attributes import read_fasta
from tfvp.layout import check_template
from tfvp.rcsb import load_query


def test_queries_are_rcsb_search_nodes():
    queries = presets.queries()
    assert list(queries) == ["SARS-CoV", "SARS-CoV-2", "H1N1", "H3N2", "H5N1", "H5N8"]
    sars = load_query(queries["SARS-CoV"])
    assert [node["parameters"]["negation"] for node in sars["nodes"]] == [False, True]
    assert list(presets.queries("H1N1", "H3N2")) == ["H1N1", "H3N2"]
    with pytest.raises(KeyError, match="H7N9"):
        presets.queries("H7N9")


def test_attributes_are_entity_lists():
    chosen = presets.attributes("gene", "scientific_name")
    assert list(chosen) == ["gene", "scientific_name"]
    assert all(value.level == "entity" and value.many for value in chosen.values())


def test_fasta_files_ship_with_the_package():
    paths = presets.fasta()
    assert [path.stem for path in paths] == ["H3N2", "SARS-CoV-2", "SARS-CoV"]
    assert all(read_fasta([path]) for path in paths)
    check_template(presets.LAYOUT, {"protein": None})
