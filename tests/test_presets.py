"""The presets: Database arguments with queries, FASTA-based protein names and the task force layout."""

from tfvp import Database, presets
from tfvp.attributes import FastaMatch
from tfvp.rcsb import load_query


def test_presets_are_database_arguments():
    covid, influenza = presets.covid(), presets.influenza()
    assert list(covid["queries"]) == ["SARS-CoV", "SARS-CoV-2"]
    assert list(influenza["queries"]) == ["H1N1", "H3N2", "H5N1", "H5N8"]
    sars = load_query(covid["queries"]["SARS-CoV"])
    assert [node["parameters"]["negation"] for node in sars["nodes"]] == [False, True]
    for preset in (covid, influenza):
        assert set(preset) == {"queries", "attributes", "layout"} and preset["layout"] == presets.LAYOUT
        protein = preset["attributes"]["protein"]
        assert isinstance(protein, FastaMatch) and protein.proteins  # the FASTA files ship with tfvp


def test_a_database_takes_a_preset():
    db = Database(**presets.influenza(), rcsb=lambda: None)  # in memory, no data root
    assert db.config()["database_path"] is None and db.config()["data_root"] is None
    assert list(db.queries) == ["H1N1", "H3N2", "H5N1", "H5N8"] and db.layout_template == presets.LAYOUT
    db.close()
