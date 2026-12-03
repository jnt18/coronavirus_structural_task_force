"""Database runs with a fake RCSB and a fake downloader (no network)."""

import json
import shutil
import warnings

import pytest

from tfvp import Database, MissingDataRoot, SettingsChanged
from tfvp.fetch import NotAvailable
from tfvp.attributes import RcsbAttribute
from tfvp.rcsb import leaf_values, load_query
from tfvp.store import gaps, merge_ranges
from tfvp.validate import steps as built_in
from tfvp.validate.base import Metric, ValidationStep

QUERY = {"type": "terminal", "service": "text",
         "parameters": {"attribute": "rcsb_entity_source_organism.taxonomy_lineage.id",
                        "operator": "exact_match", "value": "2697049"}}
ATTRIBUTE_PATHS = {"rcsb_entity_source_organism.ncbi_scientific_name": "organism",
                   "entry.rcsb_primary_citation.journal_abbrev": "journal",
                   "rcsb_primary_citation.journal_abbrev": "journal",
                   "rcsb_polymer_entity.pdbx_description": "protein",
                   "struct.title": "title"}
PLAIN = dict(attributes={}, layout="{query}/{entry}")
FILES = ["cif", "pdb"]
VALIDATE = dict(steps=["fake"], readme=False)


class FakeRcsb:
    def __init__(self):
        self.entry_data, self.entity_data, self.replacements, self.searches = {}, {}, {}, []
        self.alignments, self.values, self.requests = {}, {}, []

    def add(self, entry_id, release, revision=None, version="1.0", method="X-RAY DIFFRACTION", description=None):
        self.entry_data[entry_id] = dict(id=entry_id, title="t", method=method, resolution=2.0,
                                         release_date=release, revision_date=revision or release, version=version,
                                         emdb_ids=[], has_experimental_data=1)
        self.entity_data[f"{entry_id}_1"] = dict(polymer_type="Protein", sequence="AAA")
        if description:
            self.values[("rcsb_polymer_entity.pdbx_description", f"{entry_id}_1")] = [description]

    def search(self, node, start, end):
        self.searches.append((start, end))

        def inside(day):
            return (start is None or day >= start) and day <= end

        return [k for k in self.entity_data
                if inside(self.entry_data[k.rsplit("_", 1)[0]]["release_date"])
                or inside(self.entry_data[k.rsplit("_", 1)[0]]["revision_date"])]

    def entries(self, ids):
        rows = []
        for i in ids:
            row = dict(self.entry_data[i])
            row["deposited"] = {name: row.pop(name, None) for name in ("resolution", "r_work", "r_free")}
            rows.append(row)
        return rows, {o: n for o, n in self.replacements.items() if n in ids}

    def polymers(self, ids):
        return {i: dict(self.entity_data[i]) for i in ids if i in self.entity_data}

    def attributes(self, level, ids, paths):
        self.requests.append((level, sorted(ids)))
        return {i: {name: self.values.get((path, i), [f"{ATTRIBUTE_PATHS[path]} of {i[:4]}"])
                    for name, path in paths.items()} for i in ids}

    def uniprot_alignments(self, ids):
        return {i: self.alignments[i] for i in ids if i in self.alignments}


class FakeDownloader:
    def __init__(self):
        self.calls, self.missing, self.fail = [], set(), set()

    async def __aenter__(self):
        return self

    async def __aexit__(self, *exc):
        return None

    async def get(self, url, dest, gunzip):
        self.calls.append(url)
        name = url.rsplit("/", 1)[-1].removesuffix(".gz")
        if name in self.missing:
            raise NotAvailable(url)
        if name in self.fail:
            raise RuntimeError("connection reset")
        dest.write_text(url)
        return len(url)


class FakeStep(ValidationStep):
    name = "fake"
    version = 1
    metrics = {"value": Metric("A number", better="higher"), "half": Metric("Half", extract=lambda r: r["value"] / 2)}
    calls: list = []

    def execute(self, entry):
        type(self).calls.append(entry.pdb_id)
        return {}

    def summarize(self, entry, result):
        return {"value": 42}


class NeedsPdbStep(FakeStep):
    """Like the X-ray steps: needs a file type that may not have been downloaded."""

    name = "needs_pdb"
    metrics = {}
    calls: list = []

    def check_input(self, entry):
        return None if entry.files.get("pdb") else "no_input: no .pdb file"


class Shout:
    """A computed attribute defined at module level, so it can be rebuilt."""

    calls = 0

    def __init__(self, suffix=""):
        self.suffix = suffix

    def settings(self):
        return {"suffix": self.suffix}

    def compute(self, records):
        Shout.calls += 1
        text = {r["id"]: r["description"] for r in records}
        return {key: (" ".join(v) if isinstance(v, list) else v or "").upper() + self.suffix for key, v in text.items()}


DESCRIPTION = {"description": RcsbAttribute("rcsb_polymer_entity.pdbx_description")}


@pytest.fixture
def setup(tmp_path, monkeypatch):
    """Returns (make, rcsb, downloader, root); make(**definition) defines the database with data in root."""
    monkeypatch.setitem(built_in.STEPS, "fake", FakeStep)
    monkeypatch.setitem(built_in.STEPS, "needs_pdb", NeedsPdbStep)
    FakeStep.calls, NeedsPdbStep.calls = [], []
    FakeStep.version = 1
    rcsb, downloader = FakeRcsb(), FakeDownloader()
    root = tmp_path / "database"
    query_file = tmp_path / "q.json"
    query_file.write_text(json.dumps({"query": QUERY}))

    def make(database=root / "db.sqlite", **definition):
        defaults = dict(data_root=root, queries={"q": query_file}, **PLAIN)
        return Database(database, rcsb=lambda: rcsb, downloader=lambda connections: downloader,
                       **{**defaults, **definition})

    return make, rcsb, downloader, root


def reopen(root, rcsb):
    return Database.open(root / "db.sqlite", rcsb=lambda: rcsb)


def test_ranges_merge_and_report_gaps():
    assert merge_ranges([("2026-01-01", "2026-02-01"), ("2026-02-02", "2026-03-01")]) == [("2026-01-01", "2026-03-01")]
    assert merge_ranges([(None, "2026-01-05"), ("2026-01-03", "2026-02-01")]) == [(None, "2026-02-01")]
    assert gaps([("2026-01-01", "2026-02-01"), ("2026-03-01", "2026-04-01")]) == [("2026-02-02", "2026-02-28")]


def test_load_query_accepts_copied_search_api_json():
    copied = {"query": QUERY, "return_type": "entry",
              "request_options": {"paginate": {"start": 0, "rows": 25}, "results_content_type": ["experimental"]}}
    node = load_query(json.dumps(copied))
    assert node["parameters"] == QUERY["parameters"] and node["_content_type"] == ["experimental"]
    with pytest.raises(ValueError):
        load_query({"return_type": "entry"})


def test_load_query_accepts_rcsb_api_queries():
    from rcsbapi.search import TextQuery
    from rcsbapi.search import search_attributes as attrs

    query = (attrs.rcsb_entity_source_organism.taxonomy_lineage.id == "2697049") & TextQuery("protease")
    node = load_query(query)
    assert node["type"] == "group" and node == load_query(json.dumps(node))  # stored and read back alike


def test_values_at_attribute_paths():
    data = {"entry": {"exptl": [{"method": "X-RAY"}, {"method": "NEUTRON"}]}, "src": [{"n": 1}, {"n": None}]}
    assert leaf_values(data, "entry.exptl.method") == ["X-RAY", "NEUTRON"]
    assert leaf_values(data, "src.n") == [1] and leaf_values(data, "missing.x") == []  # numbers stay numbers


def test_new_database_says_what_it_creates_and_open_needs_an_existing_database(setup, capsys):
    make, rcsb, _, root = setup
    make().close()
    assert capsys.readouterr().out == f"Creating new database at {root / 'db.sqlite'}\n"
    make().close()
    assert capsys.readouterr().out == ""  # existing database: nothing new
    with pytest.raises(FileNotFoundError, match="create one with tfvp.Database"):
        Database.open(root / "projcet.sqlite")
    (root / "empty.sqlite").touch()
    with pytest.raises(ValueError, match="holds no definition"):
        Database.open(root / "empty.sqlite")


def test_definition_is_stored_in_the_database_and_survives_moving(setup, tmp_path):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    make(layout="{year}/{entry}", queries={"q": {"query": QUERY}}).update(
        "beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    db = reopen(root, rcsb)
    assert db.layout_template == "{year}/{entry}" and db.queries == {"q": QUERY}
    assert db.store.get_meta("definition")["data_root"] == "."
    assert db.entries()["path"].to_list() == ["2026/1abc"]
    db.close()

    moved = tmp_path / "elsewhere"
    shutil.copytree(root, moved)
    db = Database.open(moved / "db.sqlite", rcsb=lambda: rcsb)
    assert db.data_root == moved.resolve()
    assert db.coverage() == {"q": [(None, "2026-01-31")]}


def test_update_can_only_download_or_only_validate(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    counts = db.update("beginning", "2026-01-31", file_types=FILES, search=False, download=False, **VALIDATE, validate=True)
    assert counts == {"validated": 0, "errors": 0, "up_to_date": 0, "waiting_for_files": 0, "files_deleted": 0}
    assert rcsb.searches == []
    counts = db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert counts["files"] == {"ok": 2, "unavailable": 0, "error": 0} and FakeStep.calls == []
    downloader.calls.clear()
    assert db.update(file_types=FILES, search=False, download=False, **VALIDATE, validate=True)["validated"] == 1
    assert downloader.calls == [] and rcsb.searches == [(None, "2026-01-31")]  # no search either
    assert db.update(end="2026-01-31", file_types=FILES, **VALIDATE, download=True, validate=True)["up_to_date"] == 1
    with pytest.raises(ValueError, match="Nothing to do"):
        db.update(search=False, download=False, validate=False)
    with pytest.raises(ValueError, match="would delete"):
        db.update(validate=False, keep_files=False, download=True)


def test_update_can_search_first_and_download_later(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    counts = db.update("beginning", "2026-01-31", download=False, validate=False)
    assert counts["select"]["entries"] == 1 and set(counts) == {"select", "attributes", "moved"}
    assert db.entries()["path"].to_list() == ["q/1abc"] and downloader.calls == []
    assert not (root / "q/1abc").exists()
    counts = db.update(search=False, file_types=FILES, validate=False, download=True)
    assert counts["files"]["ok"] == 2 and rcsb.searches == [(None, "2026-01-31")]  # no second search


def test_start_must_be_explicit_for_a_query_never_searched(setup, tmp_path):
    make, rcsb, _, _ = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    with pytest.raises(ValueError, match="never been searched.*start='beginning'"):
        db.update(file_types=FILES, validate=False, download=True)
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    db.update(end="2026-02-28", file_types=FILES, validate=False, download=True)  # last_update
    assert rcsb.searches == [(None, "2026-01-31"), ("2026-01-31", "2026-02-28")]

    (tmp_path / "r.json").write_text(json.dumps(QUERY))
    db = make(queries={"q": tmp_path / "q.json", "r": tmp_path / "r.json"})  # adding a query is fine
    with pytest.raises(ValueError, match="'r' has never been searched"):
        db.update(end="2026-02-28", file_types=FILES, validate=False, download=True)
    db.update("beginning", "2026-02-28", queries=["r"], file_types=FILES, validate=False, download=True)
    assert db.coverage() == {"q": [(None, "2026-02-28")], "r": [(None, "2026-02-28")]}


def test_gap_between_requested_ranges_warns(setup):
    make, _, _, _ = setup
    db = make()
    db.update("2026-01-01", "2026-02-01", file_types=FILES, validate=False, download=True)
    with pytest.warns(UserWarning, match="2026-02-02 to 2026-02-28"):
        db.update("2026-03-01", "2026-04-01", file_types=FILES, validate=False, download=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        db.update("2026-02-02", "2026-02-28", file_types=FILES, validate=False, download=True)  # fills the gap
    assert db.coverage() == {"q": [("2026-01-01", "2026-04-01")]}


def test_interrupted_download_resumes_without_repeating(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    rcsb.add("2def", "2026-01-11")
    downloader.fail = {"2def.pdb"}
    downloader.missing = {"1abc.pdb"}  # e.g. too large for the PDB format
    db = make()
    assert db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)["files"] == \
        {"ok": 2, "unavailable": 1, "error": 1}
    downloader.calls.clear()
    downloader.fail = set()
    db.update(end="2026-01-31", file_types=FILES, validate=False, download=True)
    assert [c.rsplit("/", 1)[-1] for c in downloader.calls] == ["2def.pdb.gz"]
    assert (root / "q/2def/2def.pdb").is_file()


def test_validation_runs_once_and_again_after_revision_or_new_step_version(setup):
    make, rcsb, downloader, _ = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert db.update(search=False, download=False, **VALIDATE, validate=True)["validated"] == 1
    assert db.update(search=False, download=False, **VALIDATE, validate=True) == {"validated": 0, "errors": 0, "up_to_date": 1,
                                                          "waiting_for_files": 0, "files_deleted": 0}
    assert db.store.validations("1abc")["fake"]["result"] == {"value": 42}

    rcsb.add("1abc", "2026-01-10", revision="2026-02-05", version="1.1")
    downloader.calls.clear()
    db.update(file_types=FILES, validate=False, download=True)
    assert len(downloader.calls) == 2  # both files belong to the old revision
    db.update(search=False, download=False, **VALIDATE, validate=True)
    assert FakeStep.calls == ["1abc", "1abc"]

    FakeStep.version = 2
    db.update(search=False, download=False, **VALIDATE, validate=True)
    assert FakeStep.calls == ["1abc", "1abc", "1abc"]
    assert db.status(["fake"]).row(0, named=True)["done"] == 1


def test_steps_and_file_types_can_be_added_later(setup):
    make, rcsb, _, _ = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=["cif"], validate=False, download=True)
    db.update(search=False, download=False, steps=["fake"], readme=False, validate=True)
    db.update(search=False, download=False, steps=["fake", "needs_pdb"], readme=False, validate=True)  # only the new step runs
    assert FakeStep.calls == ["1abc"] and NeedsPdbStep.calls == []
    assert db.store.validations("1abc")["needs_pdb"]["status"].startswith("no_input")

    db.update(end="2026-01-31", file_types=["cif", "pdb"], validate=False, download=True)  # the missing file arrives
    db.update(search=False, download=False, steps=["fake", "needs_pdb"], readme=False, validate=True)
    assert FakeStep.calls == ["1abc"] and NeedsPdbStep.calls == ["1abc"]


def test_update_deletes_inputs_and_keeps_results(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    rcsb.add("2def", "2026-01-12")
    db = make()
    counts = db.update("beginning", "2026-01-31", file_types=FILES, keep_files=False, **VALIDATE, download=True, validate=True)
    assert counts["validated"] == 2 and counts["files_deleted"] == 4
    assert not (root / "q/1abc/1abc.cif").exists()
    assert (root / "q/1abc/validation/validation_summary.json").is_file()
    assert {r["status"] for r in db.store.files("1abc").values()} == {"deleted"}
    downloader.calls.clear()
    assert db.update(end="2026-01-31", file_types=FILES, keep_files=False, **VALIDATE, download=True, validate=True)["validated"] == 0
    assert downloader.calls == []


def test_delete_files_keeps_files_downloaded_earlier(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    db.update(end="2026-01-31", file_types=FILES, keep_files=False, **VALIDATE, download=True, validate=True)
    assert (root / "q/1abc/1abc.cif").is_file()
    assert FakeStep.calls == ["1abc"]


def test_superseded_entries_are_kept_and_excluded(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    rcsb.add("2def", "2026-02-10")
    rcsb.replacements = {"1abc": "2def"}
    db.update(end="2026-02-28", file_types=FILES, validate=False, download=True)
    frame = db.entries(include_superseded=True)
    assert frame.filter(frame["id"] == "1abc")["superseded_by"].to_list() == ["2def"]
    assert db.entries()["id"].to_list() == ["2def"]
    assert (root / "q/1abc/1abc.cif").is_file()


def test_defaults_name_folders_after_the_uniprot_protein(setup, fake_uniprot):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    rcsb.alignments["1abc_1"] = [{"accession": "P1", "start": 70, "end": 138}]
    db = make(attributes=Database.__init__.__kwdefaults__["attributes"],
                   layout=Database.__init__.__kwdefaults__["layout"])
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert db.layout_template == "{query}/{protein}/{entry}"
    assert (root / "q/nsp2/1abc/1abc.cif").is_file()
    assert db.entries()["protein"].to_list() == [["nsp2"]]
    assert set(db.store.cache_get("uniprot")) == {"P1"}


def test_structural_changes_need_accept_changes(setup, tmp_path):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    protein = {"protein": RcsbAttribute("rcsb_polymer_entity.pdbx_description")}
    make(attributes=protein, layout="{protein}/{query}/{entry}").update(
        "beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert (root / "protein_of_1abc/q/1abc/1abc.cif").is_file()

    with pytest.raises(SettingsChanged, match="the layout changed"):
        make(attributes=protein, layout="{entry[1:3]}/{entry}")
    db = make(attributes=protein, layout="{entry[1:3]}/{entry}", accept_changes=True)
    assert db.layout() == 1
    assert (root / "ab/1abc/1abc.cif").is_file()
    assert not (root / "protein_of_1abc").exists()
    reopen(root, rcsb).close()  # the accepted definition was saved

    with pytest.raises(SettingsChanged, match="attribute 'protein' changed"):
        make(attributes={"protein": RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name")}, layout="{entry[1:3]}/{entry}")
    with pytest.raises(SettingsChanged, match="the data_root changed"):
        make(attributes=protein, layout="{entry[1:3]}/{entry}", data_root=tmp_path / "elsewhere")
    (tmp_path / "q.json").write_text(json.dumps({"query": {**QUERY, "service": "full_text"}}))
    reopen(root, rcsb).close()  # opening uses the stored query, not the file
    with pytest.raises(SettingsChanged, match="query 'q' changed"):
        make(attributes=protein, layout="{entry[1:3]}/{entry}")
    db = make(attributes=protein, layout="{entry[1:3]}/{entry}", accept_changes=True)
    assert db.coverage() == {"q": []}
    with pytest.raises(SettingsChanged, match="query 'q' was removed"):
        make(attributes=protein, layout="{entry[1:3]}/{entry}", queries={})


def test_attributes_are_stored_used_in_layout_and_backfilled(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    organism = {"organism": RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name")}
    db = make(attributes=organism, layout="{organism}/{entry}")
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert (root / "organism_of_1abc/1abc/1abc.cif").is_file()
    assert db.entries()["organism"].to_list() == [["organism of 1abc"]]

    both = {**organism, "journal": RcsbAttribute("entry.rcsb_primary_citation.journal_abbrev")}
    db = make(attributes=both, layout="{organism}/{entry}")  # adding is fine
    assert db.update(end="2026-01-31", file_types=FILES, validate=False, download=True)["attributes"] == 1  # backfilled: only the new attribute
    assert db.entries()["journal"].to_list() == ["journal of 1abc"]  # one value per entry

    with pytest.raises(SettingsChanged, match="attribute 'journal' was removed"):
        make(attributes=organism, layout="{organism}/{entry}")
    with pytest.raises(ValueError, match="RcsbAttribute"):
        RcsbAttribute("entry.struct.titlex")
    with pytest.raises(ValueError, match="unknown field"):
        make(attributes=both, layout="{organsim}/{entry}")


def test_computed_attribute_is_stored_rebuilt_or_must_be_passed_again(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10", description="spike")
    Shout.calls = 0
    db = make(attributes={**DESCRIPTION, "shout": Shout("!")}, layout="{shout}/{entry}")
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert (root / "SPIKE/1abc/1abc.cif").is_file()  # "!" is not kept in folder names
    assert db.entries()["shout"].to_list() == [["SPIKE!"]]
    db.update(end="2026-01-31", file_types=FILES, validate=False, download=True)
    assert Shout.calls == 1  # computed once per entity
    assert db.store.get_meta("definition")["attributes"]["shout"]["class"] == "test_database:Shout"

    reopened = reopen(root, rcsb)
    assert isinstance(reopened.attributes["shout"], Shout) and reopened.attributes["shout"].suffix == "!"
    reopened.close()
    with pytest.raises(SettingsChanged, match="attribute 'shout' changed"):
        make(attributes={**DESCRIPTION, "shout": Shout("?")}, layout="{shout}/{entry}")

    class Local(Shout):  # cannot be imported again
        pass

    make(attributes={**DESCRIPTION, "shout": Local("!")}, layout="{shout}/{entry}", accept_changes=True)
    with pytest.raises(ValueError, match="Pass it when opening"):
        reopen(root, rcsb)
    reopened = Database.open(root / "db.sqlite", attributes={"shout": Local("!")}, rcsb=lambda: rcsb)
    assert list(reopened.attributes) == ["description", "shout"]  # passed again, same place
    reopened.close()
    with pytest.raises(TypeError, match="compute"):
        make(attributes={"shout": object()}, layout="{shout}/{entry}")


class Journals:
    """An entry-level attribute that uses entity values and an entry attribute."""

    level = "entry"
    seen: list = []

    def compute(self, records):
        Journals.seen = records
        return {r["id"]: f"{len(r['description'])} in {r['journal']}" for r in records}


def test_attributes_have_levels_and_see_the_ones_before_them(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10", description="spike")
    rcsb.entity_data["1abc_2"] = dict(polymer_type="Protein", sequence="CCC")
    rcsb.values[("rcsb_polymer_entity.pdbx_description", "1abc_2")] = ["fab"]
    attributes = {**DESCRIPTION, "journal": RcsbAttribute("rcsb_primary_citation.journal_abbrev"),
                  "shout": Shout(), "summary": Journals()}
    db = make(attributes=attributes, layout="{journal}/{entry}")
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert ("entry", ["1abc"]) in rcsb.requests  # the entry attribute is fetched per entry
    assert Journals.seen == [{"id": "1abc", "description": ["fab", "spike"], "journal": "journal of 1abc",
                              "shout": ["FAB", "SPIKE"]}]
    assert (root / "journal_of_1abc/1abc/1abc.cif").is_file()
    row = db.entries().row(0, named=True)
    assert row["summary"] == "2 in journal of 1abc" and row["shout"] == ["FAB", "SPIKE"]

    Shout.calls = 0
    rcsb.values[("rcsb_entity_source_organism.ncbi_scientific_name", "1abc_1")] = ["virus"]
    changed = {**attributes, "description": RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name")}
    with pytest.raises(SettingsChanged, match="attributes after it are computed again"):
        make(attributes=changed, layout="{journal}/{entry}")
    db = make(attributes=changed, layout="{journal}/{entry}", accept_changes=True)
    db.update(end="2026-01-31", file_types=FILES, validate=False, download=True)
    assert Shout.calls == 1 and db.entries()["shout"].to_list() == [["ORGANISM OF 1ABC", "VIRUS"]]
    reordered = {name: attributes[name] for name in ("journal", "description", "shout", "summary")}
    with pytest.raises(SettingsChanged, match="order of the attributes"):
        make(attributes=reordered, layout="{journal}/{entry}")

    # The path decides the level: entry fields, also seen from an entity, are stored per entry.
    for path, level in [("struct.title", "entry"), ("entry.struct.title", "entry"), ("rcsb_id", "entity"),
                        ("rcsb_entity_source_organism.ncbi_scientific_name", "entity")]:
        assert RcsbAttribute(path).level == level
    assert RcsbAttribute("entry.struct.title").data_path == "struct.title"
    with pytest.raises(ValueError, match="rcsb_entity_source_organism.ncbi_scientific_name"):
        RcsbAttribute("ncbi_scientific_name")  # not specific enough: the full paths are listed


class CustomStep(ValidationStep):
    """Not registered anywhere: passed to the run as a class."""

    name = "custom"
    metrics = {"value": Metric("Another number")}

    def execute(self, entry):
        return {}

    def summarize(self, entry, result):
        return {"value": 7}


class NeedsToolStep(FakeStep):
    name = "needs_tool"

    @classmethod
    def missing_requirements(cls):
        return "the tool is not installed; install it with X"


def test_files_left_by_an_interrupted_download_are_used(setup, capsys):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    rcsb.add("2def", "2026-01-11")
    db = make()
    db.select("beginning", "2026-01-31")
    db.layout()
    for pdb_id in ("1abc", "2def"):  # what an interrupted run leaves: complete files, no records
        folder = root / "q" / pdb_id
        folder.mkdir(parents=True)
        (folder / f"{pdb_id}.cif").write_text("model")
    (root / "q/2def/2def.cif").unlink()
    counts = db.update(search=False, download=False, entries=["1abc", "2def"], **VALIDATE, validate=True)
    assert counts["validated"] == 1 and counts["waiting_for_files"] == 1
    assert "1 entries have no finished downloads (2def)" in capsys.readouterr().out
    assert db.store.files("1abc")["1abc.cif"]["status"] == "ok"
    db.update(end="2026-01-31", file_types=["cif"], validate=False, download=True)
    assert [c.rsplit("/", 1)[-1] for c in downloader.calls] == ["2def.cif.gz"]  # 1abc's file was adopted


def test_metrics_are_stored_and_tabulated(setup):
    make, rcsb, _, _ = setup
    rcsb.add("1abc", "2026-01-10")
    rcsb.add("2def", "2026-01-11")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    db.update(search=False, download=False, steps=["fake", CustomStep], entries=["1abc"], readme=False, validate=True)
    table = db.metrics()
    assert table.columns == ["id", "custom.value", "deposited.resolution", "fake.half", "fake.value"]
    assert table.rows() == [("1abc", 7.0, 2.0, 21.0, 42.0), ("2def", None, 2.0, None, None)]
    assert db.metrics(["half", "fake.value"]).columns == ["id", "half", "fake.value"]
    with pytest.raises(ValueError, match="ambiguous"):
        db.metrics(["value"])
    assert db.metrics(["molprobity.r_free"])["molprobity.r_free"].to_list() == [None, None]  # no values yet
    with pytest.raises(ValueError, match="not a metric"):
        db.metrics(["r_fre"])


def test_steps_with_missing_tools_are_skipped_once(setup, capsys):
    make, rcsb, _, _ = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    counts = db.update(search=False, download=False, steps=["fake", NeedsToolStep], readme=False, validate=True)
    assert counts["errors"] == 0 and "needs_tool" not in db.store.validations("1abc")
    assert capsys.readouterr().out.count("Skipping needs_tool: the tool is not installed") == 1
    status = {row["step"]: row for row in db.status(["fake", NeedsToolStep]).iter_rows(named=True)}
    assert status["needs_tool"]["to_do"] == 1 and "install it with X" in status["needs_tool"]["missing"]
    with pytest.raises(TypeError, match="ValidationStep subclass"):
        db.update(search=False, download=False, steps=[object], validate=True)


def test_reindex_rebuilds_records_from_the_folders(setup, tmp_path):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    db.update(search=False, download=False, **VALIDATE, validate=True)
    db.close()

    fresh = Database(tmp_path / "fresh.sqlite", data_root=root,
                    queries={"q": tmp_path / "q.json"}, rcsb=lambda: rcsb, downloader=lambda connections: None,
                    **PLAIN)
    fresh.select("beginning", "2026-01-31")
    fresh.layout()
    assert fresh.reindex() == {"files": 2, "results": 1}
    assert fresh.store.validations("1abc")["fake"]["result"] == {"value": 42}
    assert fresh.update(search=False, download=False, **VALIDATE, validate=True)["up_to_date"] == 1
    assert FakeStep.calls == ["1abc"]  # nothing ran again


# UniProtMatch -----------------------------------------------------------------------------

POLYPROTEIN = ("MKTAYIAKQRQISFVKSHFSRQ" * 3 + "GSWNEVLKEALAKHPDGTLLSVEN" * 3 + "DDLTPRWYCQLLVAERNHGKEFTA" * 3
               + "PQRSTVWYACDEFGHIKLMNPQRS" * 5)
RECEPTOR = "MSSSSWLLLSLVAVTAAQSTIEEQAKTFLDKFNHEAEDLFYQSSLASWNYNTNITEENVQNMNNAGDKWSAFLKEQSTLAQMYPLQEIQNLTVKLQLQ"


def uniprot_entries():
    from tfvp.attributes import Product, Reference

    return [Reference("P1", "Polyprotein", POLYPROTEIN, (
                Product("Polyprotein", 1, 336), Product("nsp1", 1, 66), Product("nsp2", 67, 138),
                Product("nsp3", 139, 216), Product("nsp4", 217, 336))),
            Reference("Q1", "Receptor", RECEPTOR, (Product("Receptor", 18, 100), Product("Processed receptor", 18, 80)))]


@pytest.fixture
def fake_uniprot(monkeypatch):
    """UniProt without network; returns the list of fetched accessions."""
    from tfvp import attributes

    fetched = []

    def fetch(accessions):
        fetched.extend(accessions)
        return [r for r in uniprot_entries() if r.accession in accessions]

    monkeypatch.setattr(attributes, "fetch_uniprot", fetch)
    return fetched


class FakeCache:
    def __init__(self):
        self.data = {}

    def get(self, namespace, keys="all"):
        stored = self.data.get(namespace, {})
        return dict(stored) if keys == "all" else {k: stored[k] for k in keys if k in stored}

    def set(self, namespace, values):
        self.data.setdefault(namespace, {}).update(values)


def test_uniprot_match_uses_rcsb_mappings_and_splits_polyproteins(fake_uniprot):
    from tfvp.attributes import Context, UniProtMatch

    rcsb = FakeRcsb()
    rcsb.alignments = {"a_1": [{"accession": "P1", "start": 67, "end": 138}],      # nsp2
                       "b_1": [{"accession": "P1", "start": 67, "end": 216}],      # nsp2-nsp3 fusion
                       "c_1": [{"accession": "Q1", "start": 19, "end": 95}]}       # not split: entry name
    rcsb.entity_data = {"a_1": dict(polymer_type="Protein"), "b_1": dict(polymer_type="Protein"),
                        "c_1": dict(polymer_type="Protein"), "d_1": dict(polymer_type="Protein", sequence="EVQL" * 30),
                        "e_1": dict(polymer_type="RNA"),
                        "f_1": dict(polymer_type="Protein", sequence="GSHM" + POLYPROTEIN[66:138]),  # unmapped
                        "g_1": dict(polymer_type="Protein", sequence="W" * 80)}                      # designed
    entities = [dict(id=i, entry_id=i[0]) for i in rcsb.entity_data]
    context = Context(FakeCache(), rcsb)
    values = UniProtMatch(rename={"nsp2": "Nsp2"}).compute(entities, context)
    assert values == {"a_1": ["Nsp2"], "b_1": ["nsp3", "Nsp2"], "c_1": ["Receptor"], "d_1": ["not_assigned"],
                      "e_1": ["rna"], "f_1": ["Nsp2"], "g_1": ["not_assigned"]}
    assert sorted(fake_uniprot) == ["P1", "Q1"]
    assert UniProtMatch(unmatched="").compute(entities, context)["d_1"] == []
    assert sorted(fake_uniprot) == ["P1", "Q1"]  # cached: not fetched again


class Antibody:
    """A category of your own, as in the docs: uses the description attribute defined before it."""

    level = "entity"

    def compute(self, records):
        return {r["id"]: "antibody" if "Fab" in (r["description"] or "") else "other" for r in records}


def test_own_category_and_combined_folder_names(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10", description="Fab heavy chain")
    rcsb.add("2def", "2026-01-10", description="Spike")
    db = make(attributes={**DESCRIPTION, "kind": Antibody()}, layout="{query}_{kind}/{entry}")
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    assert db.entries()["path"].to_list() == ["q_antibody/1abc", "q_other/2def"]
    with pytest.raises(TypeError, match="RcsbAttribute"):
        make(attributes={"protein": "rcsb_polymer_entity.pdbx_description"})


def test_uniprot_products_with_the_same_sequence_keep_one_name():
    from tfvp.attributes import Product, Reference, consistent_names

    short = Reference("P2", "Polyprotein 1a", POLYPROTEIN[:138], (Product("nsp2 (other name)", 67, 138),))
    renamed = consistent_names([uniprot_entries()[0], short])
    assert renamed[1].products[0].name == "nsp2"


# The website table, READMEs, tables and SQL ------------------------------------------------------


def validated_database(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    rcsb.add("2def", "2026-01-11", method="ELECTRON MICROSCOPY")
    rcsb.entry_data["1abc"].update(r_work=0.19, r_free=0.24)
    db = make(attributes={"protein": RcsbAttribute("rcsb_polymer_entity.pdbx_description")},
                   layout="{protein}/{query}/{entry}")
    db.update("beginning", "2026-01-31", file_types=FILES, validate=False, download=True)
    db.update(search=False, download=False, **VALIDATE, validate=True)
    return db, root


def test_website_table_matches_the_original(setup, tmp_path):
    import sqlite3

    db, _ = validated_database(setup)
    table = db.website(tmp_path / "stats.db", github="https://github.com/me/repo/tree/master/{path}")
    assert table.columns == ["pdbid", "datapath", "github", "protein", "virus", "method", "hasRerefinement",
                             "resolution", "rmsd_median", "rwork", "rfree", "description"]
    connection = sqlite3.connect(tmp_path / "stats.db")
    connection.row_factory = sqlite3.Row
    rows = [dict(r) for r in connection.execute("SELECT * FROM stats ORDER BY pdbid")]
    assert rows[0] == {"pdbid": "1abc", "datapath": "protein_of_1abc/q/1abc",
                       "github": "https://github.com/me/repo/tree/master/protein_of_1abc/q/1abc",
                       "protein": "protein of 1abc", "virus": "q", "method": "X-RAY DIFFRACTION",
                       "hasRerefinement": 0, "resolution": 2.0, "rmsd_median": None, "rwork": 0.19, "rfree": 0.24,
                       "description": "t"}
    assert db.website(rfree="fake.half")["rfree"].to_list() == [21.0, 21.0]
    db.website(tmp_path / "stats.json")
    assert json.loads((tmp_path / "stats.json").read_text())[1]["rfree"] is None
    with pytest.raises(ValueError, match="not an entry field"):
        db.website(protein="proteinn")
    with pytest.raises(ValueError, match="Unknown website format"):
        db.website(tmp_path / "stats.xlsx")


def test_readme_takes_the_overview_from_the_database(setup):
    from tfvp.database.readme import Readme
    from tfvp.validate.steps import STEPS as VALIDATION_STEP_CLASSES

    db, root = validated_database(setup)
    entry = db._entries(["1abc"])[0]
    Readme(VALIDATION_STEP_CLASSES, check_links=False).write(db, entry)
    text = (root / "protein_of_1abc/q/1abc/README.md").read_text()
    assert "**Protein name**: protein of 1abc" in text and "**Title**: t" in text
    assert "**Query**: q" in text


def test_update_can_rewrite_every_readme(setup, monkeypatch):
    from tfvp.database import readme

    written = []
    monkeypatch.setattr(readme.Readme, "write", lambda self, db, entry: written.append(entry["id"]) or entry["id"])
    db, _ = validated_database(setup)
    counts = db.update(search=False, download=False, validate=False, readme="all")
    assert counts == {"readmes": 2, "protein_folders": 2} and written == ["1abc", "2def"]
    with pytest.raises(ValueError, match="readme is True, False or 'all'"):
        db.update(readme="some", download=True, validate=True)
    with pytest.raises(ValueError, match="Nothing to do"):
        db.update(search=False, download=False, validate=False)


def test_path_lookup_and_missing_database(setup):
    from tfvp.rcsb import find_paths

    assert "entry.rcsb_primary_citation.journal_abbrev" in find_paths("journal_abbrev")
    assert find_paths("no_such_field") == []
    with pytest.raises(FileNotFoundError, match="create one with"):
        Database.open(setup[3] / "missing.sqlite")


def test_attributes_are_columns_and_deposited_numbers_are_metrics(setup):
    import polars as pl

    db, root = validated_database(setup)
    names = db.tables()
    assert names[:4] == ["meta", "query", "coverage", "entry"]
    assert {"validation", "metric", "cache"} <= set(names) and "entity_attribute" not in names
    entry = db.sql("SELECT * FROM entry ORDER BY id")
    assert entry.columns[:3] == ["id", "title", "method"] and "resolution" not in entry.columns
    assert entry["title"].to_list() == ["t", "t"]  # fetched with every entry, not an attribute
    entity = db.sql("SELECT * FROM entity ORDER BY id")
    assert entity.columns == ["id", "entry_id", "protein"]
    metric = db.sql("SELECT * FROM metric WHERE step = 'deposited' AND entry_id = '1abc' ORDER BY name")
    assert metric.select("name", "value").rows() == [("r_free", 0.24), ("r_work", 0.19), ("resolution", 2.0)]
    assert db.metrics(["deposited.r_free"])["deposited.r_free"].to_list() == [0.24, None]

    combined = db.sql("SELECT e.id, e.title, en.protein, m.value AS half FROM entry e "
                           "JOIN entity en ON en.entry_id = e.id "
                           "JOIN metric m ON m.entry_id = e.id AND m.step = 'fake' AND m.name = 'half' "
                           "WHERE e.method = ? ORDER BY e.id", ["X-RAY DIFFRACTION"])
    assert combined.rows() == [("1abc", "t", "protein of 1abc", 21.0)]
    frame = db.entries()
    assert frame.schema["title"] == pl.String and frame["protein"].to_list() == [["protein of 1abc"],
                                                                                 ["protein of 2def"]]

    config = db.config()
    assert list(config) == ["database_path", "data_root", "queries", "attributes", "layout"]
    assert config["data_root"] == str(root.resolve()) and config["queries"] == {"q": QUERY}
    assert repr(config["attributes"]["protein"]) == "RcsbAttribute('rcsb_polymer_entity.pdbx_description')"
    make, rcsb, downloader, _ = setup
    Database(**config, rcsb=lambda: rcsb).close()  # the same definition: no SettingsChanged
    assert "UniProtMatch(unmatched='not_assigned'" in repr(Database.__init__.__kwdefaults__["attributes"]["protein"])
    db.close()


def test_open_adds_what_is_passed_to_the_stored_definition(setup):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    make(attributes=DESCRIPTION, layout="{query}/{entry}").close()
    opened = Database.open(root / "db.sqlite", queries={"r": QUERY},
                          attributes={"journal": RcsbAttribute("rcsb_primary_citation.journal_abbrev")},
                          rcsb=lambda: rcsb)
    assert list(opened.queries) == ["q", "r"] and list(opened.attributes) == ["description", "journal"]
    assert opened.sql("SELECT * FROM entry").columns[-1] == "journal"  # a new column
    opened.close()
    reopened = reopen(root, rcsb)
    assert list(reopened.queries) == ["q", "r"] and list(reopened.attributes) == ["description", "journal"]
    reopened.close()
    with pytest.raises(SettingsChanged, match="layout changed"):
        Database.open(root / "db.sqlite", layout="{entry}", rcsb=lambda: rcsb)
    with pytest.raises(SettingsChanged, match="attribute 'description' changed"):
        Database.open(root / "db.sqlite", rcsb=lambda: rcsb,
                     attributes={"description": RcsbAttribute("rcsb_entity_source_organism.ncbi_scientific_name")})
    Database.open(root / "db.sqlite", layout="{entry}", accept_changes=True, rcsb=lambda: rcsb).close()
    assert reopen(root, rcsb).layout_template == "{entry}"


def test_database_in_memory_runs_and_can_be_saved(setup, tmp_path):
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make(database=None, attributes=DESCRIPTION)
    assert db.database_path is None and db.config()["database_path"] is None
    db.update(start="beginning", end="2026-02-01", download=True, validate=True)
    assert db.entries()["id"].to_list() == ["1abc"]
    saved = db.save(tmp_path / "copy" / "saved.sqlite")
    with pytest.raises(FileExistsError):
        db.save(saved)
    db.close()
    assert not (root / "db.sqlite").exists()
    reopened = Database.open(saved, rcsb=lambda: rcsb)
    assert reopened.data_root == root and reopened.entries()["id"].to_list() == ["1abc"]
    reopened.close()


def test_data_root_is_needed_only_to_download_and_validate(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make(data_root=None)
    assert db.config()["data_root"] is None
    counts = db.update(start="beginning", end="2026-02-01")  # searches only, by default
    assert "files" not in counts and db.entries()["path"].to_list() == ["q/1abc"]
    with pytest.raises(MissingDataRoot, match="data_root"):
        db.update(search=False, download=True)
    with pytest.raises(MissingDataRoot):
        db.data_root
    db.close()
    assert not (root / "q").exists()  # no folders without a data root
    opened = Database.open(root / "db.sqlite", data_root=root, rcsb=lambda: rcsb,
                           downloader=lambda connections: downloader)  # the first data root is no change
    opened.update(search=False, download=True, validate=True, **VALIDATE)
    assert (root / "q/1abc/1abc.cif").is_file()
    opened.close()
    again = make(data_root=None)  # the full definition without a data root keeps the stored one
    assert again.data_root == root
    again.close()
