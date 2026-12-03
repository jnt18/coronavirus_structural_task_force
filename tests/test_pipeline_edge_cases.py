"""Pipeline edge cases: revisions, failures, file types added later, rmsd partners, reindex.

Each test reproduces a bug found in review; no network.
"""

import json

from test_database import FakeStep, NeedsPdbStep, FakeDownloader, FakeRcsb, setup, FILES, VALIDATE  # noqa: F401
from tfvp.validate import rmsd as rmsd_module


class Flaky(FakeStep):
    name = "fake"
    fail = False
    def execute(self, entry):
        if type(self).fail:
            raise RuntimeError("boom")
        return {}
    def summarize(self, entry, result):
        return {"value": 42 if not type(self).fail else 0}


def test_revision_failure_keeps_old_revisions_result_in_summary(setup, monkeypatch):
    from tfvp.validate import steps as built_in
    monkeypatch.setitem(built_in.STEPS, "fake", Flaky)
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, download=True, validate=True, steps=["fake"], readme=False)
    rcsb.add("1abc", "2026-01-10", revision="2026-02-05", version="1.1")
    Flaky.fail = True
    db.update(end="2026-02-28", file_types=FILES, download=True, validate=True, steps=["fake"], readme=False)
    assert db.store.validations("1abc")["fake"]["status"].startswith("error")
    summary = json.loads((root / "q/1abc/validation/validation_summary.json").read_text())
    # Was: summary (and so README) still presents revision 1.0's result as the entry's result
    assert summary["fake"]["status"].startswith("error"), summary


def test_keep_files_false_new_file_type_never_reaches_no_input_step(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    kw = dict(keep_files=False, download=True, validate=True, steps=["fake", "needs_pdb"], readme=False)
    db.update("beginning", "2026-01-31", file_types=["cif"], **kw)
    assert db.store.validations("1abc")["needs_pdb"]["status"].startswith("no_input")
    db.update(end="2026-01-31", file_types=["cif", "pdb"], **kw)   # add the file type the step lacked
    # Was: pdb never downloaded, needs_pdb never run
    assert NeedsPdbStep.calls == ["1abc"], (NeedsPdbStep.calls, downloader.calls)


def test_rmsd_pairs_use_old_revision_of_partner(setup, monkeypatch):
    make, rcsb, downloader, root = setup
    read = []
    monkeypatch.setattr(rmsd_module, "load_chains", lambda path, eid, ents, match: [path.read_text()])
    monkeypatch.setattr(rmsd_module, "compare", lambda a, b, c: (read.append((a[0], b[0])) or
                        {"chain": "A", "other_chain": "A", "rmsd": 1.0, "aligned_atoms": 3}))
    monkeypatch.setattr(rmsd_module.RmsdStep, "missing_requirements", classmethod(lambda cls: None))
    kw = dict(file_types=["cif"], download=True, validate=True, steps=["rmsd"], readme=False,
              step_options={"rmsd": {"heatmap": False}})
    rcsb.add("2def", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", **kw)
    (root / "q/2def/2def.cif").write_text("2def OLD coordinates")
    # 2def revised; 1abc released; 2def's new cif fails to download this run
    rcsb.add("2def", "2026-01-10", revision="2026-02-05", version="1.1")
    rcsb.add("1abc", "2026-02-05")
    downloader.fail = {"2def.cif"}
    db.update(end="2026-02-28", **kw)
    assert "2def" not in db.store.pairs("1abc")  # 2def's model of revision 1.1 was not on disk: not compared
    downloader.fail = set()
    db.update(end="2026-02-28", **kw)   # 2def's new revision arrives and is validated
    assert "OLD" not in str(read), read


def test_new_file_type_with_validate_in_one_call_needs_two_runs(setup):
    make, rcsb, downloader, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    kw = dict(download=True, validate=True, steps=["fake", "needs_pdb"], readme=False)
    db.update("beginning", "2026-01-31", file_types=["cif"], **kw)
    db.update(end="2026-01-31", file_types=["cif", "pdb"], **kw)
    assert NeedsPdbStep.calls == ["1abc"], NeedsPdbStep.calls


def test_rmsd_finish_updates_metrics_but_not_result(setup, monkeypatch):
    make, rcsb, downloader, root = setup
    monkeypatch.setattr(rmsd_module, "load_chains", lambda path, eid, ents, match: [path.read_text()])
    monkeypatch.setattr(rmsd_module, "compare", lambda a, b, c: {"chain": "A", "other_chain": "A", "rmsd": 1.0, "aligned_atoms": 3})
    monkeypatch.setattr(rmsd_module.RmsdStep, "missing_requirements", classmethod(lambda cls: None))
    kw = dict(file_types=["cif"], download=True, validate=True, steps=["rmsd"], readme=False,
              step_options={"rmsd": {"heatmap": False}})
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", **kw)
    rcsb.add("2def", "2026-02-05")
    db.update(end="2026-02-28", **kw)
    metric = db.store.metric_values([("rmsd", "compared")])["1abc"][("rmsd", "compared")]
    result = db.store.validations("1abc")["rmsd"]["result"]["compared"]

    assert metric == result == 1, (metric, result)


def test_metric_nan():
    from tfvp.validate.base import Metric
    m = Metric("x")
    print([m.value("x", {"x": v}) for v in (float("nan"), "nan", float("inf"), "inf", "1.5", [1])])


def test_check_input_exception_escapes_run(tmp_path):
    from tfvp.validate.base import Entry, find_structure_files
    from tfvp.validate.checkmymetal import CheckMyMetalStep
    (tmp_path / "1abc.cif").write_text("not a cif")
    entry = Entry("1abc", tmp_path, "X-RAY DIFFRACTION", files=find_structure_files(tmp_path))
    status = CheckMyMetalStep().run(entry)   # documented: "Never raises"
    assert status.startswith("error")


def test_readme_crash_aborts_update_and_loses_records(setup):
    make, rcsb, downloader, root = setup   # fake downloader writes the URL as file content: unparseable model
    rcsb.add("1abc", "2026-01-10")
    db = make()
    try:
        db.update("beginning", "2026-01-31", file_types=["cif"], download=True, validate=True, steps=["fake"], readme=True)
    except Exception as exc:
        print("update raised", type(exc).__name__)
    summary = json.loads((root / "q/1abc/validation/validation_summary.json").read_text())
    assert db.store.validations("1abc") != {} , ("summary has", list(summary), "db has nothing")


def test_reindex_marks_old_step_version_results_current(setup, tmp_path):
    from tfvp import Database
    make, rcsb, _, root = setup
    rcsb.add("1abc", "2026-01-10")
    db = make()
    db.update("beginning", "2026-01-31", file_types=FILES, download=True, validate=True, steps=["fake"], readme=False)
    db.close()
    FakeStep.version = 2          # the step's results changed since
    fresh = Database(tmp_path / "fresh.sqlite", data_root=root, queries={"q": tmp_path / "q.json"},
                     rcsb=lambda: rcsb, downloader=lambda connections: None, attributes={}, layout="{query}/{entry}")
    fresh.select("beginning", "2026-01-31"); fresh.layout(); fresh.reindex()
    fresh.update(search=False, validate=True, steps=["fake"], readme=False)
    assert FakeStep.calls == ["1abc", "1abc"], FakeStep.calls


def test_metric_extract_on_incomplete_result():
    from tfvp.validate.auspex import AuspexStep
    for name, spec in AuspexStep.metrics.items():
        spec.value(name, {"ice_ring_scores": [{"score": None, "resolution": "3-4"}]})
