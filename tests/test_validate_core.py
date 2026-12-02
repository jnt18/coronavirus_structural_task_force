"""Core validation helpers that need no network, Docker or cctbx run."""

import zipfile

import pytest

from tfvp.validate.base import Entry, ValidationStep
from tfvp.validate.checkmymetal import metal_elements
from tfvp.validate.orchestrator import find_structure_files
from tfvp.validate.pdb_redo import extract_flat
from tfvp.validate.phenix_replication.molprobity import _flipped_residues

PDB = """\
ATOM      1  N   ALA A   1      11.104   6.134  -6.504  1.00  0.00           N
HETATM    2 ZN    ZN A 101      10.000   5.000  -5.000  1.00  0.00          ZN
END
"""


def test_pdb_redo_archive_is_unpacked_flat_without_cleanup_files(tmp_path):
    archive = tmp_path / "1abc.zip"
    with zipfile.ZipFile(archive, "w") as zipped:
        for name in ("1abc/data.json", "1abc/1abc_final.pdb", "1abc/1abc_final.py", "1abc/index.html",
                     "1abc/wc/pdbout.txt", "1abc/wf/pdbout.txt", "1abc/1abc_final.dssp"):
            zipped.writestr(name, "x")
    extract_flat(archive, tmp_path / "out")
    files = sorted(p.relative_to(tmp_path / "out").as_posix() for p in (tmp_path / "out").rglob("*") if p.is_file())
    assert files == ["1abc_final.pdb", "data.json", "wf/pdbout.txt"]


def test_unsafe_archive_paths_are_rejected(tmp_path):
    archive = tmp_path / "bad.zip"
    with zipfile.ZipFile(archive, "w") as zipped:
        zipped.writestr("1abc/../../escape.txt", "x")
    with pytest.raises(ValueError):
        extract_flat(archive, tmp_path / "out")


def test_structure_factor_cif_is_not_taken_as_model(tmp_path):
    for name in ("1abc-sf.cif", "1abc.cif", "1abc.MTZ"):
        (tmp_path / name).write_text("")
    found = find_structure_files(tmp_path)
    assert found["cif"].name == "1abc.cif" and found["mtz"].name == "1abc.MTZ" and found["pdb"] is None


def test_default_is_complete_checks_target(tmp_path):
    class Step(ValidationStep):
        name = "demo"

        def target(self, entry):
            return entry.path / "out.txt"

        def execute(self, entry):
            self.target(entry).write_text("done")

    entry = Entry("1abc", tmp_path)
    assert Step().run(entry) == "done"
    assert Step().run(entry) == "skipped"


def test_metal_elements(tmp_path):
    model = tmp_path / "1abc.pdb"
    model.write_text(PDB)
    assert metal_elements(model) == {"Zn"}


def test_flipped_residues_from_reduce2_report():
    # Report rows: type, model, alt, chain, resname, resid, ..., word 14 = flip state.
    flipped = "AmideFlip 0 B A ASN 52A " + " ".join(["v"] * 8) + " Flipped AnglesAdjusted"
    kept = "HisFlip 0 B A HIS 41 " + " ".join(["v"] * 8) + " Unflipped AnglesNotAdjusted"
    report = "\n".join(["BEGIN REPORT: Model 0 Alt 'B':", flipped, kept, "END REPORT"])
    assert list(_flipped_residues(report)) == [("A", "ASN", "52", "A", "B")]


AUSPEX_STDOUT = """\
_______________________________________________________________________________

                          QUANTITATIVE ICE RING SCORE

| resolution (Ang)   | score   |
|--------------------|---------|
| 3.95-3.81          | 0.01    |
| 1.723-1.171        | 0.04    |
_______________________________________________________________________________

                 Not-excluded Beamstop unMask Outliers (NEMOs)

| indices   | resolution (Ang)   | F/sigF   |
|-----------|--------------------|----------|
| 12-3      | 12.50              | 4.000    |
| 0010      | 11.20              | 5.000    |
_______________________________________________________________________________

                 Not-excluded Beamstop unMask Outliers (NEMOs)

| indices   | resolution (Ang)   | I/sigI   |
|-----------|--------------------|----------|
_______________________________________________________________________________

                                GENERATING PLOTS:
"""


def test_auspex_parse_report():
    from tfvp.validate.auspex import parse_report

    report = parse_report(AUSPEX_STDOUT)
    assert report["ice_ring_score_type"] == "helcaraxe"
    assert report["ice_ring_scores"] == [{"resolution": "3.95-3.81", "score": 0.01},
                                         {"resolution": "1.723-1.171", "score": 0.04}]
    assert report["nemo_count"] == 2  # NEMO indices like "12-3" are not read as ice-ring ranges
    assert parse_report("") == {"ice_ring_scores": [], "ice_ring_score_type": None, "nemo_count": None}
