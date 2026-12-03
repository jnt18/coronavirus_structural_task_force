"""Core validation helpers that need no network, Docker or cctbx run."""

import zipfile

import pytest

from tfvp.validate.base import Entry, ValidationStep
from tfvp.validate.checkmymetal import metal_elements
from tfvp.validate.base import find_structure_files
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


def test_methods_decide_which_steps_apply(tmp_path):
    from tfvp.validate.auspex import AuspexStep
    from tfvp.validate.base import Entry
    from tfvp.validate.pdb_redo import PDBRedoStep
    from tfvp.validate.phenix_replication.xtriage import XtriageStep

    def entry(method):
        return Entry("1abc", tmp_path, exp_method=method, files={"mtz": tmp_path / "x.mtz"})

    joint = entry("NEUTRON DIFFRACTION; X-RAY DIFFRACTION")
    assert joint.is_xray and joint.is_diffraction and not joint.is_em
    nmr, microed = entry("SOLUTION NMR"), entry("ELECTRON CRYSTALLOGRAPHY")
    for step in (XtriageStep(), AuspexStep(), PDBRedoStep()):
        assert step.check_input(nmr).startswith("not_applicable")
        assert step.check_input(joint) is None
    for step in (XtriageStep(), PDBRedoStep()):  # MicroED: diffraction data, which PDB-REDO also refines
        assert step.check_input(microed) is None
    assert entry("ELECTRON MICROSCOPY").is_em and not entry("ELECTRON CRYSTALLOGRAPHY").is_em


def test_modified_residues_count_as_their_parent():
    from tfvp.validate.sequence import _one_letter

    assert _one_letter(["MET", "MSE", "SEP", "UNK", "ALA,GLY", "XYZ1", "PSU", "A"]) == "MMSXAXUA"


def test_structure_factors_are_fetched_for_every_diffraction_method():
    from tfvp.fetch import plan_files

    def names(method):
        return [s.name for s in plan_files({"id": "1abc", "method": method, "emdb_ids": [], "has_experimental_data": 1},
                                           ["cif", "mtz"])]

    assert "1abc-sf.cif" in names("ELECTRON CRYSTALLOGRAPHY")  # MicroED
    assert "1abc-sf.cif" in names("NEUTRON DIFFRACTION; X-RAY DIFFRACTION")
    assert names("SOLUTION NMR") == ["1abc.cif"]


def test_expression_tags_are_not_mutations():
    from tfvp.validate.sequence import align_reference

    reference = ("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYT"
                 "HMKALRPDEDRLSPLHSVYVDQWDWERVMGDGERQFSTLKSTVEAIWAGIKATEAAVSEEFGLAPFLPDQIHFVHSQELLSRYPDLDAKGRERA"
                 "IAKDLGAVFLVGIGGKLSDGHRHDVRAPDYDDWSTPSELG")
    core = reference[100:200]
    candidates = [{"name": "x", "sequence": reference, "start": 1}]
    tagged = align_reference("MGSSHHHHHHSSGLVPRGSH" + core + "LEHHHHHH", candidates)
    assert tagged["mutations"] == [] and tagged["identity"] == 100.0 and tagged["terminal_differences"]
    assert (tagged["reference_start"], tagged["reference_end"]) == (101, 200)
    assert align_reference("W" + core[1:], candidates)["mutations"] == ["P101W"]  # a real one at the end stays
    assert align_reference(core[:-3] + "W" + core[-2:], candidates)["mutations"] == ["L198W"]


def test_representative_positions_include_nucleotides_and_ligands(tmp_path):
    from tfvp.validate.em_map_fit import ca_positions

    model = tmp_path / "m.pdb"
    model.write_text(
        "ATOM      1  CA  ALA A   1       1.000   2.000   3.000  1.00 10.00           C\n"
        "ATOM      2  P     U B   1       4.000   5.000   6.000  1.00 10.00           P\n"
        "ATOM      3  C1'   U B   1       7.000   8.000   9.000  1.00 10.00           C\n"
        "HETATM    4  C1  LIG C   1       0.000   0.000   0.000  1.00 10.00           C\n"
        "HETATM    5  C2  LIG C   1       2.000   2.000   2.000  1.00 10.00           C\n"
        "END\n")
    positions = ca_positions(model)
    assert positions[("A", "1")] == (1.0, 2.0, 3.0)
    assert positions[("B", "1")] == (7.0, 8.0, 9.0)  # the last of P/C3'/C1', as CCP-EM
    assert positions[("C", "1")] == (1.0, 1.0, 1.0)  # a ligand's centre


def test_free_set_comes_from_the_wwpdb_status(tmp_path):
    import gemmi

    from tfvp.fetch import sf_cif_to_mtz

    rows = []
    for i, (h, k, l) in enumerate((h, k, l) for h in range(1, 6) for k in range(0, 4) for l in range(0, 4)):
        status = "f" if i % 5 == 0 else ("h" if i % 7 == 0 else "o")
        flag = 1 if status == "f" else 0  # free set is flag 1 here, as in 6yb7
        rows.append(f"{h} {k} {l} {10 + i}.0 1.0 {status} {flag}")
    (tmp_path / "x-sf.cif").write_text(
        "data_rxsf\n_cell.length_a 50\n_cell.length_b 60\n_cell.length_c 70\n_cell.angle_alpha 90\n"
        "_cell.angle_beta 90\n_cell.angle_gamma 90\n_symmetry.space_group_name_H-M 'P 1'\n"
        "loop_\n_refln.index_h\n_refln.index_k\n_refln.index_l\n_refln.F_meas_au\n_refln.F_meas_sigma_au\n"
        "_refln.status\n_refln.pdbx_r_free_flag\n" + "\n".join(rows) + "\n")
    sf_cif_to_mtz(tmp_path / "x-sf.cif", tmp_path / "x.mtz")
    mtz = gemmi.read_mtz_file(str(tmp_path / "x.mtz"))
    flags = mtz.column_with_label("FreeR_flag").array
    free = sum(1 for i in range(len(rows)) if i % 5 == 0)
    assert len(flags) == len(rows) and not any(f != f for f in flags)  # every reflection has a flag
    assert sum(1 for f in flags if f == 0) == free  # 'f' rows are the free set (0), all others work


def test_all_atom_steps_skip_ca_only_models(tmp_path):
    from tfvp.validate.base import Entry
    from tfvp.validate.phenix_replication.cablam import CablamStep
    from tfvp.validate.phenix_replication.clashscore import ClashscoreStep

    lines = [f"ATOM  {i:5d}  CA  ALA A{i:4d}    {i * 3.8:8.3f}   0.000   0.000  1.00 10.00           C" for i in range(1, 6)]
    (tmp_path / "ca.pdb").write_text("\n".join(lines) + "\nEND\n")
    entry = Entry("9cao", tmp_path, exp_method="X-RAY DIFFRACTION", files={"pdb": tmp_path / "ca.pdb"})
    assert ClashscoreStep().check_input(entry).startswith("not_applicable")
    assert CablamStep().check_input(entry) is None  # CaBLAM is made for such models


def test_em_resolution_skips_mmcif_null_values(tmp_path):
    from tfvp.validate.em_map_fit import EMMapFitStep

    model = tmp_path / "m.cif"
    model.write_text("data_m\n_refine.ls_d_res_high .\n_em_3d_reconstruction.resolution 3.1\n")
    assert EMMapFitStep()._resolution(model) == 3.1
    model.write_text("data_m\n_refine.ls_d_res_high .\n_em_3d_reconstruction.resolution ?\n")
    assert EMMapFitStep()._resolution(model) is None  # falls back to the EMDB header instead of failing


def test_downloads_are_retried_after_connection_failures(tmp_path, monkeypatch):
    import asyncio

    import aiohttp

    import tfvp.fetch as fetch

    monkeypatch.setattr(fetch, "RETRY_WAITS", (0.0, 0.0))
    calls = []

    async def flaky(self, url, dest, gunzip):
        calls.append(url)
        if len(calls) < 3:
            raise aiohttp.ClientConnectionError("refused")
        return 7

    async def missing(self, url, dest, gunzip):
        calls.append(url)
        raise fetch.NotAvailable(url)

    async def run():
        async with fetch.Downloader() as downloader:
            return await downloader.get("https://x/y", tmp_path / "y", False)

    monkeypatch.setattr(fetch.Downloader, "_get_once", flaky)
    assert asyncio.run(run()) == 7 and len(calls) == 3
    calls.clear()
    monkeypatch.setattr(fetch.Downloader, "_get_once", missing)
    try:
        asyncio.run(run())
    except fetch.NotAvailable:
        pass
    assert len(calls) == 1  # a 404 is final
