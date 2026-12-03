"""The sequence and rmsd steps, reference sequences from attributes, and weekly reports (no network)."""

import math

import gemmi
import pytest
from test_database import FakeCache, FakeDownloader, FakeRcsb, fake_uniprot, setup, uniprot_entries  # noqa: F401

from tfvp.attributes import Context, FastaMatch, RcsbAttribute, UniProtMatch
from tfvp.validate import rmsd as rmsd_module

REFERENCE = "ACDEFGHIKLMNPQRSTVWY"
MUTANT = "ACDEYGHIKLMNPQRSTVWY"  # F5Y
DESCRIPTION = "rcsb_polymer_entity.pdbx_description"


def mmcif(entry: str, entities: list[tuple[str, dict]], shift: float = 0.0, glycans=()) -> str:
    """A minimal mmCIF: per entity its sequence and ``{chain: modelled residue numbers}``, Cα atoms only.

    ``glycans``: ``(chain, residue number)`` of asparagines (of the first entity) with a NAG attached.
    """
    lines = [f"data_{entry}", "loop_", "_entity.id", "_entity.type"]
    lines += [f"{i} polymer" for i in range(1, len(entities) + 1)] + [f"{len(entities) + 1} non-polymer"]
    lines += ["loop_", "_entity_poly.entity_id", "_entity_poly.type"]
    lines += [f"{i} polypeptide(L)" for i in range(1, len(entities) + 1)]
    lines += ["loop_", "_entity_poly_seq.entity_id", "_entity_poly_seq.num", "_entity_poly_seq.mon_id"]
    for i, (sequence, _) in enumerate(entities, 1):
        lines += [f"{i} {n} {gemmi.expand_one_letter(c, gemmi.ResidueKind.AA)}" for n, c in enumerate(sequence, 1)]
    lines += ["loop_"] + [f"_atom_site.{k}" for k in (
        "group_PDB", "id", "type_symbol", "label_atom_id", "label_comp_id", "label_asym_id", "label_entity_id",
        "label_seq_id", "label_alt_id", "pdbx_PDB_ins_code", "occupancy", "B_iso_or_equiv", "Cartn_x", "Cartn_y",
        "Cartn_z", "auth_seq_id", "auth_asym_id", "pdbx_PDB_model_num")]
    serial = 0
    for i, (sequence, chains) in enumerate(entities, 1):
        for chain, numbers in chains.items():
            for n in numbers:
                serial += 1
                x, y, z = 2.3 * math.cos(n * 1.745), 2.3 * math.sin(n * 1.745), 1.5 * n + (shift if n % 2 else 0)
                name = gemmi.expand_one_letter(sequence[n - 1], gemmi.ResidueKind.AA)
                lines.append(f"ATOM {serial} C CA {name} {chain} {i} {n} . ? 1.0 20.0 {x:.3f} {y:.3f} {z:.3f} "
                             f"{n} {chain} 1")
    sugar = len(entities) + 1
    for k, (chain, n) in enumerate(glycans):
        lines.append(f"HETATM {serial + k + 1} C C1 NAG G{k} {sugar} . . ? 1.0 20.0 0.000 0.000 {1.5 * n:.3f} "
                     f"{900 + k} {chain} 1")
    if glycans:
        lines += ["loop_"] + [f"_struct_conn.{k}" for k in (
            "id", "conn_type_id", "ptnr1_label_asym_id", "ptnr1_label_comp_id", "ptnr1_label_seq_id",
            "ptnr1_label_atom_id", "ptnr1_auth_asym_id", "ptnr1_auth_seq_id", "ptnr2_label_asym_id",
            "ptnr2_label_comp_id", "ptnr2_label_seq_id", "ptnr2_label_atom_id", "ptnr2_auth_asym_id",
            "ptnr2_auth_seq_id")]
        lines += [f"covale{k} covale {chain} ASN {n} ND2 {chain} {n} G{k} NAG . C1 {chain} {900 + k}"
                  for k, (chain, n) in enumerate(glycans)]
    return "\n".join(lines) + "\n"


class ModelDownloader(FakeDownloader):
    """Writes a model for each .cif: ``models[entry] = (entities, shift)``."""

    def __init__(self, models):
        super().__init__()
        self.models = models

    async def get(self, url, dest, gunzip):
        name = url.rsplit("/", 1)[-1].removesuffix(".gz")
        if not name.endswith(".cif"):
            return await super().get(url, dest, gunzip)
        self.calls.append(url)
        entry = name.removesuffix(".cif")
        entities, shift, *glycans = self.models[entry]
        dest.write_text(mmcif(entry, entities, shift, glycans[0] if glycans else ()))
        return dest.stat().st_size


def database(setup, models, descriptions, layout="{query}/{protein}/{entry}", **attributes):  # noqa: F811
    from tfvp import Database

    make, rcsb, _, root = setup
    for entry, description in descriptions.items():
        rcsb.add(entry, "2026-01-07", description=description)
    downloader = ModelDownloader(models)
    db = Database(root / "db.sqlite", data_root=root, queries={"q": {"query": {"type": "terminal", "service": "text"}}},
                  attributes=attributes or {"protein": RcsbAttribute(DESCRIPTION)}, layout=layout,
                  rcsb=lambda: rcsb, downloader=lambda connections: downloader)
    db.update("beginning", "2026-01-31", file_types=["cif"], download=True)
    return db, root


def test_rmsd_compares_within_the_folder_once_and_draws_a_heatmap(setup, monkeypatch):  # noqa: F811
    one = [(REFERENCE, {"A": range(1, 21)})]
    models = {"1abc": (one, 0.0), "2abc": (one, 0.0), "3abc": (one, 0.6), "4xyz": (one, 0.0)}
    db, root = database(setup, models, {"1abc": "Spike", "2abc": "Spike", "3abc": "Spike", "4xyz": "Other"})
    run = dict(search=False, validate=True, steps=["rmsd"], readme=False)
    db.update(**run)

    pairs = db.rmsd("q/Spike")
    assert pairs.height == 3 and set(pairs["entry_1"]) | set(pairs["entry_2"]) == {"1abc", "2abc", "3abc"}
    same = pairs.filter(entry_1="1abc", entry_2="2abc")
    assert same["rmsd"].item() == 0.0 and same["aligned_atoms"].item() == 20
    assert 0 < pairs.filter(entry_1="1abc", entry_2="3abc")["rmsd"].item() < 1
    metrics = db.metrics(["compared", "rmsd_min", "rmsd_median"]).sort("id")
    assert metrics["compared"].to_list() == [2.0, 2.0, 2.0, 0.0]  # updated after the run, not as validated
    assert metrics["rmsd_min"].to_list()[:2] == [0.0, 0.0] and metrics["rmsd_min"][3] is None
    csv = (root / "q/Spike/1abc/validation/rmsd.csv").read_text().splitlines()
    assert csv[0] == "entry,chain,other_entry,other_chain,rmsd,aligned_atoms" and csv[1].startswith("1abc,A,2abc,A,0.0")
    assert len(csv) == 3
    assert (root / "q/Spike/heatmap.png").is_file() and not (root / "q/Other/heatmap.png").exists()
    assert db.website()["rmsd_median"].to_list()[:2] == metrics["rmsd_median"].to_list()[:2]

    counted = []
    real = rmsd_module.compare
    monkeypatch.setattr(rmsd_module, "compare", lambda *a: counted.append(a[0]) or real(*a))
    db.update(**run, force=True)
    assert counted == []  # every pair is stored for these versions

    # One folder up, other proteins are in reach, but only chains of the same protein are compared...
    db.update(**run, force=True, step_options={"rmsd": {"depth": 1}})
    assert db.rmsd("q").height == 6 and db.rmsd("q").filter(entry_2="4xyz")["rmsd"].null_count() == 3
    assert (root / "q/heatmap.png").is_file()
    # ... unless the match attribute is switched off, which recomputes the pairs.
    db.update(**run, force=True, step_options={"rmsd": {"depth": 1, "match": ""}})
    assert db.rmsd("q").filter(entry_2="4xyz")["rmsd"].null_count() == 0
    assert db.metrics(["compared"]).sort("id")["compared"].to_list() == [3.0, 3.0, 3.0, 3.0]
    db.close()


def test_rmsd_needs_the_other_models_on_disk(setup):  # noqa: F811
    one = [(REFERENCE, {"A": range(1, 21)})]
    db, root = database(setup, {"1abc": (one, 0.0), "2abc": (one, 0.0)}, {"1abc": "Spike", "2abc": "Spike"})
    (root / "q/Spike/2abc/2abc.cif").unlink()
    db.update(search=False, validate=True, steps=["rmsd"], readme=False, entries=["1abc"])
    assert db.store.validations("1abc")["rmsd"]["result"]["unavailable"] == 1
    assert db.rmsd().height == 0
    db.close()


def fasta_match(tmp_path, monkeypatch, hits):
    fasta = tmp_path / "ref.fasta"
    fasta.write_text(f">sp|P1|SPIKE Spike OS=Virus\n{REFERENCE}\n>sp|P2|SPIKE2 Spike OS=Virus\n{'W' * 20}\n"
                     f">sp|P3|NUC Nucleoprotein OS=Virus\n{'K' * 30}\n")
    monkeypatch.setattr(FastaMatch, "_search", lambda self, sequence, ids: set(hits.get(sequence, ())) & set(ids))
    return FastaMatch([fasta])


def test_fasta_match_keeps_the_sequences_that_matched(tmp_path, monkeypatch):
    match = fasta_match(tmp_path, monkeypatch, {REFERENCE: {"1abc_1"}})
    rcsb = FakeRcsb()
    rcsb.entity_data = {"1abc_1": dict(polymer_type="Protein", sequence=MUTANT)}
    context = Context(FakeCache(), rcsb)
    assert match.compute([{"id": "1abc_1", "entry_id": "1abc"}], context) == {"1abc_1": "Spike"}
    found = match.reference_sequences([{"id": "1abc_1", "value": "Spike"}], context)
    assert found == {"1abc_1": [{"name": "Spike", "sequence": REFERENCE, "start": 1, "id": "P1", "source": "ref",
                                 "url": None}]}  # "P1" is no real accession, so no link
    # Without a cached search (named before, or by its neighbours): every sequence of the name.
    fresh = Context(FakeCache(), rcsb)
    assert len(match.reference_sequences([{"id": "1abc_1", "value": "Spike"}], fresh)["1abc_1"]) == 2


def test_uniprot_match_gives_the_mature_product_in_uniprot_numbering(fake_uniprot):  # noqa: F811
    rcsb = FakeRcsb()
    rcsb.alignments = {"a_1": [{"accession": "P1", "start": 67, "end": 138}],
                       "c_1": [{"accession": "Q1", "start": 19, "end": 95}]}
    rcsb.entity_data = {"a_1": dict(polymer_type="Protein"), "c_1": dict(polymer_type="Protein")}
    context = Context(FakeCache(), rcsb)
    UniProtMatch().compute([dict(id=i, entry_id=i[0]) for i in rcsb.entity_data], context)
    rcsb.alignments = {}  # cached by compute, so not asked again
    found = UniProtMatch().reference_sequences([{"id": "a_1", "value": ["nsp2"]}, {"id": "c_1", "value": []}],
                                               context)
    polyprotein, receptor = (r.sequence for r in uniprot_entries())
    assert found == {"a_1": [{"name": "nsp2", "sequence": polyprotein[66:138], "start": 67, "id": "P1",
                              "source": "UniProt, residues 67-138", "url": "https://www.uniprot.org/uniprotkb/P1"}],
                     "c_1": [{"name": "Receptor", "sequence": receptor, "start": 1, "id": "Q1", "source": "UniProt",
                              "url": "https://www.uniprot.org/uniprotkb/Q1"}]}


def test_sequence_step_finds_mutations_and_unmodelled_residues(setup, tmp_path, monkeypatch):  # noqa: F811
    from tfvp.database.readme import Readme
    from tfvp.validate.steps import STEPS

    match = fasta_match(tmp_path, monkeypatch, {REFERENCE: {"1abc_1"}})
    models = {"1abc": ([(MUTANT, {"A": range(3, 18), "B": range(1, 21)})], 0.0)}
    db, root = database(setup, models, {"1abc": "Spike"}, layout="{query}/{entry}", protein=match)
    db.update(search=False, validate=True, steps=["sequence"], readme=False)
    result = db.store.validations("1abc")["sequence"]["result"]
    entity = result["entities"][0]
    assert entity["reference"] == "Spike" and entity["mutations"] == ["F5Y"] and entity["identity"] == 95.0
    assert entity["unmodelled"] == {"A": "1-2, 18-20", "B": ""}
    assert result["unmodelled"] == pytest.approx(100 * 5 / 40)
    metrics = db.metrics(["sequence.identity", "sequence.mutations", "sequence.unmodelled"])
    assert metrics.row(0) == ("1abc", 95.0, 1.0, 12.5)
    report = (root / "q/1abc/validation/sequence_alignment.txt").read_text()
    assert "Mutations (reference numbering): F5Y" in report and "Unmodelled: 1-2, 18-20 (5 of 20 residues)" in report
    Readme(STEPS, check_links=False).write(db, db._entries(["1abc"])[0])
    readme = (root / "q/1abc/README.md").read_text()
    assert "## Sequence" in readme and "| 1 | A, B | Spike | 95.0 % | F5Y | A: 1-2, 18-20 |" in readme
    db.close()


def test_weekly_reports_list_new_and_revised_entries_per_week(setup, tmp_path):  # noqa: F811
    make, rcsb, _, _ = setup
    rcsb.add("1abc", "2026-01-07", description="Spike")
    db = make(attributes={"protein": RcsbAttribute(DESCRIPTION)})
    db.update("beginning", "2026-01-10")
    rcsb.add("1abc", "2026-01-07", revision="2026-01-14", version="1.1", description="Spike")
    rcsb.add("2abc", "2026-01-14", description="Nucleoprotein")
    rcsb.add("3abc", "2026-01-14", description="Spike")
    db.update("2026-01-10", "2026-01-20")

    table = db.report("2026-01-01", "2026-01-20")
    assert table.select("week", "entry", "change", "version").rows() == [
        (*_d("2026-01-07"), "1abc", "new", "1.1"), (*_d("2026-01-14"), "1abc", "revised", "1.1"),
        (*_d("2026-01-14"), "2abc", "new", "1.0"), (*_d("2026-01-14"), "3abc", "new", "1.0")]
    assert db.report(end="2026-01-20")["entry"].to_list() == ["1abc", "2abc", "3abc"]  # the latest week
    assert db.report(end="2026-01-13")["entry"].to_list() == ["1abc"]  # the week of 2026-01-07
    assert db.report(end="2026-01-06").height == 0

    written = db.write_reports(tmp_path / "reports", "2026-01-01", "2026-01-20")
    assert [p.name for p in written] == ["2025-12-31_update_report.txt", "2026-01-07_update_report.txt",
                                         "2026-01-14_update_report.txt", "latest_update_report.txt"]
    assert (tmp_path / "reports/2026-01-14_update_report.txt").read_text() == (
        "2026-01-14 weekly report\n\nq:\n##### 1 revised structures #####\n1abc\n\n"
        "##### 2 new structures #####\n2abc, 3abc\n\n##### new structures by protein #####\n"
        "Nucleoprotein\n>2abc\nSpike\n>3abc\n")
    assert written[-1].read_text().startswith("2026-01-01 until 2026-01-20 report")
    db.write_reports(tmp_path / "reports", "2026-01-01", "2026-01-20")  # rewritten, not appended to
    assert (tmp_path / "reports/2026-01-14_update_report.txt").read_text().count("weekly report") == 1
    with pytest.raises(ValueError, match="Unknown attribute"):
        db.report(by="organism")
    db.close()


def _d(text):
    from datetime import date

    return (date.fromisoformat(text),)


GLYCOPROTEIN = "MKNVTLLAGSNPSDEQRKWY"  # sequon N3 (NVTL); N11 is followed by P, so not a sequon


def test_protein_folders_describe_references_glycans_and_structures(setup, tmp_path, monkeypatch):  # noqa: F811
    (tmp_path / "VirusA.fasta").write_text(f">AA_000001.1 (prot)\n{GLYCOPROTEIN}\n")
    (tmp_path / "VirusB.fasta").write_text(f">AA_000002.1 (prot)\n{GLYCOPROTEIN[:-1]}F\n")
    hits = {GLYCOPROTEIN: {"1abc_1", "2abc_1"}, GLYCOPROTEIN[:-1] + "F": {"3abc_1"}}
    monkeypatch.setattr(FastaMatch, "_search", lambda self, sequence, ids: set(hits.get(sequence, ())) & set(ids))
    match = FastaMatch([tmp_path / "VirusA.fasta", tmp_path / "VirusB.fasta"])
    chain = [(GLYCOPROTEIN, {"A": range(1, 21)})]
    models = {"1abc": (chain, 0.0, [("A", 3)]), "2abc": (chain, 0.0), "3abc": (chain, 0.0, [("A", 3)])}
    db, root = database(setup, models, {e: "x" for e in models}, layout="pdb/{protein}/{query}/{entry}", protein=match)
    db.update(search=False, validate=True, steps=["sequence"], readme=False)
    assert db.store.validations("1abc")["sequence"]["result"]["entities"][0]["glycans"] == [3]

    assert db.write_protein_folders() == [root / "pdb/prot/README.md"]
    fasta = (root / "pdb/prot/sequence_info.fasta").read_text()
    assert fasta.startswith(">AA_000001.1 prot [VirusA]\nMKNVTLLAGSNPSDEQRKWY\n>AA_000002.1 prot [VirusB]")
    csv = (root / "pdb/prot/glycosylation.csv").read_text().splitlines()
    assert csv[1:] == ["prot,AA_000001.1,3,N,NVTL,1,2,1abc", "prot,AA_000002.1,3,N,NVTL,1,1,3abc"]
    readme = (root / "pdb/prot/README.md").read_text()
    assert "3 structures (q: 3)." in readme
    assert "| prot | [AA_000001.1](https://www.ncbi.nlm.nih.gov/protein/AA_000001.1) | VirusA | 1-20 | 2 |" in readme
    assert "AA_000001.1 (VirusA) and AA_000002.1 (VirusB): 95.0 % identical" in readme
    assert "| prot | AA_000001.1 | N3 | NVTL | 1 of 2 |" in readme
    assert "**q**: [1abc](q/1abc), [2abc](q/2abc), [3abc](q/3abc)" in readme

    from tfvp.database import readme as entry_readme

    monkeypatch.setattr(entry_readme.Readme, "write", lambda self, db, entry: None)
    assert db.update(search=False, readme="all")["protein_folders"] == 1
    with pytest.raises(ValueError, match="named after 'organism'"):
        db.write_protein_folders(by="organism")
    db.close()
