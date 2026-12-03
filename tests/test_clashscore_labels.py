"""Probe2 atom labels that cctbx 2025.11 cannot read (needs the validate extra)."""

import pytest

pytest.importorskip("mmtbx")

from tfvp.validate.phenix_replication.clashscore import decode_atom_string  # noqa: E402


def test_protein_labels_read_as_cctbx_reads_them():
    atom = decode_atom_string(" A 622 GLY  C   ")
    assert (atom.chain_id, atom.resseq, atom.resname, atom.name, atom.altloc) == (" A", " 622", "GLY", " C  ", " ")
    atom = decode_atom_string(" A  49 LEU HD11B")
    assert (atom.resname, atom.name, atom.altloc) == ("LEU", "HD11", "B")


def test_one_letter_nucleotide_labels_are_read():
    # Probe2 writes the residue name unpadded: 14 characters for RNA, which cctbx 2025.11 fails on.
    atom = decode_atom_string(" E   9 U  H2* ")
    assert (atom.chain_id, atom.resseq, atom.icode, atom.resname, atom.name, atom.altloc) == \
        (" E", "   9", " ", "  U", " H2*", " ")
    assert decode_atom_string(" E  12 A  O5' ").name == " O5'"


def test_labels_with_long_chain_ids_and_residue_numbers_are_looked_up():
    import iotbx.pdb

    from tfvp.validate.phenix_replication import clashscore

    model = """data_x
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . ILE A 1 1 10106 AAA 0.0 0.0 0.0 1.0 10.0 1
"""
    hierarchy = iotbx.pdb.input(source_info=None, lines=model.splitlines()).construct_hierarchy()
    with clashscore._probe_labels_fixed(hierarchy):
        atom = clashscore.decode_atom_string("AAA10106 ILE  CA  ")
    assert (atom.chain_id, atom.resseq.strip(), atom.resname.strip(), atom.name.strip()) == ("AAA", "10106", "ILE", "CA")
