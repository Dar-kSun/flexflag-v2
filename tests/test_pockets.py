"""Pocket discovery: the grid scan, and what it does and does not recover.

Offline: the geometric detector is pure geometry on a committed structure, and the
ligand search is exercised with a stubbed RCSB query.
"""

from pathlib import Path

import numpy as np
import pytest

from flexflag.batch import _pocket_from_file_ligand
from flexflag.config import DETECT_MAX_RESIDUES
from flexflag.pockets import NoPocket, Pocket, _shift, detect, geometric_pocket

FIX = Path(__file__).parent / "fixtures"
AKE = FIX / "1ake_A.cif"  # adenylate kinase with Ap5A
TRYPSIN = FIX / "3ptb_A.cif"  # trypsin with benzamidine


# ------------------------------------------------------------------ the grid helper


def test_shift_moves_the_array_and_zero_fills():
    a = np.arange(8, dtype=np.int16).reshape(2, 2, 2)
    out = _shift(a, (1, 0, 0))
    assert out[0].tolist() == a[1].tolist()  # out[x] == a[x + 1]
    assert out[1].tolist() == [[0, 0], [0, 0]]  # nothing to pull in from outside


def test_shift_the_other_way_round():
    a = np.arange(8, dtype=np.int16).reshape(2, 2, 2)
    out = _shift(a, (-1, 0, 0))
    assert out[1].tolist() == a[0].tolist()
    assert out[0].tolist() == [[0, 0], [0, 0]]


@pytest.mark.parametrize("step", [(2, 0, 0), (9, 0, 0), (0, -5, 0), (3, 3, 3), (-9, 9, -9)])
def test_a_shift_clean_out_of_the_box_is_all_zeros_not_a_crash(step):
    # This is the arithmetic that has to survive a shift longer than the axis.
    a = np.ones((2, 2, 2), dtype=bool)
    assert not _shift(a, step).any()


def test_shift_of_nothing_is_the_array_itself():
    a = np.random.default_rng(0).integers(0, 5, (3, 4, 5))
    assert (_shift(a, (0, 0, 0)) == a).all()


# ---------------------------------------------------------- the geometric detector


def test_the_detector_returns_sorted_residue_numbers_within_the_cap():
    residues = geometric_pocket(AKE)
    assert residues == sorted(residues)
    assert len(set(residues)) == len(residues)
    assert 3 <= len(residues) <= DETECT_MAX_RESIDUES
    assert all(isinstance(n, int) for n in residues)


def test_the_detector_uses_the_structures_own_numbering():
    from flexflag.labels import protein_residues, read_model

    numbers = {r.seqid.num for r in protein_residues(read_model(AKE)[0])}
    assert set(geometric_pocket(AKE)) <= numbers


def test_cavities_are_ranked_and_distinct():
    first, second = geometric_pocket(AKE, rank=0), geometric_pocket(AKE, rank=1)
    assert first != second


def test_asking_past_the_last_cavity_is_a_clean_refusal():
    with pytest.raises(NoPocket, match="cavities found"):
        geometric_pocket(AKE, rank=500)


def coverage(detected: list[int], true: list[int]) -> float:
    return len(set(detected) & set(true)) / len(set(true))


def test_the_largest_cavity_is_not_reliably_the_ligand_pocket():
    """The honest limitation, pinned so it cannot be quietly forgotten.

    On trypsin the biggest buried cavity is not where benzamidine binds -- the second
    one is. This is why a pocket found this way is labelled unvalidated in every row,
    and why `auto` mode prefers a real ligand-bound structure when one exists.
    """
    true, _ = _pocket_from_file_ligand(TRYPSIN)
    assert coverage(geometric_pocket(TRYPSIN, rank=0), true) < 0.5
    assert coverage(geometric_pocket(TRYPSIN, rank=1), true) > 0.8


def test_the_largest_cavity_does_overlap_the_pocket_on_adenylate_kinase():
    true, _ = _pocket_from_file_ligand(AKE)
    assert coverage(geometric_pocket(AKE, rank=0), true) > 0.4


def test_a_structure_with_no_residues_is_a_clean_refusal(tmp_path):
    empty = tmp_path / "empty.pdb"
    empty.write_text("END\n", encoding="utf-8")
    with pytest.raises((NoPocket, ValueError)):
        geometric_pocket(empty)


# --------------------------------------------------------------------- provenance


def test_pocket_mode_none_declines_rather_than_guessing():
    with pytest.raises(NoPocket, match="no pocket supplied"):
        detect("P69441", mode="none")


def test_an_unknown_pocket_mode_is_rejected():
    with pytest.raises(ValueError, match="pocket mode must be one of"):
        detect("P69441", mode="sideways")


def test_the_ligand_search_carries_the_entry_it_borrowed_from(monkeypatch):
    import flexflag.check as check_mod
    import flexflag.data.rcsb as rcsb
    from flexflag.pockets import pocket_from_ligand_search

    monkeypatch.setattr(rcsb, "entries_for_uniprot", lambda u, with_ligand=True: ["1abc"])
    monkeypatch.setattr(
        check_mod, "pocket_from_pdb", lambda u, pdb: ([4, 5, 6], "LIG in 1abc chain A")
    )
    pocket = pocket_from_ligand_search("P69441")
    assert pocket.residues == [4, 5, 6]
    assert pocket.detected is True
    assert "1abc" in pocket.provenance
    assert pocket.provenance.startswith("detected:")


def test_no_ligand_bound_entry_is_a_clean_refusal(monkeypatch):
    import flexflag.data.rcsb as rcsb
    from flexflag.pockets import pocket_from_ligand_search

    monkeypatch.setattr(rcsb, "entries_for_uniprot", lambda u, with_ligand=True: [])
    with pytest.raises(NoPocket, match="no ligand-bound X-ray structure"):
        pocket_from_ligand_search("P69441")


@pytest.fixture
def no_ligand_anywhere(monkeypatch):
    """A protein the ligand search cannot help with, and a stand-in model."""
    import flexflag.data.alphafold as alphafold
    import flexflag.pockets as pockets

    def fail(uniprot, **kwargs):
        raise NoPocket(f"no ligand-bound X-ray structure of {uniprot} in the PDB")

    monkeypatch.setattr(pockets, "pocket_from_ligand_search", fail)
    monkeypatch.setattr(alphafold, "model_path", lambda u: AKE)


def test_auto_declines_rather_than_guessing_at_the_pocket(no_ligand_anywhere):
    """The geometric scan was measured and does not work, so `auto` must not use it.

    A chance-level pocket dressed as a risk band is worse than no answer, so the
    default declines and the message says what to do instead.
    """
    with pytest.raises(NoPocket) as excinfo:
        detect("P69441", mode="auto")
    message = str(excinfo.value)
    assert "no ligand-bound X-ray structure" in message  # why it could not be done
    assert "Supply the pocket residues" in message  # what to do about it
    assert "--pocket-mode geometric" in message  # the opt-in, named
    assert "0.605" in message and "0.762" in message  # and what it would cost


def test_ligand_mode_declines_for_the_same_reason(no_ligand_anywhere):
    with pytest.raises(NoPocket, match="no ligand-bound X-ray structure"):
        detect("P69441", mode="ligand")


def test_geometric_is_available_on_purpose_and_carries_its_number(no_ligand_anywhere):
    pocket = detect("P69441", mode="geometric")
    assert isinstance(pocket, Pocket)
    assert pocket.detected is True
    assert "geometric" in pocket.provenance
    assert "0.605" in pocket.provenance  # the measurement travels with the row
    assert "treat as a guess" in pocket.provenance


# ----------------------------------------------------- reading pLDDT from a model


def test_a_crystal_structures_b_factors_are_refused_not_scored():
    """The B-factor column means pLDDT only in a predicted model."""
    from flexflag.batch import plddt_from_structure

    with pytest.raises(ValueError, match="does not look like pLDDT"):
        plddt_from_structure(TRYPSIN)


def test_b_factors_in_the_plddt_range_are_still_refused_if_they_vary_in_a_residue(tmp_path):
    """The range alone is not enough: 5btr's B-factors average 75, like a good model.

    A crystallographic B-factor varies between the atoms of one residue; pLDDT is a
    per-residue score, so AlphaFold writes one value across the whole residue. That is
    the test that actually separates them, so a rescaled crystal structure cannot pass.
    """
    import gemmi

    from flexflag.batch import plddt_from_structure

    st = gemmi.read_structure(str(FIX / "5btr_AD.cif"))
    st.setup_entities()
    for chain in st[0]:
        for residue in chain:
            for atom in residue:
                atom.b_iso = min(99.0, atom.b_iso * 0.6)  # squeeze it into pLDDT's range
    rescaled = tmp_path / "rescaled.pdb"
    st.write_pdb(str(rescaled))
    with pytest.raises(ValueError, match="varies within residues"):
        plddt_from_structure(rescaled)


def test_a_predicted_model_is_read(tmp_path):
    import gemmi

    from flexflag.batch import plddt_from_structure

    st = gemmi.read_structure(str(AKE))
    st.setup_entities()
    st.remove_ligands_and_waters()
    for chain in st[0]:
        for i, residue in enumerate(chain):
            for atom in residue:
                atom.b_iso = 80.0 + (i % 15)  # one value per residue, as AlphaFold writes
    model = tmp_path / "model.pdb"
    st.write_pdb(str(model))
    plddt, numbers, description = plddt_from_structure(model)
    assert len(plddt) == len(numbers)
    assert 80.0 <= plddt.mean() <= 95.0
    assert "model.pdb" in description
