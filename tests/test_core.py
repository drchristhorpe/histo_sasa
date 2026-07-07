import pytest
from Bio.PDB.PDBParser import PDBParser

from histo_sasa.core import BsaCalculator, StructureError
from histo_sasa.selectors import SelectorError

from pathlib import Path

FIXTURE = Path(__file__).parent / "fixtures" / "8gvi_1_aligned_renumbered.pdb"

# From tests/fixtures/8gvi_1_aligned_annotations.json: TCR alpha (chain A) CDR3.
CDR3_ALPHA_QUERY = "A:105-117"
MHC_HEAVY_TARGET = "H"


def _count_heavy_atoms(chain_id: str, start: int, end: int) -> int:
    structure = PDBParser(QUIET=True).get_structure("fixture", str(FIXTURE))
    model = structure[0]
    chain = model[chain_id]
    count = 0
    for residue in chain:
        if residue.id[0] != " " or not (start <= residue.id[1] <= end):
            continue
        for atom in residue:
            element = (atom.element or "").strip().upper()
            if element == "H":
                continue
            if atom.altloc not in (" ", "A"):
                continue
            count += 1
    return count


def test_bsa_positive_total_for_real_interface():
    calc = BsaCalculator(FIXTURE)
    result = calc.bsa(CDR3_ALPHA_QUERY, MHC_HEAVY_TARGET)
    assert result["total"] > 0
    assert result["query_side"] > 0
    assert result["target_side"] > 0


def test_bsa_total_is_sum_of_sides():
    calc = BsaCalculator(FIXTURE)
    result = calc.bsa(CDR3_ALPHA_QUERY, MHC_HEAVY_TARGET)
    assert result["total"] == pytest.approx(result["query_side"] + result["target_side"], abs=0.01)


def test_bsa_atom_counts_match_independent_count():
    calc = BsaCalculator(FIXTURE)
    result = calc.bsa(CDR3_ALPHA_QUERY, MHC_HEAVY_TARGET)
    assert result["query_atoms"] == _count_heavy_atoms("A", 105, 117)


def test_bsa_residue_breakdown_sums_to_side_totals():
    calc = BsaCalculator(FIXTURE)
    result = calc.bsa(CDR3_ALPHA_QUERY, MHC_HEAVY_TARGET)
    query_sum = sum(r["bsa"] for r in result["residues"] if r["side"] == "query")
    target_sum = sum(r["bsa"] for r in result["residues"] if r["side"] == "target")
    assert query_sum == pytest.approx(result["query_side"], abs=0.1)
    assert target_sum == pytest.approx(result["target_side"], abs=0.1)


def test_bsa_residues_sorted_by_bsa_descending():
    calc = BsaCalculator(FIXTURE)
    result = calc.bsa(CDR3_ALPHA_QUERY, MHC_HEAVY_TARGET)
    values = [r["bsa"] for r in result["residues"]]
    assert values == sorted(values, reverse=True)


def test_bsa_swapping_query_and_target_swaps_sides_not_total():
    calc = BsaCalculator(FIXTURE)
    forward = calc.bsa(CDR3_ALPHA_QUERY, MHC_HEAVY_TARGET)
    backward = calc.bsa(MHC_HEAVY_TARGET, CDR3_ALPHA_QUERY)
    assert forward["query_side"] == pytest.approx(backward["target_side"], abs=0.01)
    assert forward["target_side"] == pytest.approx(backward["query_side"], abs=0.01)
    assert forward["total"] == pytest.approx(backward["total"], abs=0.01)


def test_bsa_overlapping_query_target_raises():
    calc = BsaCalculator(FIXTURE)
    with pytest.raises(StructureError):
        calc.bsa("A:105-117", "A:110-120")


def test_bsa_unknown_chain_raises():
    calc = BsaCalculator(FIXTURE)
    with pytest.raises(StructureError):
        calc.bsa(CDR3_ALPHA_QUERY, "ZZ")


def test_bsa_malformed_selector_raises():
    calc = BsaCalculator(FIXTURE)
    with pytest.raises(SelectorError):
        calc.bsa("A:abc", MHC_HEAVY_TARGET)


def test_bsa_selector_matching_no_atoms_raises():
    calc = BsaCalculator(FIXTURE)
    with pytest.raises(StructureError):
        calc.bsa("A:9000-9010", MHC_HEAVY_TARGET)
