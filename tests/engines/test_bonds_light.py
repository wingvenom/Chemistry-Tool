"""Bonds, and Light and lab: unsaturation, polarity, dipoles, Beer-Lambert, optical rotation."""
import pytest
from rdkit import Chem

from engines import calc_engine as ce


# ---------- bonds ----------
@pytest.mark.parametrize("formula, dou", [("C6H6", 4), ("C2H6O", 0), ("C5H5N", 4),
                                          ("C2H3ClO", 1), ("NH4+", 0), ("C2H3O2-", 1)])
def test_dou(formula, dou):
    assert ce.degree_of_unsaturation(formula) == dou


def test_dou_mol_and_errors():
    assert ce.degree_of_unsaturation(Chem.MolFromSmiles("c1ccccc1.CCO")) == 4
    with pytest.raises(ValueError):
        ce.degree_of_unsaturation("NaCl")


def test_polarity_and_dipole():
    assert ce.bond_polarity("H", "Cl")[1] == "polar covalent"
    assert ce.dipole_estimate("O=C=O") < 0.1 < ce.dipole_estimate("O")


def test_bonds():
    """Classification, dipole direction and the re-exported DoU."""
    magnitude, negative = ce.bond_dipole("H", "Cl", 127)
    assert negative == "Cl" and 0.5 < magnitude < 2
    assert ce.bond_dipole("C", "C", 154) == (0.0, None)
    assert {b[3] for b in ce.molecule_bond_polarities("O")} == {"polar covalent"}
    assert ce.degree_of_unsaturation("C6H6") == 4


# ---------- light and lab ----------
def test_beer_lambert():
    assert ce.beer_lambert(a=0.5, epsilon=100, path=1)["c"] == pytest.approx(0.005)
    assert ce.beer_lambert(epsilon=100, path=1, c=0.005)["A"] == pytest.approx(0.5)


def test_rotation_and_ee():
    assert ce.enantiomeric_excess(6.76, 13.52) == (50, 75)
    assert ce.enantiomeric_excess(-6.76, 13.52) == (-50, 75)
    with pytest.raises(ValueError, match="more than the pure"):
        ce.enantiomeric_excess(20, 13.52)
    raw = {"obs": ("-1.352", "°"), "l": ("10.00", "cm"), "c": ("0.1000", "g/mL"), "sr": ("", "°")}
    assert ce.solve_formula("rotation", "sr", raw).rounded == "-13.52"


# ---------- bad input ----------
@pytest.mark.parametrize("call", [
    lambda: ce.beer_lambert(a=1, epsilon=0, path=1),
    lambda: ce.bond_dipole("H", "Cl", 0),
])
def test_edge_cases_raise_value_error(call):
    """Every bad input gives ValueError, never ZeroDivisionError."""
    with pytest.raises(ValueError):
        call()
