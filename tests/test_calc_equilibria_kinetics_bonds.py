"""Equilibria, thermodynamics, kinetics and bond helpers, with their edge cases."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import calc_engine as ce  # noqa: E402


def test_ice_converges_including_extreme_k():
    """Normal, very small and very large K all return non-negative concentrations."""
    for k in (1e-30, 49, 1e30):
        table = ce.ice_table("H2(g) + I2(g) -> HI(g)", {"H2": 1, "I2": 1}, k)
        assert all(row[2] >= 0 for row in table.values())


@pytest.mark.parametrize("initial, k", [({}, 1), ({"H2": -1}, 1), ({"H2": 1, "I2": 1}, 0),
                                        ({"H2": 1, "I2": 1}, -5), ({"Xe": 1}, 1)])
def test_ice_rejects_bad_input(initial, k):
    """Zero or negative values and unknown species are errors."""
    with pytest.raises(ValueError):
        ce.ice_table("H2(g) + I2(g) -> HI(g)", initial, k)


def test_ksp_and_common_ion():
    """A common ion lowers solubility."""
    pure = ce.molar_solubility(1.8e-10, 1, 1)
    assert pure == pytest.approx(1.8e-10 ** 0.5)
    assert ce.molar_solubility(1.8e-10, 1, 1, common_anion=0.1) == pytest.approx(1.8e-9, rel=1e-4)
    assert ce.ksp_from_solubility(pure, 1, 1) == pytest.approx(1.8e-10)


def test_thermo_and_solutions():
    """Gibbs, colligative, Nernst and Beer-Lambert values."""
    assert ce.gibbs(300, dh=10, ds=100, q=1)["dG"] == pytest.approx(-20)
    assert ce.colligative(1, i=ce.vant_hoff_factor(2))["freezing_drop"] == pytest.approx(3.72)
    assert ce.osmotic_pressure(0.1, 298) == pytest.approx(2.445, abs=0.001)
    assert ce.nernst(1.10, 2, 10) == pytest.approx(1.0704, abs=1e-4)
    assert ce.beer_lambert(epsilon=100, path=1, c=0.005)["A"] == pytest.approx(0.5)


def test_kinetics():
    """Rate, Arrhenius and half-lives of all three orders."""
    assert ce.rate_solve("rate", 2, 0, k=2, a=0.1, b=1) == pytest.approx(0.02)
    assert ce.arrhenius(1, 300, t2=310, ea=50)["k2"] > 1
    assert [ce.kinetics(n, 0.1, 1)["half_life"] for n in (0, 1, 2)] == pytest.approx([5, 6.9315, 10], abs=1e-4)


def test_bonds():
    """Classification, dipole direction and the re-exported DoU."""
    magnitude, negative = ce.bond_dipole("H", "Cl", 127)
    assert negative == "Cl" and 0.5 < magnitude < 2
    assert ce.bond_dipole("C", "C", 154) == (0.0, None)
    assert {b[3] for b in ce.molecule_bond_polarities("O")} == {"polar covalent"}
    assert ce.degree_of_unsaturation("C6H6") == 4


@pytest.mark.parametrize("call", [
    lambda: ce.nernst(1, 0, 1),                       # would divide by zero
    lambda: ce.nernst(1, 2, 0),                       # log of zero
    lambda: ce.beer_lambert(a=1, epsilon=0, path=1),
    lambda: ce.gibbs(-10, k=1),                       # a Celsius value passed as kelvin
    lambda: ce.kinetics(1, 0, 1),
    lambda: ce.rate_solve("a", 0, 1, rate=1, k=1, b=1),
    lambda: ce.stoichiometry("H2 + O2 -> H2O", "O2", 1, "kg"),   # unsupported unit
    lambda: ce.vant_hoff_factor(2, 1.5),
    lambda: ce.bond_dipole("H", "Cl", 0),
])
def test_edge_cases_raise_value_error(call):
    """Every bad input gives ValueError, never ZeroDivisionError."""
    with pytest.raises(ValueError):
        call()
