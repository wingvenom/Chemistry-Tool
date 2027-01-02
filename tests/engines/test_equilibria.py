"""Equilibria: ICE tables, Ksp, and solubility with pH or a complex ion."""
import pytest

from engines import aqueous
from engines import calc_engine as ce


# ---------- ICE tables ----------
HI = ("H2(g) + I2(g)", "HI(g)")
START = {"H2(g)": "1", "I2(g)": "1"}


def test_ice_and_solubility_by_hand():
    table = ce.ice_table("H2(g) + I2(g) -> HI(g)", {"H2": 1, "I2": 1}, 49)
    assert table["HI(g)"][2] == pytest.approx(14 / 9)
    assert ce.molar_solubility(4e-12, 1, 2) == pytest.approx(1e-4)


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


def test_ice_columns_follow_the_reaction():
    assert [c.change for c in ce.ice_columns("N2(g) + H2(g)", "NH3(g)")] == ["−x", "−3x", "+2x"]
    assert ce.ice_columns("CaCO3(s)", "CaO(s) + CO2(g)")[0].change == "—"


def test_ice_both_directions():
    forward = ce.ice_problem(*HI, START, {}, "49")
    assert float(forward.equilibrium["HI(g)"]) == pytest.approx(14 / 9, abs=1e-4)
    back = ce.ice_problem(*HI, START, {"HI(g)": "1.5556"})
    assert float(back.k) == pytest.approx(49, rel=1e-2)


def test_ice_errors():
    assert ce.ice_problem(*HI, START, {}).bad == (("K", ""),)
    assert ("I", "H2(g)") in ce.ice_problem(*HI, {"H2(g)": "-1"}, {}, "2").bad
    assert "negative" in ce.ice_problem(*HI, START, {"HI(g)": "5"}).error


def test_ice_uses_the_quadratic_formula():
    nu = {"H2(g)": -1, "I2(g)": -1, "HI(g)": 2}
    a, b, c, roots = ce.ice_quadratic(nu, {"H2(g)": 1, "I2(g)": 1, "HI(g)": 0}, 49)
    assert (a, b, c) == (-45, 98, -49)
    assert min(roots) == pytest.approx(7 / 9)
    assert ce.ice_quadratic({"N2": -1, "H2": -3, "NH3": 2}, {"N2": 1, "H2": 1, "NH3": 0}, 5) is None
    work = ce.ice_problem(*HI, START, {}, "49").work
    assert ("head", "Quadratic formula") in work


def test_very_small_k_is_not_lost_to_rounding():
    table = ce.ice_table("N2O4(g) -> NO2(g)", {"N2O4": 1}, 1e-20)
    assert table["NO2(g)"][2] == pytest.approx(1e-10, rel=1e-6)


# ---------- Ksp ----------
def test_salts_are_read_as_ions():
    assert ce.salt_ions("CaF2") == ("Ca^2+", 1, "F-", 2)


def test_ksp_and_common_ion():
    """A common ion lowers solubility."""
    pure = ce.molar_solubility(1.8e-10, 1, 1)
    assert pure == pytest.approx(1.8e-10 ** 0.5)
    assert ce.molar_solubility(1.8e-10, 1, 1, common_anion=0.1) == pytest.approx(1.8e-9, rel=1e-4)
    assert ce.ksp_from_solubility(pure, 1, 1) == pytest.approx(1.8e-10)


def test_ksp_card_every_direction():
    key = ce.ksp_card("CaF2")
    raw = {"s": ("2e-4", "M"), "cc": ("0.01", "M"), "ca": ("0", "M")}
    ksp = ce.solve_formula(key, "ksp", raw).value
    assert ksp == pytest.approx((0.01 + 2e-4) * (4e-4) ** 2)
    raw["ksp"] = (repr(ksp), "")
    for target, expected in (("s", 2e-4), ("cc", 0.01)):
        assert ce.solve_formula(key, target, raw).value == pytest.approx(expected, rel=1e-6)
    assert ce.solve_formula(key, "ca", raw).value == pytest.approx(0, abs=1e-8)


# ---------- solubility with pH or a complex ion ----------
def test_hydroxides_at_a_fixed_ph():
    assert aqueous.hydroxide_solubility("Mg(OH)2", 5.6e-12, 9).value == pytest.approx(0.056)
    assert "All of it dissolves" in aqueous.hydroxide_solubility("Mg(OH)2", 5.6e-12, 4).answer
    assert any("complex ion" in s for s in aqueous.hydroxide_solubility("Al(OH)3", 1e-33, 11).steps)
    with pytest.raises(ValueError, match="weak acid"):
        aqueous.hydroxide_solubility("CaF2", 1e-11, 9)


def test_salts_of_weak_acids():
    found = aqueous.weak_salt_solubility("CaF2", 3.9e-11, 2).value
    h, ka = 1e-2, 6.4e-4
    assert found * (2 * found * ka / (ka + h)) ** 2 == pytest.approx(3.9e-11)
    plain = ce.molar_solubility(3.9e-11, 1, 2)
    assert aqueous.weak_salt_solubility("CaF2", 3.9e-11, 12).value == pytest.approx(plain, rel=1e-3)
    assert aqueous.weak_salt_solubility("AgCl", 1.8e-10, 1).value == pytest.approx(1.8e-10 ** 0.5)
    with pytest.raises(ValueError, match="Type the pKa"):
        aqueous.weak_salt_solubility("BaCrO4", 2e-10, 3)
    assert aqueous.weak_salt_solubility("BaCrO4", 2e-10, 3, "6.5").value > 1e-4


@pytest.mark.parametrize("formula, parts", [("Ca3(PO4)2", ("Ca^2+", 3, "PO4^3-", 2)), ("Ag2CO3", ("Ag^+", 2, "CO3^2-", 1)),
                                            ("Hg2Cl2", ("Hg2^2+", 1, "Cl^-", 2)), ("Fe(OH)3", ("Fe^3+", 1, "OH^-", 3))])
def test_salts_are_split(formula, parts):
    solid = aqueous.read_solid(formula)
    assert (solid.cation, solid.m, solid.negative, solid.n) == parts


def test_complex_ion():
    found = aqueous.complex_solubility("AgCl", 1.8e-10, "NH3", 1.0, 1.7e7, 2)
    assert found.value == pytest.approx(0.050, abs=5e-4)
    assert aqueous.complex_solubility("AgCl", 1.8e-10, "NH3", 1.0).value == found.value  # from the table
    s = aqueous.complex_solubility("Ag2CO3", 8.2e-12, "NH3", 0.5).value
    left = 0.5 - 4 * s
    free = 2 * s / (1 + 1.7e7 * left ** 2)
    assert free ** 2 * s == pytest.approx(8.2e-12, rel=1e-2)
    for ligand, kf, words in (("Cl-", None, "own ion"), ("S2O3^2-", None, "no complex"), ("NH3", 1e7, "both"), ("", None, "Type the ligand")):
        with pytest.raises(ValueError, match=words):
            aqueous.complex_solubility("AgCl", 1.8e-10, ligand, 1.0, kf)
