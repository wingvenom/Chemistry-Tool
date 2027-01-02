"""Equations and Stoichiometry: balancing, formulas, composition, net ionic equations, yields."""
import pytest

from engines import calc_engine as ce


# ---------- equations ----------
@pytest.mark.parametrize("given, expected", [
    ("H2 + O2 -> H2O", "2 H2 + O2 -> 2 H2O"),
    ("Ca(OH)2+H3PO4 -> Ca3(PO4)2 + H2O", "3 Ca(OH)2 + 2 H3PO4 -> Ca3(PO4)2 + 6 H2O"),
    ("MnO4^- + Fe^2+ + H+ -> Mn^2+ + Fe^3+ + H2O",
     "MnO4^- + 5 Fe^2+ + 8 H+ -> Mn^2+ + 5 Fe^3+ + 4 H2O"),
    ("CuSO4·5H2O -> CuSO4 + H2O", "CuSO4·5H2O -> CuSO4 + 5 H2O"),
])
def test_balance(given, expected):
    assert ce.balance_equation(given).text == expected


@pytest.mark.parametrize("bad", ["H2 + O2", "H2 -> O2", "Xx -> Xx", "Fe3+ + e- -> Fe",
                                 "C + O2 -> CO + CO2", "Ca(OH2 -> CaO"])
def test_balance_errors(bad):
    with pytest.raises(ValueError):
        ce.balance_equation(bad)


def test_empirical():
    glucose = ce.empirical_formula({"C": 40.0, "H": 6.71, "O": 53.29}, percent=True,
                                   molar_mass_hint=180.16)
    assert (glucose.formula, glucose.molecular_formula) == ("CH2O", "C6H12O6")
    assert ce.empirical_formula({"Fe": 69.94, "O": 30.06}, percent=True).formula == "Fe2O3"


def test_net_ionic():
    silver = ce.net_ionic_equation("AgNO3 + NaCl -> AgCl + NaNO3")
    assert silver.net_ionic == "Ag+ + Cl- -> AgCl"
    assert set(silver.spectators) == {"Na+", "NO3-"}
    assert ce.net_ionic_equation("HCl + NaOH -> NaCl + H2O").net_ionic == "H+ + OH- -> H2O"
    assert ce.net_ionic_equation("KCl + NaNO3 -> KNO3 + NaCl").net_ionic.startswith("No reaction")


def test_percent_composition():
    water = {el: round(p, 2) for el, _, _, p in ce.percent_composition("H2O")}
    assert water == {"H": 11.19, "O": 88.81}
    rows = ce.percent_composition("CuSO4·5H2O")
    assert sum(r[3] for r in rows) == pytest.approx(100)
    back = ce.empirical_formula({el: p for el, _, _, p in ce.percent_composition("C6H12O6")}, percent=True)
    assert back.formula == "CH2O"


# ---------- stoichiometry ----------
def test_molar_mass():
    assert ce.molar_mass(formula="H2O") == pytest.approx(18.015, abs=0.01)
    assert ce.molar_mass(smiles="CCO") == pytest.approx(ce.molar_mass(formula="C2H6O"))


def test_limiting_reagent_and_yield():
    result = ce.limiting_reagent("H2 + O2 -> H2O", moles={"H2": 4, "O2": 3})
    assert result.limiting == ("H2",)
    assert result.products["H2O"].moles == pytest.approx(4)
    assert result.leftover["O2"].moles == pytest.approx(1)
    assert ce.percent_yield(3.0, 4.0) == 75


def test_mole_ratios():
    assert ce.stoichiometry("H2 + O2 -> H2O", "O2", 1, "mol")["H2O"].moles == 2


@pytest.mark.parametrize("call", [
    lambda: ce.stoichiometry("H2 + O2 -> H2O", "O2", 1, "kg"),   # unsupported unit
])
def test_edge_cases_raise_value_error(call):
    """Every bad input gives ValueError, never ZeroDivisionError."""
    with pytest.raises(ValueError):
        call()
