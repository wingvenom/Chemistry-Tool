import ast
import pathlib
import sys

import pytest
from rdkit import Chem

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engines import calc_engine as ce  # noqa: E402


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


def test_molar_mass():
    assert ce.molar_mass(formula="H2O") == pytest.approx(18.015, abs=0.01)
    assert ce.molar_mass(smiles="CCO") == pytest.approx(ce.molar_mass(formula="C2H6O"))


def test_limiting_reagent_and_yield():
    result = ce.limiting_reagent("H2 + O2 -> H2O", moles={"H2": 4, "O2": 3})
    assert result.limiting == ("H2",)
    assert result.products["H2O"].moles == pytest.approx(4)
    assert result.leftover["O2"].moles == pytest.approx(1)
    assert ce.percent_yield(3.0, 4.0) == 75


def test_solutions():
    assert ce.solve_dilution(c1=10, c2=1, v2=0.5)["v1"] == pytest.approx(0.05)
    with pytest.raises(ValueError):
        ce.solve_dilution(c1=1, v1=1)
    with pytest.raises(ValueError):
        ce.solve_dilution(c1=1, v1=2, v2=1)
    assert ce.mass_for_solution(0.5, 0.25, 58.44) == pytest.approx(7.305)
    buffer = ce.buffer_prep(4.76, 4.76, 0.1, 1.0, 60.05, 82.03)
    assert buffer.acid.moles == pytest.approx(0.05) == buffer.base.moles


def test_serial_dilution():
    steps = ce.serial_dilution(1.0, 10, 3, 1.0)
    assert [s.concentration for s in steps] == pytest.approx([0.1, 0.01, 0.001])
    assert (steps[0].transfer, steps[0].diluent) == pytest.approx((0.1, 0.9))


def test_ideal_gas():
    assert ce.ideal_gas(p=1, n=1, t=273.15)["v"] == pytest.approx(22.414, abs=0.001)


@pytest.mark.parametrize("formula, dou", [("C6H6", 4), ("C2H6O", 0), ("C5H5N", 4),
                                          ("C2H3ClO", 1), ("NH4+", 0), ("C2H3O2-", 1)])
def test_dou(formula, dou):
    assert ce.degree_of_unsaturation(formula) == dou


def test_dou_mol_and_errors():
    assert ce.degree_of_unsaturation(Chem.MolFromSmiles("c1ccccc1.CCO")) == 4
    with pytest.raises(ValueError):
        ce.degree_of_unsaturation("NaCl")


def test_engines_never_import_tkinter():
    for path in (ROOT / "engines").glob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else \
                [node.module or ""] if isinstance(node, ast.ImportFrom) else []
            assert not any(n.startswith("tkinter") for n in names), path.name


def test_equilibria_and_thermo():
    table = ce.ice_table("H2(g) + I2(g) -> HI(g)", {"H2": 1, "I2": 1}, 49)
    assert table["HI(g)"][2] == pytest.approx(14 / 9)
    assert ce.molar_solubility(4e-12, 1, 2) == pytest.approx(1e-4)
    assert ce.gibbs(298.15, k=1)["dG_standard"] == pytest.approx(0)
    assert ce.nernst(1.10, 2, 1) == pytest.approx(1.10)
    assert ce.beer_lambert(a=0.5, epsilon=100, path=1)["c"] == pytest.approx(0.005)


def test_kinetics():
    orders, k = ce.rate_law([([0.1, 0.1], 0.002), ([0.2, 0.1], 0.008), ([0.1, 0.2], 0.004)])
    assert orders == [2, 1] and k == pytest.approx(2)
    assert ce.kinetics(1, 0.1, 1.0)["half_life"] == pytest.approx(6.931, abs=0.001)
    ea = ce.arrhenius(1, 300, k2=2, t2=310)["Ea"]
    assert ce.arrhenius(1, 300, t2=310, ea=ea)["k2"] == pytest.approx(2)


def test_stoichiometry_and_bonds():
    assert ce.stoichiometry("H2 + O2 -> H2O", "O2", 1, "mol")["H2O"].moles == 2
    assert ce.bond_polarity("H", "Cl")[1] == "polar covalent"
    assert ce.dipole_estimate("O=C=O") < 0.1 < ce.dipole_estimate("O")


def test_equation_forms():
    assert ce.salt_ions("CaF2") == ("Ca^2+", 1, "F-", 2)
    rate = ce.rate_solve("rate", 2, 1, k=2, a=0.1, b=0.2)
    assert ce.rate_solve("a", 2, 1, rate=rate, k=2, b=0.2) == pytest.approx(0.1)
    k = ce.arrhenius_solve("k", a=1e13, ea=75, t=300)
    assert ce.arrhenius_solve("t", k=k, a=1e13, ea=75) == pytest.approx(300)
    ea, a, _ = ce.arrhenius_fit([(300, k), (320, ce.arrhenius_solve("k", a=1e13, ea=75, t=320))])
    assert (ea, a) == pytest.approx((75, 1e13))


def test_relations():
    at = ce.integrated_rate(2, a0=1, k=0.5, t=2)
    assert at == pytest.approx(0.5)
    assert ce.integrated_rate(2, a0=1, at=at, t=2) == pytest.approx(0.5)
    assert ce.solve_power({"q": None, "m": 100, "dt": -5}, {"q": 1, "m": -1, "dt": -1}) == -500
    p = ce.van_der_waals("CO2", 1, 300, v=1)
    assert ce.van_der_waals("CO2", 1, 300, p=p) == pytest.approx(1)
    assert ce.michaelis(vmax=10, km=2, s=2) == 5
    assert ce.lineweaver_burk([(2, 5), (4, 20 / 3)])[:2] == pytest.approx((10, 2))
