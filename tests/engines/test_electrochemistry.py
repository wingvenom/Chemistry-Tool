"""Electrochemistry: oxidation numbers, redox balancing, cells, Nernst and electrolysis."""
import re
from collections import Counter
from fractions import Fraction

import pytest

from engines import calc_engine as ce
from engines import redox
from engines.mol_props import parse_formula


def numbers(formula):
    return {(r.element, r.where): r.value for r in redox.oxidation_numbers(formula)}


def value(formula, element):
    found = [r.value for r in redox.oxidation_numbers(formula) if r.element == element]
    assert len(found) == 1, found
    return found[0]


def is_balanced(text):
    total = Counter()
    for side, sign in zip(text.split(" -> "), (1, -1)):
        for term in side.split(" + "):
            number, species = re.fullmatch(r"(?:(\d+) )?(\S+)", term).groups()
            counts, charge = parse_formula(species)
            for key, n in (*counts.items(), ("charge", charge)):
                total[key] += sign * n * int(number or 1)
    return not any(total.values())


@pytest.mark.parametrize("formula, element, expected", [
    ("H2O2", "O", -1), ("KO2", "O", "-1/2"), ("OF2", "O", 2), ("LiAlH4", "H", -1), ("Cr2O7^2-", "Cr", 6),
    ("Fe3O4", "Fe", "8/3"), ("O2F2", "O", 1), ("BaO2", "O", -1), ("ZnO2", "O", -1), ("NaH", "H", -1), ("NaBH4", "B", 3),
    ("PbO2", "Pb", 4), ("FeS2", "S", -1), ("CuSO4·5H2O", "Cu", 2), ("K3[Fe(CN)6]", "Fe", 3), ("[Co(NH3)6]Cl3", "Co", 3),
    ("Ni(CO)4", "Ni", 0), ("Fe2(SO4)3", "Fe", 3), ("(NH4)2Cr2O7", "N", -3), ("SCN^-", "S", -2), ("S8", "S", 0),
    ("KMnO4", "Mn", 7), ("C6H12O6", "C", 0), ("CHCl3", "C", 2), ("POCl3", "P", 5), ("Hg2Cl2", "Hg", 1), ("K2S2O8", "S", 6),
    ("S4O6^2-", "S", "5/2"), ("NaN3", "N", "-1/3"), ("Fe^3+", "Fe", 3)])
def test_oxidation_number(formula, element, expected):
    assert value(formula, element) == Fraction(expected)


def test_averages_are_labelled():
    def average(formula, element):
        return next(r.average for r in redox.oxidation_numbers(formula) if r.element == element)
    assert average("Fe3O4", "Fe") and average("S2O3^2-", "S") and average("CH3COOH", "C") and average("N2O", "N")
    assert not average("Cr2O7^2-", "Cr") and not average("CO2", "C")
    assert "(average)" in redox.oxidation_numbers("Fe3O4")[0].text


def test_same_element_twice():
    found = numbers("NH4NO3")
    assert found[("N", "NH4^+")] == -3 and found[("N", "NO3^-")] == 5


@pytest.mark.parametrize("formula", ["CuFeS2", "FeTiO3", "C2H5NO2", "NCl3", "Fe3C", "NH3BH3"])
def test_says_when_the_formula_does_not_settle_it(formula):
    rows = redox.oxidation_numbers(formula)
    assert any(r.value is None and "not settled" in r.text and r.rule for r in rows)


@pytest.mark.parametrize("formula", ["NaCl2", "SO4", "Na^3+", "CH5", "NH4", "e-", "Xx2"])
def test_impossible_formulas_are_refused(formula):
    with pytest.raises(ValueError) as caught:
        redox.oxidation_numbers(formula)
    assert str(caught.value)


@pytest.mark.parametrize("formula", "H2O2 Fe3O4 NH4NO3 K4Fe(CN)6 CuSO4·5H2O (NH4)2S2O8 CrO5 KAl(SO4)2·12H2O Cu(NH3)4^2+ S2O8^2-".split())
def test_numbers_add_up_to_the_charge(formula):
    counts, charge = parse_formula(formula)
    rows = redox.oxidation_numbers(formula)
    assert sum(r.value * r.atoms for r in rows) == charge
    assert sum((Counter({r.element: r.atoms}) for r in rows), Counter()) == Counter(counts)


def test_permanganate_and_iron():
    r = redox.analyze("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "acid")
    assert r.balanced == "MnO4^- + 8 H+ + 5 Fe^2+ -> Mn^2+ + 4 H2O + 5 Fe^3+" and r.electrons == 5
    assert r.oxidizing_agents == ("MnO4^-",) and r.reducing_agents == ("Fe^2+",)
    assert r.oxidation.text == "Fe^2+ -> Fe^3+ + e-"
    assert r.reduction.text == "MnO4^- + 8 H+ + 5 e- -> Mn^2+ + 4 H2O"
    assert round(float(r.e_cell[2]), 2) == 0.74


REACTIONS = [  # equation, medium, electrons, kind
    ("Cr2O7^2- + C2H5OH -> Cr^3+ + CH3COOH", "acid", 12, ""), ("MnO4^- + CN- -> MnO2 + OCN-", "base", 6, ""),
    ("Cl2 -> Cl- + ClO-", "base", 1, "disproportionation"), ("Cl2 -> Cl- + ClO3^-", "base", 5, "disproportionation"),
    ("MnO4^- + H2O2 -> Mn^2+ + O2", "acid", 10, ""), ("IO3^- + I- -> I2", "acid", 5, "comproportionation"),
    ("Al + NO3^- -> Al(OH)4^- + NH3", "base", 24, ""), ("KMnO4 + FeSO4 -> MnSO4 + Fe2(SO4)3", "acid", 5, ""),
    ("MnO4^- + H2O2 + H+ -> Mn^2+ + O2 + H2O", "", 10, ""), ("H2O2 -> H2O + O2", "", 2, "disproportionation"),
    ("Cu + HNO3 -> Cu(NO3)2 + NO + H2O", "", 6, ""), ("KMnO4 + HCl -> KCl + MnCl2 + Cl2 + H2O", "", 10, ""),
    ("Na + H2O -> NaOH + H2", "", 2, ""), ("NaH + H2O -> NaOH + H2", "", 1, "comproportionation"),
    ("FeS2 + O2 -> Fe2O3 + SO2", "", 44, ""), ("KClO3 -> KCl + O2", "", 12, ""), ("C6H12O6 + O2 -> CO2 + H2O", "", 24, ""),
    ("Pb + PbO2 + H2SO4 -> PbSO4 + H2O", "", 2, "comproportionation"), ("S2O8^2- + I- -> SO4^2- + I2", "", 2, ""),
    ("O3 + I- -> I2 + O2", "base", 2, ""), ("Ag + CN- + O2 -> Ag(CN)2^-", "base", 4, "")]


@pytest.mark.parametrize("equation, medium, electrons, kind", REACTIONS, ids=[r[0] for r in REACTIONS])
def test_reactions(equation, medium, electrons, kind):
    r = redox.analyze(equation, medium)
    assert r.redox and is_balanced(r.balanced) and r.electrons == electrons and r.kind == kind
    for half in (r.oxidation, r.reduction):
        assert is_balanced(half.text)
    assert r.oxidation.electrons < 0 < r.reduction.electrons


def test_base_has_no_acid():
    r = redox.analyze("MnO4^- + I- -> MnO2 + I2", "base")
    assert "H+" not in r.balanced and "OH-" in r.balanced


@pytest.mark.parametrize("equation", [
    "AgNO3 + NaCl -> AgCl + NaNO3", "HCl + NaOH -> NaCl + H2O", "K2Cr2O7 + KOH -> K2CrO4 + H2O", "CaCO3 -> CaO + CO2",
    "CH3COOH + C2H5OH -> CH3COOC2H5 + H2O", "I2 + I- -> I3^-"])
def test_not_redox(equation):
    r = redox.analyze(equation)
    assert not r.redox and is_balanced(r.balanced)


@pytest.mark.parametrize("equation, words", [
    ("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "In acid or In base"), ("Cu^2+ + 2 e- -> Cu", "already a half-reaction"),
    ("Cu + HNO3 -> Cu(NO3)2 + NO + NO2 + H2O", "No unique balance")])
def test_clear_problems(equation, words):
    with pytest.raises(ValueError, match=words):
        redox.analyze(equation)
    with pytest.raises(ValueError, match="nothing is oxidized"):
        redox.analyze("MnO4^- -> Mn^2+", "acid")


COPPER, ZINC = "Cu^2+ + 2 e- -> Cu", "Zn^2+ + 2 e- -> Zn"


def test_every_table_row_balances():
    assert len({p.text for p in redox.POTENTIALS}) == len(redox.POTENTIALS) >= 70 and "OpenStax" in redox.SOURCE
    for p in redox.POTENTIALS:
        assert is_balanced(p.text) and p.half.electrons > 0, p.text


def test_zinc_copper_either_way_round():
    for pair in ((ZINC, COPPER), (COPPER, ZINC)):
        c = redox.cell(*map(redox.find, pair))
        assert (c.e_cell, c.n, c.verdict) == ("1.10", 2, "spontaneous")
        assert c.cathode.text == COPPER and c.anode.text == ZINC and is_balanced(c.overall)
    forced = redox.cell(redox.find(ZINC), redox.find(COPPER), 1)
    assert forced.e_cell == "-1.10" and forced.verdict == "nonspontaneous"


def test_potentials_are_not_multiplied():
    c = redox.cell(redox.find("Ag+ + e- -> Ag"), redox.find("Al^3+ + 3 e- -> Al"))
    assert c.n == 3 and float(c.e_cell) == pytest.approx(0.7996 + 1.662, abs=1e-3)


def test_all_pairs_balance():
    for a in redox.POTENTIALS[::3]:
        for b in redox.POTENTIALS[1::4]:
            if a is not b:
                c = redox.cell(a, b)
                assert is_balanced(c.overall) and float(c.e_cell) >= 0 and c.n > 0


def test_cell_problems_and_search():
    with pytest.raises(ValueError, match="different"):
        redox.cell(redox.find(ZINC), redox.find(ZINC))
    assert {p.couple for p in redox.search("Cu²⁺")} == {"Cu^2+ / Cu", "Cu^2+ / Cu+"} == {p.couple for p in redox.search("cu2+")}
    assert [p.couple for p in redox.search("Co")] == ["Co^2+ / Co"] == [p.couple for p in redox.search("cobalt")]
    assert redox.search("") == list(redox.POTENTIALS) and not redox.search("zzz")


def test_copper_plating():
    raw = {"i": ("2.00", "A"), "t": ("1", "h"), "mm": ("63.546", "g/mol"), "n": ("2", ""), "m": ("", "g")}
    assert ce.solve_formula("faraday_mass", "m", raw).rounded == "2.37"
    back = {**raw, "m": ("2.371", "g"), "n": ("", "")}
    assert ce.solve_formula("faraday_mass", "n", back).value == pytest.approx(2, abs=1e-3)


def test_gas_volume_matches_the_ideal_gas_law():
    raw = {"i": ("2.00", "A"), "t": ("1", "h"), "tk": ("25.0", "°C"), "n": ("2", ""), "p": ("1.00", "atm"), "v": ("", "L")}
    expected = ce.ideal_gas(p=1, n=2 * 3600 / (2 * ce.FARADAY), t=298.15)["v"]
    assert ce.solve_formula("faraday_gas", "v", raw).value == pytest.approx(expected)


# ---------- Nernst ----------
def test_nernst():
    assert ce.nernst(1.10, 2, 1) == pytest.approx(1.10)
    assert ce.nernst(1.10, 2, 10) == pytest.approx(1.0704, abs=1e-4)


@pytest.mark.parametrize("call", [
    lambda: ce.nernst(1, 0, 1),                       # would divide by zero
    lambda: ce.nernst(1, 2, 0),                       # log of zero
])
def test_edge_cases_raise_value_error(call):
    """Every bad input gives ValueError, never ZeroDivisionError."""
    with pytest.raises(ValueError):
        call()
