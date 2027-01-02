"""Heats of formation, bond energies, Hess's law, heating curves and phase diagrams."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import phases, thermo  # noqa: E402
from engines.mol_props import parse_formula  # noqa: E402

C = phases.ZERO_C
METHANE = "CH4(g) + 2 O2(g) -> CO2(g) + 2 H2O(l)"


# ---------- heats of formation ----------
def test_methane_with_the_requested_values():
    own = {"CH4(g)": "-74.8", "CO2(g)": "-393.5", "H2O(l)": "-285.8"}
    for equation in (METHANE, "CH4(g) + O2(g) -> CO2(g) + H2O(l)"):
        found = thermo.formation(equation, "ΔH°", own)
        assert found.answer == "ΔH° = -890.3 kJ" and found.verdict.startswith("exothermic")


def test_the_state_of_water_matters():
    liquid, gas = (thermo.formation(METHANE.replace("(l)", s)).total for s in ("(l)", "(g)"))
    assert gas - liquid == pytest.approx(2 * 44.01)
    unsure = thermo.formation("CH4 + 2 O2 -> CO2 + 2 H2O")
    assert not unsure.answer and next(r.options for r in unsure.rows if r.options) == ("H2O(l)", "H2O(g)")
    assert thermo.with_state("CO2 + 2H2O", "H2O", "H2O(g)") == "CO2 + 2 H2O(g)"


def test_entropy_and_free_energy():
    h, s, g = (thermo.formation("N2(g) + 3 H2(g) -> 2 NH3(g)", q).total for q in ("ΔH°", "ΔS°", "ΔG°"))
    assert (h, s, g) == pytest.approx((-91.8, -198.1, -33.0))
    assert g == pytest.approx(h - 298.15 * s / 1000, abs=0.5)


def test_every_row_of_the_table_agrees_with_itself():
    """ΔG°f = ΔH°f − TΔS°f. This is how the misprinted rows of the book were found."""
    element = {}
    for (formula, _, _), (h, g, s) in thermo.FORMATION.items():
        counts, charge = parse_formula(formula)
        if (h, g, charge) == ("0", "0", 0) and len(counts) == 1:
            (name, n), = counts.items()
            element.setdefault(name, float(s) / n)
    checked = 0
    for key, row in thermo.FORMATION.items():
        counts, charge = parse_formula(key[0])
        if "-" in row or not set(counts) <= set(element):
            continue
        h, g, s = map(float, row)
        formed = s - sum(element[el] * n for el, n in counts.items()) + charge * element["H"]
        assert g == pytest.approx(h - 298.15 * formed / 1000, abs=7), key
        checked += 1
    assert checked > 250


def test_missing_values_can_be_typed():
    unknown = thermo.formation("2 Au(s) + 3 Cl2(g) -> 2 AuCl3(s)")
    assert unknown.missing == ("AuCl3(s) (type a value)",)
    assert thermo.formation("2 Au(s) + 3 Cl2(g) -> 2 AuCl3(s)", "ΔH°", {"AuCl3(s)": "-100"}).total == -200
    for text in ("abc", "1e400", "nan"):
        assert thermo.formation("H2(g) -> 2 H(g)", "ΔH°", {"H(g)": text}).missing == ("H(g) (is not a number)",)


@pytest.mark.parametrize("equation, answer", [
    ("H2(g) + 1/2 O2(g) -> H2O(l)", -285.83), ("C(diamond) -> C(graphite)", -1.89), ("CaCO3 -> CaO + CO2", 179.19),
    ("Ag+(aq) + Cl-(aq) -> AgCl(s)", -65.4), ("Cu²⁺(aq) + Zn(s) → Cu(s) + Zn²⁺(aq)", -218.67), ("H2O(l) -> H2O(g)", 44.01)])
def test_ways_of_writing_an_equation(equation, answer):
    assert thermo.formation(equation).total == pytest.approx(answer)


def test_unreadable_equations():
    for text in ("", "H2 ->", "H2 + O2", "H2 + -> H2O", "Xx -> H2", "H2 -> O2", "0 H2 -> H2", "1/00 H2 -> H2"):
        with pytest.raises(ValueError):
            thermo.formation(text)


# ---------- bond energies ----------
def test_bonds_are_counted():
    broken, formed, balanced, notes = thermo.count_bonds("CH4 + O2", "CO2 + H2O")
    assert broken == {"C-H": 4, "O=O": 2} and formed == {"C=O": 2, "O-H": 4}
    assert balanced == "CH4 + 2 O2 -> CO2 + 2 H2O" and "804" in notes[0]
    found = thermo.bond_energy(broken, formed)
    assert found.total == -682 and "estimate" in found.answer
    assert thermo.bond_energy(broken, formed, {"O=C": "799"}).total == -798
    assert thermo.read_bonds("4 H-C, 2 O=O") == broken


def test_structures_and_problems_with_bonds():
    broken, formed, *_ = thermo.count_bonds("C=C + H2", "CC")
    assert thermo.bond_energy(broken, formed).total == 611 + 436 - 345 - 2 * 415
    with pytest.raises(ValueError, match="SMILES"):
        thermo.count_bonds("NaCl", "Na + Cl2")
    with pytest.raises(ValueError, match="unpaired"):
        thermo.count_bonds("N2 + O2", "2 NO")
    with pytest.raises(ValueError, match="like 4 C-H"):
        thermo.read_bonds("four C-H")
    assert thermo.bond_energy({"C=S": 1}, {}).missing == ("C=S (type a value)",)


def test_every_built_in_formula_matches_its_structure():
    for formula in thermo.MOLECULES:
        assert thermo._atoms(thermo._structure(formula)[0]) == parse_formula(formula)[0], formula


# ---------- Hess's law ----------
STEPS = [("C + O2 -> CO2", "-393.5"), ("H2 + 1/2 O2 -> H2O(l)", "-285.8"), ("CH4 + 2 O2 -> CO2 + 2 H2O(l)", "-890.3")]


def test_hess_reverses_and_multiplies():
    found = thermo.hess(STEPS, "C + 2 H2 -> CH4")
    assert found.multipliers == (1, 2, -1) and found.answer == "ΔH = -74.8 kJ"
    assert any("reverse" in s for s in found.steps)
    half = thermo.hess([("2 H2 + O2 -> 2 H2O(l)", "-571.6")], "H2O(l) -> H2 + 1/2 O2")
    assert half.multipliers[0] * 2 == -1 and half.total == pytest.approx(285.8)


@pytest.mark.parametrize("steps, target, words", [
    (STEPS, "N2 + 3 H2 -> 2 NH3", "N2 or NH3"), ([("3 C + 2 O2 -> 2 CO + CO2", "-1")], "C + O2 -> CO2", "no multiples"),
    (STEPS[:2], "CO2 + H2 -> C + H2O(l)", ""), ([("H2 + O2 -> H2O", "-1")], "H2O -> H2 + O2", "isn't balanced"),
    ([("C + O2 -> CO2", "")], "CO2 -> C + O2", "needs its ΔH"), ([], "C -> C", "at least one"),
    ([("H2 + 1/2 O2 -> H2O(l)", "-1"), ("H2 + 1/2 O2 -> H2O(g)", "-2")], "H2O -> H2 + 1/2 O2", "appears as")])
def test_hess_problems(steps, target, words):
    if words:
        with pytest.raises(ValueError, match=words):
            thermo.hess(steps, target)
    else:  # balanced for you: CO2 + 2 H2 -> C + 2 H2O
        assert thermo.hess(steps, target).total == pytest.approx(393.5 - 2 * 285.8)


def test_hess_spots_data_that_disagree():
    found = thermo.hess([*STEPS, ("C + 2 H2 -> CH4", "-60")], "C + 2 H2 -> CH4")
    assert any("disagree by 14.8" in n for n in found.notes)


# ---------- heating curve ----------
def test_ice_to_steam():
    found = phases.heating(10, -10, 110)
    assert found.total == pytest.approx(30534) and "30.5" in found.answer
    assert [s.name for s in found.stages] == ["warming the solid", "melting", "warming the liquid", "boiling", "warming the gas"]
    assert phases.heating(10, 110, -10).total == pytest.approx(-30534)


def test_ends_at_a_phase_change():
    assert phases.heating(10, 0, 25).total == 3340 + 1046
    assert phases.heating(10, 0, 25, first="liquid").total == 1046
    assert phases.heating(10, 25, 100).total == pytest.approx(3138)
    assert phases.heating(10, 25, 100, last="gas").total == pytest.approx(3138 + 22600)
    assert phases.heating(10, 0, 0).total == 3340
    assert phases.heating(10, 0, 0, first="liquid", last="solid").total == -3340


@pytest.mark.parametrize("arguments, words", [
    ((0, 1, 2), "mass"), ((1, 5, 5), "same"), ((1, -300, 5), "absolute zero"), ((1, 1, 2, {"boil": -5}), "above the melting"),
    ((1, 1, 2, {"c_gas": 0}), "above zero"), ((1, 0, 0, None, "solid", "solid"), "same")])
def test_heating_problems(arguments, words):
    with pytest.raises(ValueError, match=words):
        phases.heating(*arguments)


# ---------- phase diagram ----------
@pytest.mark.parametrize("substance, t, p, phase", [
    ("CO2", -100, 1, "solid"), ("CO2", 25, 1, "gas"), ("Water", 25, 1, "liquid"), ("CO2", 25, 100, "liquid"),
    ("CO2", 40, 100, "supercritical fluid"), ("Water", -5, 0.001, "gas"), ("Water", -10, 1000, "solid"),
    ("Water", -10, 1500, "liquid"), ("CO2", -50, 1500, "solid"), ("Water", 100, 1, "liquid + gas"),
    ("Water", 0, 1, "solid + liquid"), ("Water", 0.01, 0.006037, "solid + liquid + gas"), ("Water", 373.946, 217.755, "critical point")])
def test_phases(substance, t, p, phase):
    assert phases.phase_at(substance, t + C, p).phase == phase


def test_published_check_values():
    """IAPWS R14-08(2011), its computer-check values; then the normal boiling and sublimation points."""
    assert phases.melting("Water", 260) * 0.101325 == pytest.approx(138.268, abs=1e-3)
    assert phases.sublimation("Water", 230) * 101325 == pytest.approx(8.94735, abs=1e-5)
    assert phases.vaporization("Water", 373.124) == pytest.approx(1, abs=1e-4)
    assert phases.sublimation("CO2", 194.686) == pytest.approx(1, abs=1e-3)


@pytest.mark.parametrize("substance, start, end, names", [
    ("Water", (-10, 1), (110, 1), ["melting", "boiling"]), ("Water", (110, 1), (-10, 1), ["condensing", "freezing"]),
    ("CO2", (-100, 1), (25, 1), ["sublimation"]), ("CO2", (25, 1), (-100, 1), ["deposition"]),
    ("Water", (-5, 1), (-5, 1500), ["melting"]), ("CO2", (-40, 1), (-40, 1900), ["condensing", "freezing"]),
    ("Water", (20, 1), (30, 1), []), ("Water", (400, 1), (400, 500), [""])])
def test_phase_changes_between_points(substance, start, end, names):
    points = [(t + C, p) for t, p in (start, end)]
    assert [c.name for c in phases.changes(substance, *points)] == names
    assert phases.journey(substance, *points, lambda t, p: "here")[0]


def test_out_of_range():
    for t, p, words in ((-10, 1, "absolute zero"), (300, 0, "pressure"), (2000, 1, "runs from"), (300, 1e5, "stops at")):
        with pytest.raises(ValueError, match=words):
            phases.phase_at("Water", t, p)


# ---------- panel ----------
@pytest.fixture(params=["360x620", "498x900"])
def panel(request):
    tk = pytest.importorskip("tkinter")
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.geometry(request.param)
    p = ChemCalculatorsPanel(root)
    p.pack(fill="both", expand=True)
    p.category.set("Thermodynamics")
    p.show_category()
    yield p
    root.destroy()


def open_card(panel, name, form=0):
    panel.choice.set(name)
    panel.show_calculator()
    panel.form_box.current(form)
    panel.show_form()
    panel.update()
    return panel.card


def test_formation_card(panel):
    card = open_card(panel, "Enthalpy of reaction")
    table = card.rows()
    for name, value in (("CH4(g)", "-74.8"), ("CO2(g)", "-393.5"), ("H2O(l)", "-285.8")):
        table.entries[name].var.set(value)
    card.calculate()
    assert card.answer.cget("text") == "ΔH° = -890.3 kJ"
    card.sides[1].var.set("CO2(g) + 2 H2O")
    card.calculate()
    assert "choose the state" in card.message.cget("text") and not card.answer.winfo_manager()
    card.choose("H2O", "H2O(g)")
    assert card.sides[1].get() == "CO2(g) + 2 H2O(g)" and card.answer.cget("text").startswith("ΔH° = -802.3")
    card.quantity.set("ΔS°")
    card.calculate()  # your ΔH° values are not used as entropies
    assert card.rows().entries["CH4(g)"].get() == "186.3"


def test_bond_and_hess_cards(panel):
    card = open_card(panel, "Enthalpy of reaction", 1)
    assert "-682 kJ (estimate)" in card.answer.cget("text")
    card.way.set(card.WAYS[1])
    card.switch()
    card.bonds[0].var.set("1 H-H + 1 Cl-Cl")
    card.bonds[1].var.set("2 H-Cl")
    card.calculate()
    assert "-185 kJ" in card.answer.cget("text")
    card = open_card(panel, "Enthalpy of reaction", 2)
    assert "-74.8 kJ" in card.answer.cget("text") and "reversed" in card.given[2][1].cget("text")
    card.remove(card.given[2][0])
    assert "CH4" in card.message.cget("text")
    for _ in range(10):
        if card.more.instate(["!disabled"]):
            card.more.invoke()
    assert len(card.given) == thermo.MOST_STEPS
    card.clear.invoke()
    assert len(card.given) == 2 and card.more.instate(["!disabled"])


def test_heating_card(panel):
    card = open_card(panel, "Heating curve")
    assert "30.534 kJ" in card.answer.cget("text") and len(card.plot.flats) == 2
    assert not card.ends["start"][0].winfo_manager()
    card.units["start"].set("K")
    card.boxes["start"].var.set("273.15")
    card.calculate()
    assert card.ends["start"][0].winfo_manager() and card.ends["start"][1].values == ["solid", "liquid"]
    card.ends["start"][1].set("liquid")
    card.calculate()
    assert len(card.plot.flats) == 1
    card.boxes["fusion"].var.set("x")
    card.calculate()
    assert "not a number" in card.message.cget("text")
    card.reset.invoke()
    assert card.answer.cget("text")


def test_phase_card(panel):
    from types import SimpleNamespace
    card = open_card(panel, "Phase diagram")
    assert card.answer.cget("text") == "A to B: melting, then boiling"
    px, py = card.plot.spot(25 + C, 1)
    click = SimpleNamespace(x=round(px), y=round(py))
    card.plot.press(click)
    card.plot.release(click)
    assert "liquid" in card.spots[0].cget("text") and card.slot.get() == 1
    assert card.answer.cget("text") == "A to B: boiling"
    for box, unit in zip(card.units, ("K", "kPa")):
        box.set(unit)
    card.change_units()
    assert card.boxes[2].get() == "383.15" and card.boxes[3].get() == "101.33" and "boiling" in card.answer.cget("text")
    names = [card.plot.itemcget(i, "text") for i in card.plot.find_withtag("name")]
    assert {"Solid", "Liquid", "Gas"} <= set(names)
    card.substance.set("CO2")
    card.change_substance()
    assert card.answer.cget("text") == "A to B: sublimation" and "Span" in card.credit.cget("text")


def test_nothing_is_cut_off_at_either_size(panel):
    from test_nothing_cut_off import cut_off
    for name, count in (("Enthalpy of reaction", 3), ("Heating curve", 1), ("Phase diagram", 1)):
        for form in range(count):
            card = open_card(panel, name, form)
            if name == "Heating curve":
                card.boxes["start"].var.set("0")
                card.calculate()
            panel.update()
            assert not [found for found in cut_off(panel) if found[0] != "Label" or found[1] != "→"], (name, form)
