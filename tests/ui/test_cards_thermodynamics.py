"""The reaction enthalpy, heating curve and phase diagram cards, at two window sizes."""
import pytest

pytest.importorskip("tkinter")
from engines import phases, thermo  # noqa: E402
from tests.helpers import cut_off, overlaps  # noqa: E402


C = phases.ZERO_C


@pytest.fixture(params=["360x620", "498x900"])
def panel(request, open_panel):
    return open_panel("calculators", request.param, "Thermodynamics")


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
    for name, count in (("Enthalpy of reaction", 3), ("Heating curve", 1), ("Phase diagram", 1)):
        for form in range(count):
            card = open_card(panel, name, form)
            if name == "Heating curve":
                card.boxes["start"].var.set("0")
                card.calculate()
            panel.update()
            assert not [found for found in cut_off(panel) if found[0] != "Label" or found[1] != "→"], (name, form)


def test_typing_bonds_by_clicking(open_panel):
    """The two boxes used to be there but hidden under the list of values."""
    panel = open_panel("calculators", "498x900")
    root = panel.winfo_toplevel()
    panel.tabs["Thermodynamics"].invoke()
    {b.cget("text"): b for b in panel.pills.winfo_children()}["Enthalpy of reaction"].invoke()
    {b.cget("text"): b for b in panel.form_box.winfo_children()}["Bond energies"].invoke()
    root.update()
    card = panel.card
    for button in card.way.winfo_children()[::-1]:
        button.invoke()
        root.update()
        typing = card.way.get() == card.WAYS[1]
        assert all(box.winfo_ismapped() == typing for box in card.bonds) and not overlaps(panel)
        panel.example_button.invoke()
        assert "-682" in card.answer.cget("text") and card.way.get() == button.cget("text")
    {b.cget("text"): b for b in panel.pills.winfo_children()}["Heating curve"].invoke()
    for key in ("start", "end"):
        panel.card.boxes[key].var.set({"start": "0", "end": "100"}[key])
    panel.card.calculate()
    root.update()
    assert all(row.winfo_ismapped() for row, _ in panel.card.ends.values()) and not overlaps(panel)
