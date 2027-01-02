"""The fraction card, ICE table and solubility card, and answers that follow the inputs."""
import pytest

tk = pytest.importorskip("tkinter")
from tests.helpers import wait  # noqa: E402


PREP = {"c": ("0.500", "M"), "v": ("250", "mL"), "mm": ("58.44", "g/mol"), "purity": ("1", "fraction")}


def test_card_widget(root):
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    from ui.widgets.fraction_card import FractionCard
    card = FractionCard(root)
    for key, (text, unit) in PREP.items():
        card.unit[key].set(unit)
        card.text[key].set(text)
    assert card.boxes["mass"].get() == "7.3"
    card.set_target("purity")
    assert card.text["c"].get() == "0.500"  # typed values survive rearranging
    card.set_formula("dilution")
    card.update_result(strict=True)
    assert card.message.cget("text").startswith("⚠")
    panel = ChemCalculatorsPanel(root)
    panel.category.set("Solutions")
    panel.show_category()
    panel.choice.set("Dilution")
    panel.show_calculator()
    assert panel.card is not None and not panel.form.winfo_manager()
    panel.choice.set("Buffer prep")
    panel.show_calculator()
    assert panel.card is None and panel.form.winfo_manager()


START = {"H2(g)": "1", "I2(g)": "1"}


def test_widgets_build_and_calculate(root):
    from ui.widgets.ice_table import IceTable
    from ui.widgets.fraction_card import SolubilityCard
    table = IceTable(root)
    for species in START:
        table.initial[species].insert(0, "1")
    table.k.insert(0, "49")
    table.calculate()
    assert table.shown["HI(g)"][1].cget("text").startswith("= 1.55")
    table.sides[0].delete(0, "end")
    table.sides[0].insert(0, "N2(g) + H2(g)")
    table.sides[1].delete(0, "end")
    table.sides[1].insert(0, "NH3(g)")
    table.build()
    assert list(table.initial) == ["N2(g)", "H2(g)", "NH3(g)"]
    card = SolubilityCard(root)
    card.salt.delete(0, "end")
    card.salt.insert(0, "AgCl")
    card.use_salt()
    assert card.formula == "ksp:AgCl"


# ---------- answers follow the inputs without a button ----------
tk = pytest.importorskip("tkinter")


def buttons(widget):
    for child in widget.winfo_children():
        if isinstance(child, tk.Button):
            yield child.cget("text")
        yield from buttons(child)


def test_plain_calculator_updates(root):
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    panel = ChemCalculatorsPanel(root)
    panel.category.set("Stoichiometry")
    panel.show_category()
    panel.choice.set("Molar mass and moles")
    panel.show_calculator()
    box = panel.inputs["substance"][0][0]
    box.insert(0, "H2O")
    wait(root, 450)
    assert "18.015" in panel.answer.cget("text")
    box.delete(0, "end")
    box.insert(0, "CO2")
    wait(root, 450)
    assert "44.009" in panel.answer.cget("text")
    box.insert("end", "(")  # half typed: no crash, no stale answer
    wait(root, 450)
    assert not panel.answer.cget("text")
    assert "Calculate" not in list(buttons(panel))


def test_card_ice_and_titration_update(root):
    from ui.panels.titration import TitrationView
    from ui.widgets.fraction_card import FractionCard
    from ui.widgets.ice_table import IceTable
    card, table, graph = FractionCard(root, "molarity"), IceTable(root), TitrationView(root)
    card.text["n"].set("1")
    card.text["v"].set("2")
    assert card.boxes["c"].get() == "0.5"
    for species in ("H2(g)", "I2(g)"):
        table.initial[species].insert(0, "1")
    table.k.insert(0, "49")
    wait(root, 450)
    assert table.shown["HI(g)"][1].cget("text").startswith("= 1.55")
    graph.entries["va"].delete(0, "end")
    graph.entries["va"].insert(0, "50")
    wait(root, 450)
    assert graph.curve.equivalence[0].volume == pytest.approx(50)
    for widget in (card, table, graph):
        assert not {"Calculate", "Draw curve"} & set(buttons(widget))
