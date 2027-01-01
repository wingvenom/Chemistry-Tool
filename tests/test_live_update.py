"""Answers follow the inputs without a button."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
tk = pytest.importorskip("tkinter")


def wait(root, ms=450):
    done = tk.BooleanVar(root)
    root.after(ms, lambda: done.set(True))
    root.wait_variable(done)


def buttons(widget):
    for child in widget.winfo_children():
        if isinstance(child, tk.Button):
            yield child.cget("text")
        yield from buttons(child)


@pytest.fixture
def root():
    try:
        window = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    yield window
    window.destroy()


def test_plain_calculator_updates(root):
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    panel = ChemCalculatorsPanel(root)
    panel.category.set("Stoichiometry")
    panel.show_category()
    panel.choice.set("Molar mass and moles")
    panel.show_calculator()
    box = panel.inputs["substance"][0][0]
    box.insert(0, "H2O")
    wait(root)
    assert "18.015" in panel.answer.cget("text")
    box.delete(0, "end")
    box.insert(0, "CO2")
    wait(root)
    assert "44.009" in panel.answer.cget("text")
    box.insert("end", "(")  # half typed: no crash, no stale answer
    wait(root)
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
    wait(root)
    assert table.shown["HI(g)"][1].cget("text").startswith("= 1.55")
    graph.entries["va"].delete(0, "end")
    graph.entries["va"].insert(0, "50")
    wait(root)
    assert graph.curve.equivalence[0].volume == pytest.approx(50)
    for widget in (card, table, graph):
        assert not {"Calculate", "Draw curve"} & set(buttons(widget))
