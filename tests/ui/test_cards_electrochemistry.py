"""The cell potential card, and the redox calculator in a narrow panel."""
import pytest

pytest.importorskip("tkinter")
from engines import redox  # noqa: E402


COPPER, ZINC = "Cu^2+ + 2 e- -> Cu", "Zn^2+ + 2 e- -> Zn"


@pytest.fixture
def panel(open_panel):
    return open_panel("calculators", "360x620", "Electrochemistry")


def open_calculator(panel, name):
    panel.choice.set(name)
    panel.show_calculator()
    panel.update()


def test_cell_card_sends_to_nernst(panel):
    open_calculator(panel, "Cell potential")
    card = panel.card
    assert "1.10 V" in card.answer.cget("text")
    card.query.set("MnO4")
    card.table.selection_set(card.shown[0].text)
    panel.update()
    card.query.set("Fe^3+")
    card.table.selection_set(card.shown[0].text)
    panel.update()
    assert "0.736 V" in card.answer.cget("text") and "n = 5" in card.answer.cget("text")
    card.send.invoke()
    assert panel.choice.get() == "Nernst"
    assert panel.card.text["e0"].get() == "0.736" and panel.card.text["n"].get() == "5"
    panel.card.text["q"].set("1")
    assert float(panel.card.boxes["e"].get()) == pytest.approx(0.736)


def test_same_half_reaction_twice(panel):
    open_calculator(panel, "Cell potential")
    panel.card.pick(redox.find(ZINC))
    assert "different" in panel.card.verdict.cget("text") and panel.card.send.instate(["disabled"])


def test_nothing_is_cut_off_in_a_narrow_panel(panel):
    from ui.widgets.flow import Choices, Flow
    open_calculator(panel, "Redox reactions")
    panel.load_example()
    panel.calculate()
    panel.update()
    assert "5 Fe^3+" in panel.answer.cget("text") and panel.answer.winfo_reqwidth() <= panel.answer.winfo_width()
    assert isinstance(panel.inputs["medium"][0][0], Choices)
    open_calculator(panel, "Cell potential")
    for row in (panel.card.role, panel.card.actions):
        assert isinstance(row, Flow)
        for child in row.winfo_children():
            assert child.winfo_width() >= child.winfo_reqwidth()
            assert child.winfo_x() + child.winfo_width() <= row.winfo_width()
