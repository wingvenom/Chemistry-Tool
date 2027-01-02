"""Every calculator has an example that can be loaded, and no widget is drawn on top of another."""
import pathlib
import re
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
tk = pytest.importorskip("tkinter")
from ui.panels.acid_base import AcidBasePanel  # noqa: E402
from ui.panels.chem_calculators import ChemCalculatorsPanel  # noqa: E402
from ui.panels.lab import LabPanel  # noqa: E402


def descendants(widget):
    for child in widget.winfo_children():
        yield child
        yield from descendants(child)


def overlaps(panel):
    """Pairs of visible grid neighbours that cover each other."""
    found = []
    for parent in (panel, *descendants(panel)):
        boxes = [(w, w.winfo_x(), w.winfo_y(), w.winfo_x() + w.winfo_width(), w.winfo_y() + w.winfo_height())
                 for w in parent.grid_slaves() if w.winfo_ismapped()]
        for i, (a, ax0, ay0, ax1, ay1) in enumerate(boxes):
            for b, bx0, by0, bx1, by1 in boxes[i + 1:]:
                if min(ax1, bx1) - max(ax0, bx0) > 1 and min(ay1, by1) - max(ay0, by0) > 1:
                    found.append((str(a), str(b)))
    return found


def state(card):
    """What every box on a card says."""
    return [w.get() for w in descendants(card) if w.winfo_class() in ("Entry", "TCombobox")]


@pytest.fixture(params=[ChemCalculatorsPanel, AcidBasePanel, LabPanel], ids=["calculators", "acids", "lab"])
def panel(request):
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.geometry("498x800")
    made = request.param(root)
    made.pack(fill="both", expand=True)
    root.update()
    yield made
    root.destroy()


def forms(panel):
    for group, calculators in panel.catalog.items():
        panel.category.set(group)
        panel.show_category()
        for name in calculators:
            panel.choice.set(name)
            panel.show_calculator()
            for i, form in enumerate(panel.forms):
                panel.form_box.current(i)
                panel.show_form()
                panel.update()
                yield name, form["name"]


def test_every_calculator_shows_an_example_that_loads(panel):
    for where in forms(panel):
        words = panel.example.cget("text")
        assert panel.example.winfo_ismapped() and panel.example_button.winfo_ismapped(), where
        assert words.startswith("Example   ") and "Gives   " in words, where
        assert not re.search(r"e\+0[1-3]", words), (where, words)  # like 2e+01: too few figures in the example
        panel.example_button.invoke()
        panel.update()
        assert not overlaps(panel), where
        card = panel.card
        if card is None:
            continue
        assert panel.live.job is None and not panel.answer.winfo_ismapped(), where
        loaded = state(card)
        for box in descendants(card):  # spoil every box, then load it again
            if box.winfo_class() == "Entry" and str(box.cget("state")) == "normal" and box.winfo_exists():
                box.delete(0, tk.END)
                box.insert(0, "7")
        panel.example_button.invoke()
        panel.update()
        assert state(card) == loaded, where
        if hasattr(card, "slots"):  # the answer on the card is the one promised
            promised = words.split("Gives   ")[1]
            shown = f"{card.slots[card.target]['symbol']} = {card.boxes[card.target].get()}"
            assert promised.startswith(shown) and not card.message.winfo_ismapped(), (where, promised, shown)


def test_typing_bonds_by_clicking():
    """The two boxes used to be there but hidden under the list of values."""
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    root.geometry("498x900")
    panel = ChemCalculatorsPanel(root)
    panel.pack(fill="both", expand=True)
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
    root.destroy()
