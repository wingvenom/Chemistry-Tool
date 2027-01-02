"""Every calculator has an example that can be loaded, and no widget is drawn on top of another."""
import re

import pytest

tk = pytest.importorskip("tkinter")
from tests.helpers import descendants, overlaps  # noqa: E402


def state(card):
    """What every box on a card says."""
    return [w.get() for w in descendants(card) if w.winfo_class() in ("Entry", "TCombobox")]


@pytest.fixture(params=["calculators", "acids", "lab"])
def panel(request, open_panel):
    return open_panel(request.param, "498x800")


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
