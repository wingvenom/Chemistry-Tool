"""The salt solution card, and the extraction form on the Lab panel, at two window sizes."""
import pytest

pytest.importorskip("tkinter")
from engines import aqueous  # noqa: E402
from tests.helpers import cut_off, overlaps  # noqa: E402


ACID, BASE = aqueous.STRONG_ACID, aqueous.STRONG_BASE


@pytest.fixture(params=["360x640", "498x900"])
def root(request, root):
    root.geometry(request.param)
    return root


def press(frame, text):
    {b.cget("text"): b for b in frame.winfo_children()}[text].invoke()


def test_salt_card(root):
    from ui.panels.acid_base import AcidBasePanel
    panel = AcidBasePanel(root)
    panel.pack(fill="both", expand=True)
    press(panel.pills, "Salt solution")
    root.update()
    card = panel.card
    assert card.answer.cget("text") == "pH = 8.87" and "basic" in card.message.cget("text")
    press(card.acid, ACID)
    press(card.base, "NH3")
    root.update()
    assert card.answer.cget("text") == "pH = 5.13" and not card.ka_row.winfo_ismapped() and card.kb_row.winfo_ismapped()
    press(card.acid, "H2CO3")
    press(card.base, BASE)
    root.update()
    assert card.ion_row.winfo_ismapped() and card.answer.cget("text") == "pH = 11.65"
    press(card.ion, "HCO3^-")
    root.update()
    assert card.answer.cget("text") == "pH = 8.35"
    assert not overlaps(panel) and not cut_off(panel)
    press(card.acid, aqueous.OWN_ACID)
    assert "Type Ka" in card.message.cget("text")
    card.ka.var.set("1.8e-5")
    card.calculate()
    assert card.answer.cget("text") == "pH = 8.87"


def test_units_are_dropdowns_on_the_extraction_form(root):
    from tkinter import ttk

    from ui.panels.lab import LabPanel
    panel = LabPanel(root)
    panel.pack(fill="both", expand=True)
    panel.tabs["Synthesis"].invoke()
    press(panel.pills, "Extraction")
    panel.example_button.invoke()
    panel.calculate()
    root.update()
    assert all(isinstance(panel.inputs[k][1], ttk.Combobox) for k in ("vw", "vs"))
    assert "11.1 % left" in panel.answer.cget("text")
    # the Lab panel's own tab row needs more room than the narrow window has
    assert not [w for w in cut_off(panel) if w != ("TRadiobutton", "Calibration")]
