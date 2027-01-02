"""The nuclear, hydrogen and photoelectric cards, at two window sizes."""
import pytest

pytest.importorskip("tkinter")
from tests.helpers import cut_off, overlaps  # noqa: E402


@pytest.fixture(params=["360x620", "498x900"])
def panel(request, open_panel):
    return open_panel("calculators", request.param, "Atoms and nuclei")


def open_card(panel, name, form=0):
    panel.choice.set(name)
    panel.show_calculator()
    panel.form_box.current(form)
    panel.show_form()
    panel.update()
    return panel.card


def test_nothing_is_cut_off(panel):
    for name, forms in panel.catalog["Atoms and nuclei"].items():
        for form in range(len(forms)):
            card = open_card(panel, name, form)
            assert not cut_off(card) and not overlaps(card), name


def test_decay_card(panel):
    card = open_card(panel, "Nuclear decay")
    assert "Daughter: Th-234" in card.answer.cget("text")
    card.nuclide.var.set("C-14")
    card.mode.choice.set("Beta minus (β⁻)")
    card.calculate()
    assert "Daughter: N-14" in card.answer.cget("text")
    card.nuclide.var.set("nonsense")
    card.calculate()
    assert card.message.cget("text").startswith("⚠") and not card.answer.winfo_manager()


def test_decay_over_time_card(panel):
    card = open_card(panel, "Nuclear decay", 1)
    assert card.answer.cget("text") == "Amount left = 25" and card.plot.series
    card.scale.choice.set("Semi-log axis")
    card.draw()
    assert card.plot.log_y
    card.target.choice.set("Time passed")
    card.boxes["left"].var.set("50")
    card.switch()
    assert card.answer.cget("text") == "Time passed = 5700 years"
    card.way.choice.set("Type my own")
    card.boxes["half"].var.set("8")
    card.units["half"].set("days")
    card.switch()
    assert card.answer.cget("text") == "Time passed = 8 days"
    card.target.choice.set("Half-life")
    card.switch()
    assert card.answer.cget("text") == "Half-life = 11400 years"
    card.boxes["left"].var.set("")
    card.calculate()
    assert "missing" in card.message.cget("text") and not card.plot.series


def test_decay_graph_can_be_saved(panel, monkeypatch, tmp_path):
    from ui.widgets import plot
    card, asked = open_card(panel, "Nuclear decay", 1), {}
    monkeypatch.setattr(plot.filedialog, "asksaveasfilename", lambda **k: asked.update(k) or str(tmp_path / "decay.png"))
    card.save.invoke()
    assert (tmp_path / "decay.png").stat().st_size > 1000 and asked["initialfile"] == "C-14-curve.png"
    assert card.saved.winfo_manager() and card.saved.cget("text").startswith("Saved")
    monkeypatch.setattr(plot.filedialog, "asksaveasfilename", lambda **k: str(tmp_path / "no such folder" / "decay.png"))
    card.save.invoke()
    assert card.saved.cget("text").startswith("Save failed")
    card.boxes["nuclide"].var.set("C-12")
    card.calculate()
    assert card.save.instate(["disabled"])


def test_hydrogen_card(panel):
    card = open_card(panel, "Hydrogen spectrum")
    assert card.answer.cget("text").startswith("λ = 656.47 nm (red, visible)") and "emitted" in card.answer.cget("text")
    card.turn_round()
    panel.update()
    assert "absorbed" in card.answer.cget("text") and card.levels.find_all() and card.spectrum.find_all()
    for pair in ((1, 2), (6, 7), (1, 100), (99, 100)):
        for box, value in zip(card.boxes.values(), pair):
            box.var.set(str(value))
        card.calculate()
        panel.update()
        assert card.answer.cget("text")
    card.boxes["end"].var.set("2.5")
    card.calculate()
    assert "whole number" in card.message.cget("text") and card.spectrum.line is None


def test_photoelectric_card(open_panel):
    panel = open_panel("calculators", "360x620", "Light")
    card = open_card(panel, "Photoelectric effect")
    assert card.metal.get() == "Na" and "0.82 eV" in card.answer.cget("text") and not cut_off(card)
    card.metal.choice.set("Au")
    card.use_metal()
    assert card.work_box.get() == "5.1" and card.answer.cget("text").startswith("No electrons")
    card.work_box.var.set("3.0")
    assert card.metal.get() == ""
    card.calculate()
    assert "0.1 eV" in card.answer.cget("text") or "0.0996 eV" in card.answer.cget("text")
