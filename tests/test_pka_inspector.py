"""The inspector follows the drawing, edits it and unsubscribes (needs a display)."""
import pathlib
import sys
import tkinter as tk
from types import SimpleNamespace

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import acid_base_engine as ab  # noqa: E402
from ui.panels.acid_base import AcidBasePanel  # noqa: E402
from ui.panels.pka_inspector import LocalModel, PkaInspector  # noqa: E402


@pytest.fixture
def root():
    try:
        window = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    window.geometry("640x760")
    yield window
    window.destroy()


def settle(root, view):
    root.update()
    view.after(120)
    root.update()


def atom(x, el, q=0):
    return {"x": x, "y": 150.0, "el": el, "q": q}


def acid_and_base():
    """Acetic acid beside ethylamine."""
    model = LocalModel()
    model.atoms = [atom(40, "C"), atom(80, "C"), atom(80, "O"), atom(120, "O"),
                   atom(220, "C"), atom(260, "C"), atom(300, "N")]
    model.atoms[2]["y"] = 110.0
    model.bonds = [[0, 1, 1], [1, 2, 2], [1, 3, 1], [4, 5, 1], [5, 6, 1]]
    return model


def click(view, x, y):
    view.on_press(SimpleNamespace(x=x, y=y))
    view.on_release(SimpleNamespace(x=x, y=y))


def test_follows_edits_and_unsubscribes(root):
    model = LocalModel()
    view = PkaInspector(root, model)
    view.pack(fill="both", expand=True)
    assert len(model.listeners) == 1
    model.atoms = [atom(100, "C"), atom(140, "O")]
    model.bonds = [[0, 1, 1]]
    for _ in range(50):  # rapid edits are coalesced
        model.changed()
    settle(root, view)
    assert view.molecules[0].most_acidic.pka == 15.5
    model.atoms, model.bonds = [], []
    model.changed()
    settle(root, view)
    assert view.molecules == [] and "Draw a molecule" in view.info["text"]
    view.destroy()
    assert model.listeners == []


def test_two_molecules_badges_and_equilibrium(root):
    model = acid_and_base()
    view = PkaInspector(root, model)
    view.pack(fill="both", expand=True)
    settle(root, view)
    assert "lies to the right" in view.equilibrium["text"] and "10^6" in view.equilibrium["text"]
    assert view.canvas.find_withtag("acid") and not view.canvas.find_withtag("base")
    click(view, *view.positions[3])
    assert "pKa ≈ 4.8" in view.info["text"] and "estimate" in view.info["text"]
    assert view.roles()[0].atoms == [0, 1, 2, 3]  # picked automatically
    view.legend_on.set(False)
    view.show_legend()
    assert not view.legend.winfo_manager()


def test_zoom_and_drag_keep_clicks_accurate(root):
    view = PkaInspector(root, acid_and_base())
    view.pack(fill="both", expand=True)
    settle(root, view)
    before = view.positions[3]
    view.zoom_by(2)
    assert view.zoom == 2 and view.positions[3] != before
    view.on_press(SimpleNamespace(x=10, y=10))
    view.on_drag(SimpleNamespace(x=70, y=40))
    view.on_release(SimpleNamespace(x=70, y=40))
    assert view.selected is None
    click(view, *view.positions[3])
    assert view.selected[1] == 3
    for _ in range(20):
        view.zoom_by(2)
    assert view.zoom == 5
    view.reset_view()
    assert view.positions[3] == pytest.approx(before)


def test_ranks_every_molecule_and_marks_the_most_acidic(root):
    model = acid_and_base()
    model.atoms += [atom(380, "C"), atom(420, "Cl")]
    model.atoms[-2]["el"], model.atoms[-2]["x"] = "F", 380  # F-Cl: no acidic H
    model.atoms += [atom(480, "Cl")]
    model.bonds += [[7, 8, 1]]
    view = PkaInspector(root, model)
    view.pack(fill="both", expand=True)
    settle(root, view)
    text = view.ranking["text"]
    assert "Most acidic: Molecule 4" in text and "no acidic H" in text
    assert "Least acidic: Molecule 2" in text and view.canvas.find_withtag("least")
    assert text.index("pKa ≈ -7") < text.index("pKa ≈ 4.8") < text.index("pKa ≈ 36")
    assert view.canvas.find_withtag("winner")
    model.atoms, model.bonds = model.atoms[:4], model.bonds[:3]
    model.changed()
    settle(root, view)
    assert not view.ranking.winfo_manager() and not view.canvas.find_withtag("winner")


def test_bad_drawing_shows_a_message(root):
    model = LocalModel()
    model.atoms = [atom(100, "C")] + [atom(140 + 40 * i, "C") for i in range(5)]
    model.bonds = [[0, i, 1] for i in range(1, 6)]
    view = PkaInspector(root, model)
    view.pack()
    settle(root, view)
    assert "Can't analyze" in view.flags["text"] and view.canvas.find_withtag("error")


def test_panel_switches_views_and_keeps_its_catalog(root):
    panel = AcidBasePanel(root)
    panel.pack(fill="both", expand=True)
    assert list(panel.catalog) == ["pH and species", "Buffers"]
    panel.toggle_inspector()
    assert panel.showing(panel.inspector)
    panel.toggle_titration()
    assert panel.showing(panel.titration) and not panel.showing(panel.inspector)
    panel.toggle_titration()
    assert not panel.showing(panel.titration) and panel.tab.get() == panel.category.get()


def three_haloacids():
    """3-fluoropropanoic, fluoroacetic and chloroacetic acid, stacked."""
    model = LocalModel()
    for row, chain in enumerate((["F", "C", "C"], ["F", "C"], ["Cl", "C"])):
        base, y = len(model.atoms), 100.0 + 150 * row
        names = chain + ["C", "O", "O"]
        model.atoms += [{"x": 50.0 * i, "y": y, "el": el, "q": 0} for i, el in enumerate(names)]
        model.atoms[-2]["y"] -= 45
        n = len(names)
        model.bonds += [[base + i, base + i + 1, 1] for i in range(n - 3)]
        model.bonds += [[base + n - 3, base + n - 2, 2], [base + n - 3, base + n - 1, 1]]
    return model


def count(view, tag):
    return len([i for i in view.canvas.find_withtag(tag) if view.canvas.type(i) == "rectangle"])


def test_exactly_one_most_and_one_least_in_both_inspectors(root):
    view = PkaInspector(root, three_haloacids())
    view.pack(fill="both", expand=True)
    settle(root, view)
    assert count(view, "winner") == count(view, "least") == 1
    assert "Most acidic: Molecule 2\n" in view.ranking["text"]
    assert "Least acidic: Molecule 1\n" in view.ranking["text"]
    view.set_mode("pkb")
    assert count(view, "winner") == count(view, "least") == 1
    assert "Least basic: Molecule 2\n" in view.ranking["text"] and "pKb" in view.ranking["text"]
    assert view.canvas.find_withtag("base") and not view.canvas.find_withtag("acid")


def test_identical_molecules_still_get_one_box_each_marked_as_a_tie(root):
    model = LocalModel()
    model.atoms = [atom(0, "C"), atom(40, "O"), atom(200, "C"), atom(240, "O"), atom(400, "C"), atom(440, "O")]
    model.bonds = [[0, 1, 1], [2, 3, 1], [4, 5, 1]]
    view = PkaInspector(root, model)
    view.pack(fill="both", expand=True)
    settle(root, view)
    assert count(view, "winner") == count(view, "least") == 1
    assert "too close to call" in view.ranking["text"]


def test_pkb_button_switches_mode(root):
    panel = AcidBasePanel(root)
    panel.pack(fill="both", expand=True)
    panel.toggle_pkb_inspector()
    assert panel.showing(panel.inspector) and panel.inspector.mode == "pkb"
    panel.toggle_inspector()
    assert panel.inspector.mode == "pka" and panel.tab.get() == "pka"
    panel.toggle_inspector()
    assert not panel.showing(panel.inspector)


def test_tab_row_switches_between_calculators_and_views(root):
    panel = AcidBasePanel(root)
    panel.pack(fill="both", expand=True)
    assert list(panel.tabs) == list(panel.catalog) + ["pka", "pkb", "eq", "titration"]
    panel.tabs["pkb"].invoke()
    assert panel.inspector.mode == "pkb" and panel.tab.get() == "pkb"
    panel.tabs["Buffers"].invoke()
    assert not panel.showing(panel.inspector)
    assert panel.category.get() == "Buffers" == panel.tab.get()


def test_thiols_are_the_weakest_base_of_the_three():
    """Ethanethiol, ethanol, trifluoroethanol."""
    model = LocalModel()
    for row, chain in enumerate((["C", "C", "S"], ["C", "C", "O"])):
        base = len(model.atoms)
        model.atoms += [{"x": 40.0 * i, "y": 100.0 * row, "el": el, "q": 0} for i, el in enumerate(chain)]
        model.bonds += [[base, base + 1, 1], [base + 1, base + 2, 1]]
    thiol, alcohol = ab.analyze(model.atoms, model.bonds)
    assert ab.rank_by_basicity([thiol, alcohol]) == [alcohol, thiol]
    assert ab.rank_by_acidity([thiol, alcohol]) == [thiol, alcohol]


def test_equilibrium_has_its_own_tab(root):
    view = PkaInspector(root, three_haloacids(), "eq")
    view.pack(fill="both", expand=True)
    settle(root, view)
    assert view.equilibrium.winfo_manager()
    assert view.canvas.find_withtag("acid-box") and view.canvas.find_withtag("base-box")
    assert not view.canvas.find_withtag("winner") and not view.ranking.winfo_manager()
    view.set_mode("pka")
    assert not view.equilibrium.winfo_manager()
    assert view.canvas.find_withtag("winner") and not view.canvas.find_withtag("acid-box")
