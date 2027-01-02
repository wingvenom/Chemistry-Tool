"""What every calculator in the catalogues must do. New calculators are picked up by themselves."""
import ast
import importlib

import pytest

pytest.importorskip("tkinter")
from engines import calc_engine as ce  # noqa: E402
from tests.helpers import ROOT, descendants  # noqa: E402
from ui.panels import acid_base, chem_calculators as panel  # noqa: E402


# ---------- the catalogue ----------
SOURCE = (ROOT / "ui" / "panels" / "chem_calculators.py").read_text(encoding="utf-8")
ORDER = ["Equations", "Stoichiometry", "Solutions", "Gases", "Equilibria", "Thermodynamics",
         "Electrochemistry", "Kinetics", "Bonds", "Atoms and nuclei", "Light"]
FORMS = [(group, name, form) for catalog in (panel.CALCULATORS, acid_base.CATALOG)
         for group, calculators in catalog.items()
         for name, forms in calculators.items() for form in forms]


def test_category_order():
    assert list(panel.CALCULATORS) == ORDER
    assert panel.ChemCalculatorsPanel.catalog is panel.CALCULATORS


def test_catalogue_is_defined_once_and_never_changed():
    stores = deletes = 0
    for node in ast.walk(ast.parse(SOURCE)):
        if isinstance(node, ast.Name) and node.id == "CALCULATORS":
            stores += isinstance(node.ctx, ast.Store)
        if isinstance(node, (ast.Subscript, ast.Attribute)):
            base = node.value
            while isinstance(base, ast.Subscript):
                base = base.value
            if getattr(base, "id", "") == "CALCULATORS":
                assert not isinstance(node.ctx, (ast.Store, ast.Del))
                deletes += getattr(node, "attr", "") in ("pop", "update", "clear", "setdefault")
    assert (stores, deletes) == (1, 0)


def test_reimport_gives_the_same_layout():
    before = {group: list(calcs) for group, calcs in panel.CALCULATORS.items()}
    importlib.reload(panel)
    assert {group: list(calcs) for group, calcs in panel.CALCULATORS.items()} == before


@pytest.mark.parametrize("group, name, form", FORMS, ids=[f"{g}-{n}-{f['name']}" for g, n, f in FORMS])
def test_every_example_calculates(group, name, form):
    assert "Gives" in panel.example_text(form)


def test_shared_constants_live_in_the_engine():
    assert panel.CONC is ce.CONC and panel.TEMP is ce.TEMP
    assigned = {t.id for n in ast.parse(SOURCE).body if isinstance(n, ast.Assign)
                for t in ast.walk(n) if isinstance(t, ast.Name) and isinstance(t.ctx, ast.Store)}
    assert not assigned & {"R", "R_J", "FARADAY", "H", "C_LIGHT", "CONC", "VOL", "TEMP", "PRES"}


# ---------- the panels ----------
def test_panels_import():
    from ui.panels import acid_base, chem_calculators
    assert "Bonds" in chem_calculators.CALCULATORS and acid_base.CATALOG


def test_panels_build(root):
    from ui.panels.acid_base import AcidBasePanel
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    for cls in (ChemCalculatorsPanel, AcidBasePanel):
        cls(root)


@pytest.mark.parametrize("name", ["chem_calculators", "acid_base"])
def test_panels_leave_maths_to_the_engines(name):
    tree = ast.parse((ROOT / "ui" / "panels" / f"{name}.py").read_text(encoding="utf-8"))
    imported = [a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names]
    assert "math" not in imported


# ---------- every form shows its working ----------
CATALOGS = (panel.CALCULATORS, acid_base.CATALOG)
WORKED = [(n, f) for c in CATALOGS for group in c.values() for n, forms in group.items() for f in forms]


@pytest.mark.parametrize("name, form", WORKED, ids=[f"{n}-{f['name']}" for n, f in WORKED])
def test_every_form_shows_work(name, form):
    target = form["targets"][0] if form["targets"] else None
    result, bad = panel.solve_with_work(name, form, panel.example_raw(form), target)
    assert not bad and result.answer
    assert any(s.startswith("Given") for s in result.steps)
    assert any(s.startswith("Result") for s in result.steps)


def test_every_calculator_has_a_substitution_template():
    names = {(n, f["name"]) for g in panel.CALCULATORS.values() for n, fs in g.items() for f in fs}
    assert not names - set(ce.TEMPLATES)


def test_panel_load_example_and_calculate(root):
    for cls in (panel.ChemCalculatorsPanel, acid_base.AcidBasePanel):
        p = cls(root)
        for group, calculators in p.catalog.items():
            p.category.set(group)
            p.show_category()
            for name in calculators:
                p.choice.set(name)
                p.show_calculator()
                p.load_example()
                p.calculate()
                assert p.answer.cget("text"), name


# ---------- every card opens, chosen with buttons ----------
def test_every_card_opens(root):
    from ui.panels import acid_base, chem_calculators as panel
    opened = set()
    for cls in (panel.ChemCalculatorsPanel, acid_base.AcidBasePanel):
        p = cls(root)
        for group, calculators in p.catalog.items():
            p.category.set(group)
            p.show_category()
            for name in calculators:
                p.choice.set(name)
                p.show_calculator()
                for i, form in enumerate(p.forms):
                    p.form_box.current(i)
                    p.show_form()
                    own = (name, form["name"]) in panel.TABLES
                    assert (p.card is not None) == ((name, form["name"]) in p.cards or own)
                    if p.card and not own:
                        opened.add((name, form["name"]))
                        for target in ce.targets(p.card.formula):
                            p.card.set_target(target)
    assert opened == set(panel.CARDS) | set(acid_base.AcidBasePanel.cards)


def test_calculators_are_buttons_and_units_are_dropdowns(root):
    from tkinter import ttk

    from ui.panels.chem_calculators import ChemCalculatorsPanel
    panel = ChemCalculatorsPanel(root)
    panel.pack(fill="both", expand=True)
    for group, calculators in panel.catalog.items():
        panel.tabs[group].invoke()
        buttons = {b.cget("text"): b for b in panel.pills.winfo_children()}
        assert list(buttons) == list(calculators) and not panel.choice.winfo_manager()
        for name, button in buttons.items():
            button.invoke()
            assert panel.choice.get() == name and panel.forms is calculators[name]
    panel.tabs["Gases"].invoke()
    assert any("mL" in w["values"] for w in descendants(panel.card) if isinstance(w, ttk.Combobox))
