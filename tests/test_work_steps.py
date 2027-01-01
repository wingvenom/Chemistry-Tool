"""Worked steps for every calculator, the ICE table, Ksp both ways and the conclusion tags."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
tk = pytest.importorskip("tkinter")
from engines import calc_engine as ce  # noqa: E402
from ui.panels import acid_base, chem_calculators as panel  # noqa: E402

CATALOGS = (panel.CALCULATORS, acid_base.CATALOG)
FORMS = [(n, f) for c in CATALOGS for group in c.values() for n, forms in group.items() for f in forms]


def solve(name, form_index=0, **changes):
    form = next(forms for n, forms in [(n, f) for g in panel.CALCULATORS.values() for n, f in g.items()]
                if n == name)[form_index]
    raw = panel.example_raw(form)
    raw.update({k: (v, raw[k][1]) for k, v in changes.items()})
    target = form["targets"][0] if form["targets"] else None
    return panel.solve_with_work(name, form, raw, target)[0]


@pytest.mark.parametrize("name, form", FORMS, ids=[f"{n}-{f['name']}" for n, f in FORMS])
def test_every_form_shows_work(name, form):
    target = form["targets"][0] if form["targets"] else None
    result, bad = panel.solve_with_work(name, form, panel.example_raw(form), target)
    assert not bad and result.answer
    assert any(s.startswith("Given") for s in result.steps)
    assert any(s.startswith("Result") for s in result.steps)


def test_every_calculator_has_a_substitution_template():
    names = {(n, f["name"]) for g in panel.CALCULATORS.values() for n, fs in g.items() for f in fs}
    assert not names - set(ce.TEMPLATES)


def test_ice_table_rows():
    table = solve("ICE table").table
    assert table[0] == ("Species", "I (M)", "C (M)", "E (M)") and len(table) == 4


def test_ksp_both_directions():
    assert "Molar solubility: 0.0002" in solve("Solubility (Ksp)").answer
    assert "Ksp = 3.7044e-11" in solve("Solubility (Ksp)", 1).answer


def test_conclusion_tags():
    assert solve("Gibbs free energy").meta["tag"] == "spontaneous"
    assert solve("Gibbs free energy", ds="-500").meta["tag"] == "nonspontaneous"
    assert solve("Q vs K").meta["tag"] == "shifts right"
    assert solve("Q vs K", k="0.1").meta["tag"] == "shifts left"
    assert solve("Nernst").meta["tag"] == "spontaneous"


def test_panel_load_example_and_calculate():
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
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
    root.destroy()
