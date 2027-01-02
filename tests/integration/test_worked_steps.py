"""The working and conclusions of particular calculators, from typed input to answer."""
import pytest

pytest.importorskip("tkinter")
from ui.panels import chem_calculators as panel  # noqa: E402


def solve(name, form_index=0, **changes):
    form = next(forms for n, forms in [(n, f) for g in panel.CALCULATORS.values() for n, f in g.items()]
                if n == name)[form_index]
    raw = panel.example_raw(form)
    raw.update({k: (v, raw[k][1]) for k, v in changes.items()})
    target = form["targets"][0] if form["targets"] else None
    return panel.solve_with_work(name, form, raw, target)[0]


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


def test_q_entered_directly():
    form = panel.CALCULATORS["Equilibria"]["Q vs K"][1]
    result = panel.solve_with_work("Q vs K", form, {"q": ("100", ""), "k": ("49", "")})[0]
    assert result.meta["tag"] == "shifts left"
