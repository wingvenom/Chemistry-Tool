"""Fraction card maths (headless) and widget behaviour (needs a display)."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import calc_engine as ce  # noqa: E402

PREP = {"c": ("0.500", "M"), "v": ("250", "mL"), "mm": ("58.44", "g/mol"), "purity": ("1", "fraction")}


def test_solve_any_slot():
    result = ce.solve_formula("solution_prep", "mass", {**PREP, "mass": ("", "g")})
    assert result.value == pytest.approx(7.305) and result.rounded == "7.3"
    back = ce.solve_formula("solution_prep", "c", {**PREP, "mass": ("7.305", "g"), "c": ("", "mM")})
    assert back.value == pytest.approx(500)
    assert ce.rearrange("solution_prep", "c") == (["mass", "purity"], ["v", "mm"])


def test_validation():
    assert ce.solve_formula("beer_lambert", "c", {}).bad == {"a": "missing", "e": "missing", "l": "missing"}
    assert "c" in ce.solve_formula("solution_prep", "mass", {**PREP, "c": ("abc", "M")}).bad
    raised = {"c1": ("1", "M"), "c2": ("2", "M"), "v2": ("1", "L")}
    assert "cannot raise" in ce.solve_formula("dilution", "v1", raised).error


def test_significant_figures():
    assert [ce.sig_figs(t) for t in ("0.500", "250", "58.44", "3.0e-2")] == [3, 2, 4, 2]


def test_card_widget():
    tk = pytest.importorskip("tkinter")
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    from ui.widgets.fraction_card import FractionCard
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    card = FractionCard(root)
    for key, (text, unit) in PREP.items():
        card.unit[key].set(unit)
        card.text[key].set(text)
    assert card.boxes["mass"].get() == "7.3"
    card.set_target("purity")
    assert card.text["c"].get() == "0.500"  # typed values survive rearranging
    card.set_formula("dilution")
    card.update_result(strict=True)
    assert card.message.cget("text").startswith("⚠")
    panel = ChemCalculatorsPanel(root)
    panel.category.set("Solutions")
    panel.show_category()
    panel.choice.set("Dilution")
    panel.show_calculator()
    assert panel.card is not None and not panel.form.winfo_manager()
    panel.choice.set("Buffer prep")
    panel.show_calculator()
    assert panel.card is None and panel.form.winfo_manager()
    root.destroy()


# sample values in base units; any key not listed is 2
SAMPLE = {"c1": 5, "c2": 1, "purity": 0.9, "t": 300, "t1": 300, "t2": 350, "n": 2, "m": 1, "q": 3,
          "dh": 40, "ea": 50, "a0": 1, "at": 0.4, "k": 0.05, "a": 3, "b": 1.5, "vm": 10, "v": 4, "s": 2}


@pytest.mark.parametrize("formula", list(ce.FORMULAS))
def test_every_rearrangement_agrees(formula):
    """Solve the first slot, then each other slot must give back the value it started with."""
    slots = {s["key"]: s for s in ce.FORMULAS[formula]["slots"]}
    first = ce.targets(formula)[0]
    values = {k: SAMPLE.get(k, 2) for k in slots}
    special = {"first_order": {"t": 10}, "zero_order": {"t": 10}, "second_order": {"t": 10},
               "michaelis": {"v": 4}, "vapor": {"p0": 2}, "arrhenius": {"t": 300, "a": 1e9},
               "beer_lambert": {"a": 2}, "rate": {"a": 3, "b": 1.5},
               "conc_cell": {"hi": 2, "lo": 0.5},
               "diluted_acid": {"v2": 20}, "diluted_base": {"v2": 20},
               "drift_base": {"a": 3, "ha": 3, "add": 1}, "drift_acid": {"a": 3, "ha": 3, "add": 1},
               "alpha_base": {"f": 0.4}, "alpha_acid": {"f": 0.4}, "buffer_acid": {}, "buffer_base": {},
               "vdw": {"v": 10, "n": 2, "t": 300, "a": 3, "b": 0.04}}
    values.update(special.get(formula, {}))

    def raw():
        return {k: (f"{(v - u[1]) / u[0]:.17g}", unit) for k, v in values.items()
                for unit, u in list(slots[k]["units"].items())[:1]}

    start = ce.solve_formula(formula, first, raw())
    assert not start.error and not start.bad, start
    scale, offset = next(iter(slots[first]["units"].values()))
    values[first] = start.value * scale + offset
    for target in ce.targets(formula)[1:]:
        result = ce.solve_formula(formula, target, raw())
        assert not result.error and not result.bad, (target, result)
        scale, offset = next(iter(slots[target]["units"].values()))
        assert result.value == pytest.approx((values[target] - offset) / scale, rel=1e-6), target


def test_every_card_opens():
    tk = pytest.importorskip("tkinter")
    from ui.panels import acid_base, chem_calculators as panel
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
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
    root.destroy()


def test_card_conclusions():
    raw = {"dh": ("-92.2", "kJ/mol"), "t": ("298", "K"), "ds": ("-198.7", "J/(mol·K)")}
    assert "Conclusion: spontaneous" in ce.solve_formula("gibbs_hs", "dg", raw).steps
    cell = {"e0": ("-1.1", "V"), "n": ("2", ""), "q": ("1", ""), "t": ("298", "K")}
    assert "Conclusion: nonspontaneous" in ce.solve_formula("nernst", "e", cell).steps


def test_every_card_variable_can_be_solved_for():
    for name, spec in ce.FORMULAS.items():
        if name == "capacity":  # pH and pKa each have two answers
            assert ce.targets(name) == ["beta", "c"]
            continue
        assert ce.targets(name) and set(ce.targets(name)) == {s["key"] for s in spec["slots"]}, name


def test_constants_and_density_units():
    assert "0.082057" in ce.constants_used("density")[0]
    assert "8.3145" in ce.constants_used("nernst")[0] and "96485" in ce.constants_used("nernst")[1]
    assert not ce.constants_used("calorimetry")
    raw = {"d": ("0.001964", "g/mL"), "T": ("273.15", "K"), "p": ("1", "atm")}
    raw = {("t" if k == "T" else k): v for k, v in raw.items()}
    assert ce.solve_formula("density", "mm", raw).value == pytest.approx(44.02, abs=0.05)


def test_real_gas_card_matches_the_engine():
    raw = {"v": ("1", "L"), "n": ("1", "mol"), "t": ("300", "K"), "a": ("3.658", ""), "b": ("0.04286", "")}
    assert ce.solve_formula("vdw", "p", raw).value == pytest.approx(ce.van_der_waals("CO2", 1, 300, v=1))
    assert "volume" in ce.solve_formula("vdw", "p", {**raw, "v": ("0.01", "L")}).error.lower() + "volume"


def test_q_entered_directly():
    from ui.panels import chem_calculators as panel
    form = panel.CALCULATORS["Equilibria"]["Q vs K"][1]
    result = panel.solve_with_work("Q vs K", form, {"q": ("100", ""), "k": ("49", "")})[0]
    assert result.meta["tag"] == "shifts left"
