"""Salt pH, percent composition, solubility with pH or a complex ion, extraction and optical rotation."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import aqueous, calc_engine as ce, lab_engine  # noqa: E402

ACID, BASE = aqueous.STRONG_ACID, aqueous.STRONG_BASE


@pytest.mark.parametrize("acid, base, ion, ph, verdict", [
    ("CH3COOH", BASE, "", 8.87, "basic"), (ACID, "NH3", "", 5.13, "acidic"), (ACID, BASE, "", 7.00, "neutral"),
    ("CH3COOH", "NH3", "", 7.00, "very nearly neutral"), ("HF", "NH3", "", 6.23, "acidic"), ("HCN", "NH3", "", 9.28, "basic"),
    ("H2CO3", BASE, "HCO3^-", 8.35, "basic"), ("H2CO3", BASE, "CO3^2-", 11.65, "basic"), ("H3PO4", BASE, "H2PO4^-", 4.68, "acidic")])
def test_salt_ph(acid, base, ion, ph, verdict):
    found = aqueous.salt_ph(acid, base, 0.10, ion)
    assert round(found.value, 2) == ph and found.verdict == verdict
    assert "react" in " ".join(found.steps) or "H+" in " ".join(found.steps)


def test_salt_ph_with_your_own_constants():
    assert aqueous.salt_ph(aqueous.OWN_ACID, BASE, 0.10, ka="1.8e-5").value == pytest.approx(8.87, abs=0.005)
    assert aqueous.salt_ph(ACID, aqueous.OWN_BASE, 0.10, kb="1.8e-5").value == pytest.approx(5.13, abs=0.005)
    assert aqueous.salt_ph("CH3COOH", BASE, 1e-9).value == pytest.approx(7, abs=0.01)  # water decides when very dilute
    for ka, words in (("", "Type Ka"), ("abc", "not a number"), ("-1", "above zero"), ("1e-9, 1e-3", "largest first")):
        with pytest.raises(ValueError, match=words):
            aqueous.salt_ph(aqueous.OWN_ACID, BASE, 0.1, ka=ka)


def test_percent_composition():
    water = {el: round(p, 2) for el, _, _, p in ce.percent_composition("H2O")}
    assert water == {"H": 11.19, "O": 88.81}
    rows = ce.percent_composition("CuSO4·5H2O")
    assert sum(r[3] for r in rows) == pytest.approx(100)
    back = ce.empirical_formula({el: p for el, _, _, p in ce.percent_composition("C6H12O6")}, percent=True)
    assert back.formula == "CH2O"


def test_hydroxides_at_a_fixed_ph():
    assert aqueous.hydroxide_solubility("Mg(OH)2", 5.6e-12, 9).value == pytest.approx(0.056)
    assert "All of it dissolves" in aqueous.hydroxide_solubility("Mg(OH)2", 5.6e-12, 4).answer
    assert any("complex ion" in s for s in aqueous.hydroxide_solubility("Al(OH)3", 1e-33, 11).steps)
    with pytest.raises(ValueError, match="weak acid"):
        aqueous.hydroxide_solubility("CaF2", 1e-11, 9)


def test_salts_of_weak_acids():
    found = aqueous.weak_salt_solubility("CaF2", 3.9e-11, 2).value
    h, ka = 1e-2, 6.4e-4
    assert found * (2 * found * ka / (ka + h)) ** 2 == pytest.approx(3.9e-11)
    plain = ce.molar_solubility(3.9e-11, 1, 2)
    assert aqueous.weak_salt_solubility("CaF2", 3.9e-11, 12).value == pytest.approx(plain, rel=1e-3)
    assert aqueous.weak_salt_solubility("AgCl", 1.8e-10, 1).value == pytest.approx(1.8e-10 ** 0.5)
    with pytest.raises(ValueError, match="Type the pKa"):
        aqueous.weak_salt_solubility("BaCrO4", 2e-10, 3)
    assert aqueous.weak_salt_solubility("BaCrO4", 2e-10, 3, "6.5").value > 1e-4


@pytest.mark.parametrize("formula, parts", [("Ca3(PO4)2", ("Ca^2+", 3, "PO4^3-", 2)), ("Ag2CO3", ("Ag^+", 2, "CO3^2-", 1)),
                                            ("Hg2Cl2", ("Hg2^2+", 1, "Cl^-", 2)), ("Fe(OH)3", ("Fe^3+", 1, "OH^-", 3))])
def test_salts_are_split(formula, parts):
    solid = aqueous.read_solid(formula)
    assert (solid.cation, solid.m, solid.negative, solid.n) == parts


def test_complex_ion():
    found = aqueous.complex_solubility("AgCl", 1.8e-10, "NH3", 1.0, 1.7e7, 2)
    assert found.value == pytest.approx(0.050, abs=5e-4)
    assert aqueous.complex_solubility("AgCl", 1.8e-10, "NH3", 1.0).value == found.value  # from the table
    s = aqueous.complex_solubility("Ag2CO3", 8.2e-12, "NH3", 0.5).value
    left = 0.5 - 4 * s
    free = 2 * s / (1 + 1.7e7 * left ** 2)
    assert free ** 2 * s == pytest.approx(8.2e-12, rel=1e-2)
    for ligand, kf, words in (("Cl-", None, "own ion"), ("S2O3^2-", None, "no complex"), ("NH3", 1e7, "both"), ("", None, "Type the ligand")):
        with pytest.raises(ValueError, match=words):
            aqueous.complex_solubility("AgCl", 1.8e-10, ligand, 1.0, kf)


def test_extraction():
    found = lab_engine.extraction(4, 0.1, 0.1, 2)
    assert found.left_one == pytest.approx(0.20) and found.left == pytest.approx(1 / 9)
    assert "20 % left" in found.answer and "11.1 % left" in found.answer and len(found.table) == 3
    for bad in ((0, 1, 1, 1), (1, 1, 1, 0), (1, 1, 1, 2.5), (1, 1, 1, float("nan")), (1, 1, 1, 1, -1)):
        with pytest.raises(ValueError):
            lab_engine.extraction(*bad)


def test_rotation_and_ee():
    assert ce.enantiomeric_excess(6.76, 13.52) == (50, 75)
    assert ce.enantiomeric_excess(-6.76, 13.52) == (-50, 75)
    with pytest.raises(ValueError, match="more than the pure"):
        ce.enantiomeric_excess(20, 13.52)
    raw = {"obs": ("-1.352", "°"), "l": ("10.00", "cm"), "c": ("0.1000", "g/mL"), "sr": ("", "°")}
    assert ce.solve_formula("rotation", "sr", raw).rounded == "-13.52"


# ---------- panels ----------
@pytest.fixture(params=["360x640", "498x900"])
def root(request):
    tk = pytest.importorskip("tkinter")
    try:
        made = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    made.geometry(request.param)
    yield made
    made.destroy()


def press(frame, text):
    {b.cget("text"): b for b in frame.winfo_children()}[text].invoke()


def test_salt_card(root):
    from test_examples import overlaps
    from test_nothing_cut_off import cut_off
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

    from test_nothing_cut_off import cut_off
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
