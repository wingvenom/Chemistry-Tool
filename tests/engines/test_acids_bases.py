"""Acids and bases: pH, buffers, titration curves, salt solutions, and the cards that show them."""
import pytest

from engines import aqueous
from engines import calc_engine as ce
from engines import phpka


# ---------- pH, buffers and titrations ----------
def test_monoprotic_and_henderson_hasselbalch():
    assert phpka.alpha_fractions(4.76, [4.76]) == pytest.approx([0.5, 0.5])
    assert phpka.ph_from_ratio(4.76, phpka.ratio_for_ph(5.5, 4.76)) == pytest.approx(5.5)


def test_polyprotic():
    parts = phpka.alpha_fractions(7.2, [2.15, 7.2, 12.35])
    assert sum(parts) == pytest.approx(1)
    assert parts[1] == pytest.approx(parts[2])
    assert phpka.alpha_fractions(500, [6.35, 10.33])[-1] == pytest.approx(1)


def test_strong_and_dilution():
    assert phpka.strong_ph(0.01) == pytest.approx(2)
    assert phpka.strong_ph(0.01, "base") == pytest.approx(12)
    assert phpka.strong_ph(1e-10) == pytest.approx(7, abs=0.01)
    assert phpka.diluted_ph(0.1, 0.01, 1.0)[1] == pytest.approx(3)


def test_buffer_region():
    before, after = phpka.buffer_shift(4.76, 0.1, 0.1, 1.0, 0.01, "base")
    assert before == pytest.approx(4.76, abs=0.01)
    assert after - before == pytest.approx(0.087, abs=0.002)
    assert phpka.buffer_capacity(0.2, 4.76, 4.76) == pytest.approx(0.115, abs=0.001)


def test_equivalence_and_beyond():
    """Adding base equal to the acid leaves only the conjugate base; more overwhelms it."""
    assert phpka.buffer_shift(4.76, 0.1, 1e-9, 1.0, 0.1, "base")[1] == pytest.approx(8.88, abs=0.02)
    assert phpka.buffer_shift(4.76, 0.1, 0.1, 1.0, 0.2, "base")[1] == pytest.approx(13, abs=0.01)


@pytest.mark.parametrize("call", [
    lambda: phpka.strong_ph(0), lambda: phpka.strong_ph(-1), lambda: phpka.ph_from_ratio(4, 0),
    lambda: phpka.alpha_fractions(7, [9, 2]), lambda: phpka.diluted_ph(0.1, 2, 1),
    lambda: phpka.buffer_shift(4.76, 0.1, 0.1, 0, 0.01),
])
def test_bad_input(call):
    with pytest.raises(ValueError):
        call()


def _curve(kind, pks, other, other_pks=()):
    analyte = phpka.Solution(kind, 0.1, pks)
    return analyte, phpka.titration_curve(analyte, phpka.Solution(other, 0.1, other_pks), 25)


@pytest.mark.parametrize("args, ph", [
    (("acid", (), "base"), 7.0), (("base", (), "acid"), 7.0), (("acid", (4.76,), "base"), 8.73),
    (("base", (4.75,), "acid"), 5.28), (("acid", (4.76,), "base", (4.75,)), 7.0),
])
def test_equivalence_points(args, ph):
    curve = _curve(*args)[1]
    assert curve.equivalence[0].volume == pytest.approx(25)
    assert curve.equivalence[0].ph == pytest.approx(ph, abs=0.02)


def test_half_equivalence_and_polyprotic():
    analyte, curve = _curve("acid", (4.76,), "base")
    assert curve.half[0].ph == pytest.approx(4.76, abs=0.02)
    assert "Half-equivalence" in phpka.titration_region(curve, analyte, 12.5)
    triprotic = _curve("acid", (2.15, 7.2, 12.35), "base")[1]
    assert [p.volume for p in triprotic.equivalence] == pytest.approx([25, 50, 75])
    assert [p.sharp for p in triprotic.equivalence] == [True, True, False]
    carbonate = _curve("base", (3.67, 7.65), "acid")[1]
    assert carbonate.phs[0] > 11 > carbonate.equivalence[0].ph > 8 > carbonate.equivalence[1].ph


def test_titration_rejects_two_acids():
    with pytest.raises(ValueError):
        _curve("acid", (), "acid")


# ---------- salt solutions ----------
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


# ---------- the fraction cards agree with the pH engine ----------
def solve(formula, target, **values):
    result = ce.solve_formula(formula, target, {k: (str(v), "") for k, v in values.items()})
    assert not result.error and not result.bad, result
    return result.value


def test_ph_values_match_the_ph_engine():
    assert solve("strong_acid", "ph", c=1e-8, n=1) == pytest.approx(phpka.strong_ph(1e-8))
    assert solve("strong_base", "ph", c=0.01, n=2) == pytest.approx(phpka.strong_ph(0.01, "base", 2))
    assert solve("weak_base", "ph", k=1.8e-5, c=0.1) == pytest.approx(phpka.weak_ph_poh(1.8e-5, 0.1, "base")[0])
    assert solve("alpha_base", "f", ph=5, pk=4.76) == pytest.approx(phpka.alpha_fractions(5, [4.76])[1])
    assert solve("capacity", "beta", c=0.2, ph=5, pk=4.76) == pytest.approx(phpka.buffer_capacity(0.2, 4.76, 5))


def test_drift_and_buffer_prep_match():
    exact = phpka.buffer_shift(4.76, 0.1, 0.1, 1.0, 0.01, "base")[1]
    assert solve("drift_base", "ph", pk=4.76, a=0.1, ha=0.1, add=0.01) == pytest.approx(exact, abs=0.01)
    prep = ce.buffer_prep(5, 4.76, 0.1, 1, 60.05, 82.03)
    assert solve("buffer_acid", "mass", c=0.1, v=1, mm=60.05, ph=5, pk=4.76) == pytest.approx(prep.acid.grams)
    assert solve("buffer_base", "mass", c=0.1, v=1, mm=82.03, ph=5, pk=4.76) == pytest.approx(prep.base.grams)


def test_impossible_inputs_give_a_message():
    raw = {"pk": ("4.76", ""), "a": ("0.1", ""), "ha": ("0.1", ""), "add": ("0.5", "")}
    assert ce.solve_formula("drift_base", "ph", raw).error
