import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import phpka  # noqa: E402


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
