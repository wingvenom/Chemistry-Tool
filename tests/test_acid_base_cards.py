"""The acid-base fraction cards agree with engines/phpka.py."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import calc_engine as ce  # noqa: E402
from engines import phpka  # noqa: E402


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
