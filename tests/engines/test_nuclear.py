"""Nuclear decay equations, decay over time and binding energy."""
import pytest

from engines import nuclear

ALPHA, MINUS, PLUS, CAPTURE, GAMMA = nuclear.DECAYS


@pytest.mark.parametrize("parent, mode, daughter", [
    ("U-238", ALPHA, "Th-234"), ("C-14", MINUS, "N-14"), ("F-18", PLUS, "O-18"), ("Be-7", CAPTURE, "Li-7"),
    ("Tc-99m", GAMMA, "Tc-99"), ("Ra-226", ALPHA, "Rn-222"), ("I-131", MINUS, "Xe-131"), ("K-40", CAPTURE, "Ar-40")])
def test_daughters(parent, mode, daughter):
    found = nuclear.decay(parent, mode)
    assert found.daughter.name == daughter
    if mode != GAMMA:
        assert "is listed as decaying this way" in found.note


def test_equations():
    assert nuclear.decay("U-238", ALPHA).equation == "²³⁸₉₂U → ²³⁴₉₀Th + ⁴₂He"
    assert nuclear.decay("C-14", MINUS).equation == "¹⁴₆C → ¹⁴₇N + ⁰₋₁e + ν̄ₑ"
    assert nuclear.decay("Be-7", CAPTURE).equation == "⁷₄Be + ⁰₋₁e → ⁷₃Li + νₑ"


@pytest.mark.parametrize("text", ["U-238", "U238", "238U", "238-U", "uranium-238", " ²³⁸U "])
def test_ways_to_write_a_nuclide(text):
    assert nuclear.read_nuclide(text) == nuclear.Nuclide(92, 238)


@pytest.mark.parametrize("text", ["", "U", "238", "Xx-12", "U-50", "C-999", "u-238"])
def test_bad_nuclides(text):
    with pytest.raises(ValueError):
        nuclear.read_nuclide(text)


def test_unlikely_decays_are_said_to_be_so():
    assert "stable" in nuclear.decay("C-12", MINUS).note
    assert "isn't listed" in nuclear.decay("Ra-226", MINUS).note and "alpha" in nuclear.decay("Ra-226", MINUS).note
    assert "no decay listed" in nuclear.decay("C-21", MINUS).note
    for nuclide, mode in (("H-1", PLUS), ("He-4", ALPHA), ("Og-294", MINUS)):
        with pytest.raises(ValueError):
            nuclear.decay(nuclide, mode)


def test_isotopes():
    found = {i.nuclide.name: i for i in nuclear.isotopes("K")}
    assert found["K-39"].stable and found["K-39"].half_life is None and not found["K-39"].decays
    assert not found["K-40"].stable and found["K-40"].abundance and found["K-40"].decays
    with pytest.raises(ValueError):
        nuclear.isotopes("Xx")


# ---------- over time ----------
def test_half_lives_from_the_table():
    assert nuclear.show_time(nuclear.half_life("U-234")) == "245,500 years"
    assert nuclear.show_time(nuclear.half_life("U-238")) == "4.463 billion years"
    assert all(nuclear.show_time(d).split(" ", 1)[1] in nuclear.DECAY_TIME for d in (1e-12, 1, 100, 1e4, 1e6, 1e9, 1e15, 1e18, 1e21, 1e30))
    assert nuclear.half_life("C-14") == pytest.approx(5700 * nuclear.YEAR)
    assert nuclear.half_life("I-131") == pytest.approx(8.0249 * 86400)
    for bad, words in (("C-12", "stable"), ("C-21", "No half-life"), ("Tc-99m", "ground states"), ("C-60", "isn't in")):
        with pytest.raises(ValueError, match=words):
            nuclear.half_life(bad)


def test_decay_solved_each_way():
    half = nuclear.half_life("C-14")
    numbers = {"half": half, "start": 80.0, "left": 10.0, "time": 3 * half}
    for target, value in numbers.items():
        known = {k: v for k, v in numbers.items() if k != target}
        found, steps = nuclear.decay_solve(target, **known)
        assert found == pytest.approx(value) and steps
    times, amounts = nuclear.decay_curve(half, 80, 3 * half)
    assert amounts[0] == pytest.approx(80) and amounts[-1] == pytest.approx(10) and times[-1] == pytest.approx(3 * half)


@pytest.mark.parametrize("target, known", [
    ("time", dict(half=1, start=1, left=2)), ("left", dict(half=1, start=1, time=1e6)), ("left", dict(half=0, start=1, time=1)),
    ("left", dict(half=1, start=1)), ("half", dict(start=1, left=1, time=1)), ("left", dict(half=1, start=float("inf"), time=1))])
def test_decay_bad_input(target, known):
    with pytest.raises(ValueError):
        nuclear.decay_solve(target, **known)


# ---------- binding energy ----------
@pytest.mark.parametrize("nuclide, total, each", [("He-4", 28.3, 7.07), ("H-2", 2.22, 1.11), ("Fe-56", 492.3, 8.79), ("U-235", 1783.9, 7.59)])
def test_binding(nuclide, total, each):
    found = nuclear.binding(nuclide)
    assert found.total == pytest.approx(total, abs=0.06) and found.per_nucleon == pytest.approx(each, abs=0.006)


def test_binding_edges():
    assert nuclear.binding("H-1").total == 0
    with pytest.raises(ValueError, match="No mass"):
        nuclear.binding("C-60")
