"""Bench maths against hand-worked or published values. No window needed."""
import ast
import math
import pathlib
import sys

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from engines import lab_engine as lab  # noqa: E402


@pytest.mark.parametrize("name", ["lab_engine", "table_import", "safety"])
def test_engines_do_not_use_tkinter(name):
    tree = ast.parse((ROOT / "engines" / f"{name}.py").read_text(encoding="utf-8"))
    found = {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert "tkinter" not in found


@pytest.mark.parametrize("quantity, value, unit, other, expected", [
    ("Mass", 1, "lb", "g", 453.59237), ("Volume", 1, "US gal", "L", 3.785411784),
    ("Temperature", 25, "°C", "K", 298.15), ("Temperature", 212, "°F", "°C", 100),
    ("Temperature", -40, "°C", "°F", -40), ("Pressure", 1, "atm", "torr", 760),
    ("Pressure", 1, "atm", "psi", 14.695949), ("Energy", 1, "kcal", "kJ", 4.184),
    ("Molecular energy", 1, "eV", "cm⁻¹", 8065.544), ("Molecular energy", 1, "Hartree", "eV", 27.211386),
    ("Molecular energy", 1, "Hartree", "kcal/mol", 627.5095), ("Length", 1, "nm", "Å", 10), ("Time", 1, "h", "min", 60)])
def test_units(quantity, value, unit, other, expected):
    assert lab.convert(quantity, value, unit)[other] == pytest.approx(expected, rel=1e-6, abs=1e-9)


def test_units_go_there_and_back():
    for quantity, units in lab.UNITS.items():
        for unit in units:
            for other, value in lab.convert(quantity, 300, unit).items():
                assert lab.convert(quantity, value, other)[unit] == pytest.approx(300, rel=1e-9)


def test_absolute_zero():
    assert lab.convert("Temperature", -273.15, "°C")["K"] == pytest.approx(0, abs=1e-9)
    with pytest.raises(ValueError):
        lab.convert("Temperature", -300, "°C")


def test_concentration():
    found = lab.convert_concentration(0.9, "% w/v", 58.44)  # normal saline
    assert found["mM"] == pytest.approx(154.0, abs=0.1) and found["mg/mL"] == pytest.approx(9)
    assert "mg/mL" not in lab.convert_concentration(1, "M")
    assert lab.convert_concentration(1, "ppm (mg/L)")["ppb (µg/L)"] == pytest.approx(1000)
    assert lab.molar_mass_of("NaCl") == pytest.approx(58.44, abs=0.01) and lab.molar_mass_of("18.02") == 18.02


def test_propagation_matches_the_textbook_rules():
    total = lab.propagate("a + b - c", {"a": (1.76, .03), "b": (1.89, .02), "c": (.59, .02)})
    assert (total.value, total.uncertainty) == (pytest.approx(3.06), pytest.approx(.0412, abs=1e-4))
    ratio = lab.propagate("a*b/c", {"a": (1.76, .03), "b": (1.89, .02), "c": (.59, .02)})
    assert ratio.value == pytest.approx(5.638, abs=1e-3) and ratio.uncertainty / ratio.value == pytest.approx(.0395, abs=5e-4)
    assert sum(ratio.shares.values()) == pytest.approx(100)
    # a repeated name is one measurement, not two independent ones
    assert lab.propagate("x - x", {"x": (5, 1)}).uncertainty == 0
    assert lab.propagate("x*x", {"x": (5, .1)}).uncertainty == pytest.approx(1.0)


@pytest.mark.parametrize("formula", ["sqrt(x)*y", "ln(x)+y^2", "log(x)/y", "exp(x/y)", "x^y", "abs(-x)*y", "2^x", "-x+pi*y"])
def test_propagation_derivatives(formula):
    at, u, h = {"x": 2.3, "y": 1.7}, {"x": .01, "y": .02}, 1e-6
    f = lambda **v: lab.propagate(formula, {k: (x, 0) for k, x in v.items()}).value
    slopes = {k: (f(**{**at, k: at[k] + h}) - f(**{**at, k: at[k] - h})) / (2 * h) for k in at}
    expected = math.sqrt(sum((slopes[k] * u[k]) ** 2 for k in at))
    assert lab.propagate(formula, {k: (at[k], u[k]) for k in at}).uncertainty == pytest.approx(expected, rel=1e-5)


@pytest.mark.parametrize("bad", ["__import__('os')", "x.real", "x if x else 1", "[1]", "x(1)", "", "2x", "9**9**9**9",
                                 "1/0", "ln(0-1)", "sqrt(0-4)", "(0-8)^0.5", "'a'*3", "True+1", "x" * 500, "1e999"])
def test_formulas_only_do_arithmetic(bad):
    with pytest.raises(ValueError):
        lab.propagate(bad, {"x": (1.0, 0.1)})


def test_variables_keep_their_order():
    assert lab.variables("m/(M*V) + sqrt(m)*pi") == ["m", "M", "V"]


@pytest.mark.parametrize("value, u, text", [
    (12.3456, 0.0234, "12.35 ± 0.02"), (5.638, 0.1234, "5.64 ± 0.12"), (100, 0, "100"),
    (9.99, 0.0961, "9.99 ± 0.10"), (123456789, 4000, "(1.23457 ± 0.00004) × 10^8"),
    (1500, 30, "(1.50 ± 0.03) × 10^3"), (0.0000123, 0.0000004, "(1.23 ± 0.04) × 10^-5"), (-3.2, 0.5, "-3.2 ± 0.5")])
def test_plus_minus(value, u, text):
    assert lab.plus_minus(value, u) == text


@pytest.mark.parametrize("expression, answer", [
    ("12.11 + 18.0 + 1.013", "31.1"), ("4.56 * 1.4", "6.4"), ("2.50 / 1.2", "2.1"), ("100.0 - 99.8", "0.2"),
    ("(25.68 - 24.1) / 3.000", "0.53"), ("6.022e23 * 2.0", "1.2 × 10^24"), ("2! * 1.008", "2.016"),
    ("log(1.0e-3)", "-3.00"), ("1.005 * 1.00", "1.01"), ("sqrt(4.00)", "2.00"), ("150 + 2.5", "1.5 × 10^2"),
    ("5.0 * 20.0", "1.0 × 10^2"), ("3.0^2", "9.0"), ("1.23 - 1.23", "0.00"), ("2! + 3!", "5")])
def test_sig_fig_arithmetic(expression, answer):
    assert lab.sig_fig_arithmetic(expression).text == answer


@pytest.mark.parametrize("bad", ["", "abc", "1/0", "log(-1)", "0x10*2", "2.0^0.5", "__import__('os')", "1_000+1", "1e9999*2"])
def test_sig_fig_arithmetic_refuses(bad):
    with pytest.raises(ValueError):
        lab.sig_fig_arithmetic(bad)


@pytest.mark.parametrize("text, n, answer", [("0.0045678", 3, "0.00457"), ("1234.5", 2, "1.2 × 10^3"),
                                             ("9.996", 3, "10.0"), ("2.5", 1, "3"), ("1500", 4, "1.500 × 10^3"),
                                             ("99.96", 3, "1.00 × 10^2")])
def test_round_figures(text, n, answer):
    assert lab.round_figures(text, n) == answer


def test_concentrated_acid():
    assert lab.concentrated_molarity(37, 1.19, 36.46) == pytest.approx(12.08, abs=.01)  # the usual "12 M" HCl
    assert lab.concentrated_molarity(98, 1.84, 98.08) == pytest.approx(18.4, abs=.05)
    assert lab.volume_from_stock(12.08, 1, .5) == pytest.approx(.0414, abs=1e-4)
    with pytest.raises(ValueError):
        lab.volume_from_stock(1, 2, 1)


def test_green_metrics():
    assert lab.atom_economy("C2H4 + H2 -> C2H6", "C2H6") == pytest.approx(100)
    # bromoethane + hydroxide -> ethanol + bromide, worked from molar masses
    assert lab.atom_economy("C2H5Br + NaOH -> C2H5OH + NaBr", "C2H5OH") == pytest.approx(46.07 / 148.96 * 100, abs=.1)
    assert lab.e_factor(100, 20) == 4


def test_reagent_table():
    acid = lab.Reagent("salicylic acid", 138.12, 2.0, "g")
    anhydride = lab.Reagent("acetic anhydride", 102.09, 5.0, "mL", 1, 1.082)
    rows = lab.reagent_table([acid, anhydride])
    assert rows[0].mmol == pytest.approx(14.48, abs=.01) and rows[0].limiting and not rows[1].limiting
    assert rows[1].mmol == pytest.approx(52.99, abs=.01) and rows[1].equiv == pytest.approx(3.66, abs=.01)
    assert lab.theoretical_mg(rows, [acid, anhydride], 180.16) == pytest.approx(2608.8, abs=1)
    two = [lab.Reagent("A", 100, 10, "mmol"), lab.Reagent("B", 50, 1.5, "equiv", 2)]  # needs 2 B per A
    rows = lab.reagent_table(two)
    assert rows[1].limiting and rows[1].mmol == 15 and rows[1].mg == 750
    assert lab.theoretical_mg(rows, two, 200) == pytest.approx(1500)
    for bad in ([], [lab.Reagent("A", 1, 1, "equiv")], [lab.Reagent("A", 1, 1, "mL")], [lab.Reagent("A", 1, 0, "g")]):
        with pytest.raises(ValueError):
            lab.reagent_table(bad)


@pytest.mark.parametrize("confidence, df, t", [(.95, 1, 12.706), (.95, 4, 2.776), (.95, 10, 2.228), (.99, 5, 4.032),
                                               (.90, 20, 1.725), (.95, 1000, 1.962), (.999, 3, 12.924)])
def test_t_table(confidence, df, t):
    assert lab.t_critical(confidence, df) == pytest.approx(t, abs=6e-4)


def test_summary():
    s = lab.summarize([12.6, 11.9, 13.0, 12.7, 12.5])
    assert s.mean == pytest.approx(12.54) and s.sd == pytest.approx(.4037, abs=1e-4)
    assert s.half_width == pytest.approx(.5013, abs=5e-4)
    assert lab.summarize([-1, 1]).rsd is None
    with pytest.raises(ValueError):
        lab.summarize([1])


def test_outliers():
    q = lab.q_test([.189, .167, .187, .183, .186, .182, .181, .184, .181, .177], .90)
    assert q.suspect == .167 and q.statistic == pytest.approx(.455, abs=1e-3) and q.critical == .412 and q.outlier
    # two-sided critical values from published Grubbs tables
    for n, critical in ((3, 1.1543), (5, 1.7150), (10, 2.2900), (20, 2.7082)):
        values = list(np.linspace(0, 1, n))
        assert lab.grubbs_test(values).critical == pytest.approx(critical, abs=6e-4)
    assert lab.grubbs_test([5, 5.1, 4.9, 5, 9]).suspect == 9
    with pytest.raises(ValueError):
        lab.grubbs_test([3, 3, 3])


def test_t_tests():
    # expected values from scipy.stats.ttest_ind(equal_var=False)
    found = lab.t_test_welch([27.5, 21.0, 19.0, 23.6, 17.0, 17.9], [27.1, 22.0, 20.8, 23.4, 23.5, 25.8])
    assert (found.t, found.df, found.p) == pytest.approx((-1.4718996, 8.1052902, .1787798), rel=1e-6)
    paired = lab.t_test_paired([1, 2, 3, 4], [1.1, 2.3, 2.9, 4.4])
    assert paired.df == 3 and paired.difference == pytest.approx(-.175)
    assert lab.t_test_known([10, 11, 9, 10], 10).p == pytest.approx(1)
    for call in (lambda: lab.t_test_paired([1, 2], [1]), lambda: lab.t_test_welch([1, 1], [2, 2])):
        with pytest.raises(ValueError):
            call()


def test_calibration():
    x, y = [0, 2, 4, 6, 8, 10, 12], [2.1, 5.0, 9.0, 12.6, 17.3, 21.0, 24.7]  # Miller & Miller, fluorescein
    line = lab.calibrate(x, y)
    assert line.slope == pytest.approx(1.93, abs=.005) and line.intercept == pytest.approx(1.52, abs=.005)
    assert line.s_yx == pytest.approx(.4329, abs=5e-4) and math.sqrt(line.r2) == pytest.approx(.9989, abs=1e-4)
    assert line.se_slope == pytest.approx(.0409, abs=1e-4) and line.se_intercept == pytest.approx(.2949, abs=2e-4)
    one = lab.read_unknown(line, [13.5])
    assert one.concentration == pytest.approx(6.21, abs=.01) and one.sd == pytest.approx(.24, abs=.005)
    assert one.half_width == pytest.approx(.62, abs=.01) and one.in_range
    assert lab.read_unknown(line, [13.5], 10).concentration == pytest.approx(62.1, abs=.1)
    assert lab.read_unknown(line, [13.5] * 4).sd < one.sd and not lab.read_unknown(line, [40]).in_range
    assert line.lod() == pytest.approx(3.3 * line.s_yx / line.slope) and line.loq(.1) == pytest.approx(1 / line.slope)
    for bad in (([1, 2], [1, 2]), ([1, 1, 1], [1, 2, 3]), ([1, 2, 3], [5, 5, 5])):
        with pytest.raises(ValueError):
            lab.calibrate(*bad)


def test_fits_recover_known_curves():
    x = np.linspace(1, 10, 25)
    for kind, y, expected in (("Linear", 2 * x - 3, (2, -3)), ("Quadratic", x ** 2 - 4 * x + 1, (1, -4, 1)),
                              ("Exponential", 5 * np.exp(-.3 * x), (5, -.3)), ("Power", 2 * x ** 1.5, (2, 1.5)),
                              ("Exponential", -5 * np.exp(.3 * x), (-5, .3))):
        fit = lab.fit_curve(kind, x, y)
        assert fit.parameters == pytest.approx(expected, rel=1e-5) and fit.r2 == pytest.approx(1)
        assert fit(x) == pytest.approx(y)
    wide = lab.fit_curve("Quadratic", x + 1e5, x ** 2)
    assert wide.r2 == pytest.approx(1, abs=1e-6)


def test_exponential_fit_is_least_squares_on_y():
    rng = np.random.default_rng(1)
    x = np.linspace(0, 8, 40)
    y = 10 * np.exp(-.5 * x) + rng.normal(0, .15, 40) + .6
    fit = lab.fit_curve("Exponential", x, y)
    cost = lambda a, b: ((y - a * np.exp(b * x)) ** 2).sum()
    a, b = fit.parameters
    assert all(cost(a, b) <= cost(a * i, b * j) for i in (.99, 1, 1.01) for j in (.99, 1, 1.01))


def test_fits_refuse_impossible_data():
    for kind, x, y in (("Power", [0, 1, 2], [1, 2, 3]), ("Exponential", [1, 2, 3], [1, -1, 2]),
                       ("Linear", [1, 1, 1], [1, 2, 3]), ("Linear", [1, 2], [1, 2]), ("Quadratic", [1, 2, 2, 1], [1, 2, 3, 4])):
        with pytest.raises(ValueError):
            lab.fit_curve(kind, x, y)


def test_peaks_and_area():
    x = np.linspace(0, 20, 2001)
    gauss = lambda c, h, s: h * np.exp(-(x - c) ** 2 / (2 * s * s))
    y = gauss(5, 1, .5) + gauss(12, .4, 1) + .1
    peaks = lab.find_peaks(x[::-1], y[::-1])  # order must not matter
    assert [p.x for p in peaks] == pytest.approx([5, 12], abs=.02)
    assert peaks[0].width == pytest.approx(2.3548 * .5, abs=.01) and peaks[1].prominence == pytest.approx(.4, abs=.001)
    assert lab.area_under(x, y, 2, 8) == pytest.approx(.5 * math.sqrt(2 * math.pi), rel=2e-3)
    assert lab.area_under(x, np.ones_like(x), 3, 5, baseline=False) == pytest.approx(2)
    assert lab.find_peaks([1, 2, 3], [1, 1, 1]) == [] and lab.find_peaks([1, 2, 3, 4], [0, 1, 1, 0])[0].y == 1
    with pytest.raises(ValueError):
        lab.area_under(x, y, 30, 40)


# ---------- areas and slopes on a graph ----------
def test_integrate():
    x = np.linspace(0, 4, 401)
    got = lab.integrate(x, x + 1, 3, 1, "zero")
    assert (got.low, got.high, got.base) == (1, 3, (0, 0)) and got.area == pytest.approx(6)
    assert lab.integrate(x, x + 1, 1, 3).area == pytest.approx(0)
    assert lab.integrate(x[::-1], 1 - x[::-1], -5, 99, "zero").area == pytest.approx(-4)
    with pytest.raises(ValueError):
        lab.integrate(x, x, 8, 9)


def test_peak_limits_stop_at_the_valley_and_at_the_tail():
    x = np.linspace(0, 100, 2001)
    y = np.exp(-(x - 30) ** 2 / 8) + np.exp(-(x - 37) ** 2 / 8) + .5 * np.exp(-(x - 80) ** 2 / 8)
    a, b, c = lab.peak_limits(x, y)
    assert a[1] == b[0] == pytest.approx(33.5, abs=.1)
    assert 15 < a[0] < 25 and 42 < b[1] < 52 and 68 < c[0] < 76
    assert lab.integrate(x, y, *c).area == pytest.approx(.5 * (8 * np.pi) ** .5, rel=.01)
    assert lab.peak_limits(x, x) == []


def test_slopes():
    x = np.array([0, .5, 2, 3, 5, 6, 9.])
    for at in (0, 1.3, 5, 9):  # exact for a parabola, however the points are spaced, ends included
        assert lab.slope_at(x, 1e6 + 3 * x ** 2 - x, at, 5).slope == pytest.approx(6 * at - 1, abs=1e-6)
    fine = np.linspace(0, 3, 301)
    assert lab.slope_at(fine[::-1], np.sin(fine[::-1]), 1).slope == pytest.approx(np.cos(1), abs=1e-4)
    got = lab.slope_between(x, 2 * x + 1, 5, 2)
    assert (got.low, got.high, got.y_low, got.y_high, got.slope) == (2, 5, 5, 11, 2)
    assert lab.slope_between([0, 0, 1, 1], [0, 2, 4, 6], 0, 1).slope == 4  # replicates are averaged
    for bad in (lambda: lab.slope_at(x, x, 10), lambda: lab.slope_between(x, x, 2, 2), lambda: lab.slope_at([1, 1, 2], [1, 2, 3], 1)):
        with pytest.raises(ValueError):
            bad()


def test_doubles_back():
    out = np.linspace(-1, 1, 50)
    assert lab.doubles_back(np.concatenate([out, out[::-1]]))
    assert not lab.doubles_back(out) and not lab.doubles_back(out[::-1])
    assert not lab.doubles_back(np.random.default_rng(1).random(200))
