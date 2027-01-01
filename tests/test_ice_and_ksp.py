import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import calc_engine as ce  # noqa: E402

HI = ("H2(g) + I2(g)", "HI(g)")
START = {"H2(g)": "1", "I2(g)": "1"}


def test_ice_columns_follow_the_reaction():
    assert [c.change for c in ce.ice_columns("N2(g) + H2(g)", "NH3(g)")] == ["−x", "−3x", "+2x"]
    assert ce.ice_columns("CaCO3(s)", "CaO(s) + CO2(g)")[0].change == "—"


def test_ice_both_directions():
    forward = ce.ice_problem(*HI, START, {}, "49")
    assert float(forward.equilibrium["HI(g)"]) == pytest.approx(14 / 9, abs=1e-4)
    back = ce.ice_problem(*HI, START, {"HI(g)": "1.5556"})
    assert float(back.k) == pytest.approx(49, rel=1e-2)


def test_ice_errors():
    assert ce.ice_problem(*HI, START, {}).bad == (("K", ""),)
    assert ("I", "H2(g)") in ce.ice_problem(*HI, {"H2(g)": "-1"}, {}, "2").bad
    assert "negative" in ce.ice_problem(*HI, START, {"HI(g)": "5"}).error


def test_ksp_card_every_direction():
    key = ce.ksp_card("CaF2")
    raw = {"s": ("2e-4", "M"), "cc": ("0.01", "M"), "ca": ("0", "M")}
    ksp = ce.solve_formula(key, "ksp", raw).value
    assert ksp == pytest.approx((0.01 + 2e-4) * (4e-4) ** 2)
    raw["ksp"] = (repr(ksp), "")
    for target, expected in (("s", 2e-4), ("cc", 0.01)):
        assert ce.solve_formula(key, target, raw).value == pytest.approx(expected, rel=1e-6)
    assert ce.solve_formula(key, "ca", raw).value == pytest.approx(0, abs=1e-8)


def test_widgets_build_and_calculate():
    tk = pytest.importorskip("tkinter")
    from ui.widgets.ice_table import IceTable
    from ui.widgets.fraction_card import SolubilityCard
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    table = IceTable(root)
    for species in START:
        table.initial[species].insert(0, "1")
    table.k.insert(0, "49")
    table.calculate()
    assert table.shown["HI(g)"][1].cget("text").startswith("= 1.55")
    table.sides[0].delete(0, "end")
    table.sides[0].insert(0, "N2(g) + H2(g)")
    table.sides[1].delete(0, "end")
    table.sides[1].insert(0, "NH3(g)")
    table.build()
    assert list(table.initial) == ["N2(g)", "H2(g)", "NH3(g)"]
    card = SolubilityCard(root)
    card.salt.delete(0, "end")
    card.salt.insert(0, "AgCl")
    card.use_salt()
    assert card.formula == "ksp:AgCl"
    root.destroy()


def test_ice_uses_the_quadratic_formula():
    nu = {"H2(g)": -1, "I2(g)": -1, "HI(g)": 2}
    a, b, c, roots = ce.ice_quadratic(nu, {"H2(g)": 1, "I2(g)": 1, "HI(g)": 0}, 49)
    assert (a, b, c) == (-45, 98, -49)
    assert min(roots) == pytest.approx(7 / 9)
    assert ce.ice_quadratic({"N2": -1, "H2": -3, "NH3": 2}, {"N2": 1, "H2": 1, "NH3": 0}, 5) is None
    work = ce.ice_problem(*HI, START, {}, "49").work
    assert ("head", "Quadratic formula") in work


def test_very_small_k_is_not_lost_to_rounding():
    table = ce.ice_table("N2O4(g) -> NO2(g)", {"N2O4": 1}, 1e-20)
    assert table["NO2(g)"][2] == pytest.approx(1e-10, rel=1e-6)
