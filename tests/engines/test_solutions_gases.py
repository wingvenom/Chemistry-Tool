"""Solutions and Gases: dilution, solution and buffer prep, ideal and real gases."""
import pytest

from engines import calc_engine as ce


def test_solutions():
    assert ce.solve_dilution(c1=10, c2=1, v2=0.5)["v1"] == pytest.approx(0.05)
    with pytest.raises(ValueError):
        ce.solve_dilution(c1=1, v1=1)
    with pytest.raises(ValueError):
        ce.solve_dilution(c1=1, v1=2, v2=1)
    assert ce.mass_for_solution(0.5, 0.25, 58.44) == pytest.approx(7.305)
    buffer = ce.buffer_prep(4.76, 4.76, 0.1, 1.0, 60.05, 82.03)
    assert buffer.acid.moles == pytest.approx(0.05) == buffer.base.moles


def test_serial_dilution():
    steps = ce.serial_dilution(1.0, 10, 3, 1.0)
    assert [s.concentration for s in steps] == pytest.approx([0.1, 0.01, 0.001])
    assert (steps[0].transfer, steps[0].diluent) == pytest.approx((0.1, 0.9))


def test_ideal_gas():
    assert ce.ideal_gas(p=1, n=1, t=273.15)["v"] == pytest.approx(22.414, abs=0.001)


def test_van_der_waals_both_ways():
    p = ce.van_der_waals("CO2", 1, 300, v=1)
    assert ce.van_der_waals("CO2", 1, 300, p=p) == pytest.approx(1)
