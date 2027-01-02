"""Kinetics: rate laws, half-life, Arrhenius, integrated rate laws, enzymes."""
import pytest

from engines import calc_engine as ce


def test_orders_half_life_and_activation_energy():
    orders, k = ce.rate_law([([0.1, 0.1], 0.002), ([0.2, 0.1], 0.008), ([0.1, 0.2], 0.004)])
    assert orders == [2, 1] and k == pytest.approx(2)
    assert ce.kinetics(1, 0.1, 1.0)["half_life"] == pytest.approx(6.931, abs=0.001)
    ea = ce.arrhenius(1, 300, k2=2, t2=310)["Ea"]
    assert ce.arrhenius(1, 300, t2=310, ea=ea)["k2"] == pytest.approx(2)


def test_rate_arrhenius_and_every_half_life():
    """Rate, Arrhenius and half-lives of all three orders."""
    assert ce.rate_solve("rate", 2, 0, k=2, a=0.1, b=1) == pytest.approx(0.02)
    assert ce.arrhenius(1, 300, t2=310, ea=50)["k2"] > 1
    assert [ce.kinetics(n, 0.1, 1)["half_life"] for n in (0, 1, 2)] == pytest.approx([5, 6.9315, 10], abs=1e-4)


def test_rate_and_arrhenius_solve_both_ways():
    rate = ce.rate_solve("rate", 2, 1, k=2, a=0.1, b=0.2)
    assert ce.rate_solve("a", 2, 1, rate=rate, k=2, b=0.2) == pytest.approx(0.1)
    k = ce.arrhenius_solve("k", a=1e13, ea=75, t=300)
    assert ce.arrhenius_solve("t", k=k, a=1e13, ea=75) == pytest.approx(300)
    ea, a, _ = ce.arrhenius_fit([(300, k), (320, ce.arrhenius_solve("k", a=1e13, ea=75, t=320))])
    assert (ea, a) == pytest.approx((75, 1e13))


def test_integrated_rate_law():
    at = ce.integrated_rate(2, a0=1, k=0.5, t=2)
    assert at == pytest.approx(0.5)
    assert ce.integrated_rate(2, a0=1, at=at, t=2) == pytest.approx(0.5)


def test_enzymes():
    assert ce.michaelis(vmax=10, km=2, s=2) == 5
    assert ce.lineweaver_burk([(2, 5), (4, 20 / 3)])[:2] == pytest.approx((10, 2))


@pytest.mark.parametrize("call", [
    lambda: ce.kinetics(1, 0, 1),
    lambda: ce.rate_solve("a", 0, 1, rate=1, k=1, b=1),
])
def test_edge_cases_raise_value_error(call):
    """Every bad input gives ValueError, never ZeroDivisionError."""
    with pytest.raises(ValueError):
        call()
