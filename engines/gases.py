"""Gases: ideal and van der Waals equations, partial pressures. Units: atm, L, mol, K."""
from __future__ import annotations

from engines.common import R, _positive


def ideal_gas(p: float | None = None, v: float | None = None,
              n: float | None = None, t: float | None = None) -> dict[str, float]:
    """PV = nRT (atm, L, mol, K): leave exactly one value as None."""
    values = {"p": p, "v": v, "n": n, "t": t}
    missing = [k for k, x in values.items() if x is None]
    if len(missing) != 1:
        raise ValueError("Leave exactly one of P, V, n, T blank.")
    _positive(**{k: x for k, x in values.items() if x is not None})
    key = missing[0]
    values[key] = {"p": lambda: n * R * t / v, "v": lambda: n * R * t / p,
                   "n": lambda: p * v / (R * t), "t": lambda: p * v / (n * R)}[key]()
    return values


VDW = {"He": (0.0346, 0.0238), "H2": (0.2453, 0.02651), "N2": (1.370, 0.0387),
       "O2": (1.382, 0.03186), "CO2": (3.658, 0.04286), "CH4": (2.300, 0.04301),
       "NH3": (4.225, 0.03707), "H2O": (5.537, 0.03049), "Ar": (1.355, 0.0320)}  # L²·atm/mol², L/mol


def van_der_waals(gas: str, n: float, t: float, p: float | None = None,
                  v: float | None = None) -> float:
    """Pressure (atm) if p is None, otherwise gas volume (L)."""
    a, b = VDW[gas]
    _positive(moles=n, T=t)

    def pressure(volume):
        return n * R * t / (volume - n * b) - a * n * n / volume ** 2

    if p is None:
        if v <= n * b:
            raise ValueError("Volume is smaller than the molecules themselves.")
        return pressure(v)
    _positive(P=p)
    volume = n * R * t / p + n * b
    for _ in range(100):
        h = volume * 1e-7
        step = (pressure(volume) - p) / ((pressure(volume + h) - pressure(volume)) / h)
        volume -= step
        if volume <= n * b:
            raise ValueError("No gas-phase volume found (the gas may condense here).")
        if abs(step) < 1e-10 * volume:
            return volume
    raise ValueError("No gas-phase volume found (the gas may condense here).")


def partial_pressures(moles: dict[str, float], total: float) -> dict[str, tuple[float, float]]:
    """{gas: (mole fraction, partial pressure)} by Dalton's law."""
    _positive(total_pressure=total, **moles)
    everything = sum(moles.values())
    return {gas: (n / everything, n / everything * total) for gas, n in moles.items()}
