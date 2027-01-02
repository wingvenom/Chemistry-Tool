"""Cell potentials away from standard conditions: Nernst, E° with ΔG° and K, concentration cells.

Standard potentials and cells are in engines/potentials.py. Electrolysis is solved by the faraday_* cards
in engines/formula_cards.py.
"""
from __future__ import annotations

import math

from engines.common import FARADAY, LOG_SLOPE, R_J, _positive


def nernst(e_standard: float, n: float, q: float, t: float = 298.15) -> float:
    """Cell potential (V) at temperature t (K): E = E° - (RT/nF) ln Q."""
    _positive(electrons=n, Q=q, T=t)
    return e_standard - R_J * t / (n * FARADAY) * math.log(q)


def nernst_25(e_standard: float, n: float, q: float) -> float:
    """25 °C shortcut: E = E° - (0.05916/n) log10 Q."""
    _positive(electrons=n, Q=q)
    return e_standard - LOG_SLOPE / n * math.log10(q)


def concentration_cell(high: float, low: float, n: float, t: float) -> float:
    _positive(concentrated=high, dilute=low)
    return nernst(0, n, low / high, t)


def dg_from_potential(n: float, e: float) -> float:
    """ΔG° (kJ/mol) = -nFE°."""
    _positive(electrons=n)
    return -n * FARADAY * e / 1000


def potential_from_dg(n: float, dg: float) -> float:
    """E° (V) from ΔG° (kJ/mol)."""
    _positive(electrons=n)
    return -dg * 1000 / (n * FARADAY)


def potential_from_k(n: float, k: float, t: float) -> float:
    """E° = (RT/nF) ln K."""
    _positive(electrons=n, K=k, T=t)
    return R_J * t / (n * FARADAY) * math.log(k)


def k_from_potential(n: float, e: float, t: float) -> float:
    _positive(electrons=n, T=t)
    return math.exp(e * n * FARADAY / (R_J * t))
