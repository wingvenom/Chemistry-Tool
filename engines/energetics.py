"""Free energy, enthalpy and internal energy. Hess's law and bond energies are in engines/thermo.py."""
from __future__ import annotations

import math

from engines.common import R_J, _positive


def gibbs(t: float, dh: float | None = None, ds: float | None = None,
          dg_standard: float | None = None, k: float | None = None,
          q: float | None = None) -> dict[str, float]:
    """Give ΔH (kJ/mol) and ΔS (J/mol·K), or ΔG° (kJ/mol), or K. q adds ΔG."""
    _positive(T=t)
    sources = [dh is not None or ds is not None, dg_standard is not None, k is not None]
    if sum(sources) != 1 or (dh is None) != (ds is None):
        raise ValueError("Give one of: ΔH with ΔS, ΔG°, or K.")
    if dh is not None:
        dg_standard = dh - t * ds / 1000
    elif k is not None:
        _positive(K=k)
        dg_standard = -R_J * t * math.log(k) / 1000
    result = {"dG_standard": dg_standard, "K": math.exp(-dg_standard * 1000 / (R_J * t))}
    if q is not None:
        _positive(Q=q)
        result["dG"] = dg_standard + R_J * t * math.log(q) / 1000
    return result


def spontaneity(dg: float) -> str:
    if abs(dg) < 1e-9:
        return "at equilibrium"
    return "spontaneous" if dg < 0 else "nonspontaneous"


def enthalpy_change(du: float, dn: float, t: float) -> float:
    """ΔH = ΔU + Δn(gas)RT, energies in kJ."""
    _positive(T=t)
    return du + dn * R_J * t / 1000


def internal_energy_from_enthalpy(dh: float, dn: float, t: float) -> float:
    _positive(T=t)
    return dh - dn * R_J * t / 1000


def first_law(q: float, w: float) -> float:
    """ΔU = q + w, with w the work done on the system."""
    return q + w
