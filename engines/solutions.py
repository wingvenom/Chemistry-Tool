"""Solutions: concentration, dilution, buffers by weight, colligative properties, light through a solution.

Units: grams, moles, litres, mol/L, atm, K. Bad input raises ValueError with a message fit to show the user.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from engines.common import R, _positive
from engines.phpka import ratio_for_ph
from engines.stoich import Amount


# ---------- concentration and dilution ----------
def molarity(moles: float, liters: float) -> float:
    """mol per litre of solution."""
    _positive(solution_volume=liters)
    return moles / liters


def molality(moles: float, kg_solvent: float) -> float:
    """mol per kg of solvent."""
    _positive(solvent_mass=kg_solvent)
    return moles / kg_solvent


def solve_dilution(c1: float | None = None, v1: float | None = None,
                   c2: float | None = None, v2: float | None = None) -> dict[str, float]:
    """C1V1 = C2V2: leave exactly one value as None."""
    values = {"c1": c1, "v1": v1, "c2": c2, "v2": v2}
    missing = [k for k, v in values.items() if v is None]
    if len(missing) != 1:
        raise ValueError("Leave exactly one of C1, V1, C2, V2 blank.")
    _positive(**{k: v for k, v in values.items() if v is not None})
    key = missing[0]
    if key in ("c1", "v1"):
        values[key] = values["c2"] * values["v2"] / values["v1" if key == "c1" else "c1"]
    else:
        values[key] = values["c1"] * values["v1"] / values["v2" if key == "c2" else "c2"]
    if values["c2"] > values["c1"] * (1 + 1e-9):
        raise ValueError("A dilution cannot raise the concentration (C2 > C1).")
    return values


def mass_for_solution(target_molarity: float, liters: float, mm: float,
                      purity: float = 1.0) -> float:
    """Grams of solid to weigh out. purity is a fraction (0.98 = 98 %)."""
    _positive(molarity=target_molarity, volume=liters, molar_mass=mm, purity=purity)
    if purity > 1:
        raise ValueError("Purity is a fraction between 0 and 1.")
    return target_molarity * liters * mm / purity


@dataclass(frozen=True)
class Buffer:
    base_to_acid: float
    acid: Amount
    base: Amount
    warning: str = ""


def buffer_prep(ph: float, pka: float, total_molarity: float, liters: float,
                mm_acid: float, mm_base: float) -> Buffer:
    """Henderson-Hasselbalch: weigh both the acid and its conjugate base."""
    _positive(total_molarity=total_molarity, volume=liters, mm_acid=mm_acid, mm_base=mm_base)
    ratio = ratio_for_ph(ph, pka)
    total = total_molarity * liters
    n_acid = total / (1 + ratio)
    n_base = total - n_acid
    warning = "pH is more than 1 unit from pKa: weak buffering." if abs(ph - pka) > 1 else ""
    return Buffer(ratio, Amount(n_acid, n_acid * mm_acid), Amount(n_base, n_base * mm_base), warning)


@dataclass(frozen=True)
class DilutionStep:
    tube: int
    concentration: float
    transfer: float
    diluent: float


def serial_dilution(stock: float, factor: float, steps: int,
                    final_volume: float) -> list[DilutionStep]:
    """Each tube takes `transfer` from the one before (tube 1 from stock).

    final_volume is what is mixed in each tube, before the next transfer removes some.
    """
    _positive(stock=stock, final_volume=final_volume, steps=steps)
    if factor <= 1 or steps != int(steps):
        raise ValueError("Factor must be above 1 and steps a whole number.")
    if steps > 100:
        raise ValueError("Use 100 tubes or fewer.")
    transfer = final_volume / factor
    return [DilutionStep(i, stock / factor ** i, transfer, final_volume - transfer)
            for i in range(1, int(steps) + 1)]


# ---------- colligative properties ----------
def vant_hoff_factor(ions: int, dissociation: float = 1.0) -> float:
    """i = 1 + alpha·(ions - 1), where alpha is the fraction dissociated (0 to 1)."""
    if ions < 1 or not 0 <= dissociation <= 1:
        raise ValueError("ions must be at least 1 and dissociation between 0 and 1.")
    return 1 + dissociation * (ions - 1)


def colligative(molality_: float, i: float = 1, kb: float = 0.512,
                kf: float = 1.86) -> dict[str, float]:
    """Boiling point rise and freezing point drop (°C); constants default to water."""
    _positive(molality=molality_, i=i, Kb=kb, Kf=kf)
    return {"boiling_rise": i * kb * molality_, "freezing_drop": i * kf * molality_}


def osmotic_pressure(molarity_: float, t: float, i: float = 1) -> float:
    """Osmotic pressure (atm): i·M·R·T."""
    _positive(molarity=molarity_, T=t, i=i)
    return i * molarity_ * R * t


def vapor_pressure(pure: float, mol_solvent: float, mol_solute: float, i: float = 1) -> float:
    """Raoult's law for a non-volatile solute."""
    _positive(pure_pressure=pure, solvent=mol_solvent, solute=mol_solute, i=i)
    return pure * mol_solvent / (mol_solvent + i * mol_solute)


# ---------- light through a solution ----------
def beer_lambert(a: float | None = None, epsilon: float | None = None,
                 path: float | None = None, c: float | None = None) -> dict[str, float]:
    """A = ε·l·c: leave exactly one value as None."""
    values = {"A": a, "epsilon": epsilon, "path": path, "c": c}
    missing = [key for key, v in values.items() if v is None]
    if len(missing) != 1:
        raise ValueError("Leave exactly one of A, ε, l, c blank.")
    _positive(**{key: v for key, v in values.items() if v is not None})
    key = missing[0]
    if key == "A":
        values[key] = epsilon * path * c
    else:
        values[key] = a / math.prod(v for name, v in values.items() if name not in ("A", key))
    return values


def enantiomeric_excess(measured: float, pure: float) -> tuple[float, float]:
    """(% ee, % of the major enantiomer). A negative ee means the mirror image of the reference is in excess."""
    if not pure:
        raise ValueError("The rotation of the pure enantiomer can't be zero.")
    ee = 100 * measured / pure
    if abs(ee) > 100 * (1 + 1e-9):
        raise ValueError("A mixture can't rotate light more than the pure enantiomer. Check the two values.")
    return ee, (100 + abs(ee)) / 2
