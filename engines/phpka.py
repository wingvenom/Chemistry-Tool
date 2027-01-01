"""pH and pKa maths at 25 °C. Pure Python, no GUI imports. Concentrations in mol/L, volumes in L."""
from __future__ import annotations

import math
from dataclasses import dataclass

KW = 1.0e-14


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not (math.isfinite(value) and value > 0):
            raise ValueError(f"{name.replace('_', ' ')} must be a positive number.")


def ph_from_ratio(pka: float, ratio: float) -> float:
    """Henderson-Hasselbalch: pH = pKa + log10([A-]/[HA])."""
    _positive(ratio=ratio)
    return pka + math.log10(ratio)


def pka_from_ph(ph: float, ratio: float) -> float:
    """pKa = pH - log10([A-]/[HA])."""
    _positive(ratio=ratio)
    return ph - math.log10(ratio)


def weak_ph_poh(k: float, conc: float, kind: str = "acid") -> tuple[float, float]:
    """(pH, pOH) of a weak acid (k = Ka) or weak base (k = Kb). Ignores water."""
    _positive(K=k, concentration=conc)
    p = -math.log10((-k + math.sqrt(k * k + 4 * k * conc)) / 2)
    other = -math.log10(KW) - p
    return (p, other) if kind == "acid" else (other, p)


def ratio_for_ph(ph: float, pka: float) -> float:
    """[A-]/[HA] needed to reach a pH."""
    return 10 ** (ph - pka)


def alpha_fractions(ph: float, pkas: list[float]) -> list[float]:
    """Species fractions for 1-3 pKa values, from most protonated to fully deprotonated."""
    if not 1 <= len(pkas) <= 3 or list(pkas) != sorted(pkas):
        raise ValueError("Give one to three pKa values in increasing order.")
    logs = [0.0]
    for pka in pkas:
        logs.append(logs[-1] + ph - pka)
    top = max(logs)  # scaling by the largest term avoids overflow
    terms = [10 ** (x - top) for x in logs]
    return [t / sum(terms) for t in terms]


def strong_ph(conc: float, kind: str = "acid", equivalents: int = 1) -> float:
    """pH of a strong acid or base, including water so very dilute solutions stay sensible."""
    _positive(concentration=conc, equivalents=equivalents)
    if kind not in ("acid", "base"):
        raise ValueError("kind must be 'acid' or 'base'.")
    c = conc * equivalents
    p = -math.log10((c + math.sqrt(c * c + 4 * KW)) / 2)
    return p if kind == "acid" else -math.log10(KW) - p


def diluted_ph(conc: float, v_initial: float, v_final: float, kind: str = "acid",
               equivalents: int = 1) -> tuple[float, float]:
    """(new concentration, pH) after diluting a strong acid or base."""
    _positive(concentration=conc, initial_volume=v_initial, final_volume=v_final)
    if v_final < v_initial:
        raise ValueError("Final volume cannot be smaller than the initial volume.")
    new = conc * v_initial / v_final
    return new, strong_ph(new, kind, equivalents)


def buffer_capacity(total: float, pka: float, ph: float) -> float:
    """Van Slyke capacity: mol of strong base per litre per pH unit."""
    _positive(total_concentration=total)
    h, ka = 10 ** -ph, 10 ** -pka
    return math.log(10) * (h + KW / h + total * ka * h / (ka + h) ** 2)


def _solve_ph(total: float, ka: float, cation: float, anion: float) -> float:
    """pH from the charge balance [H+] + cation = [OH-] + [A-] + anion."""
    low, high = -2.0, 16.0
    for _ in range(100):
        mid = (low + high) / 2
        h = 10 ** -mid
        excess = h + cation - KW / h - total * ka / (ka + h) - anion
        low, high = (mid, high) if excess > 0 else (low, mid)
    return (low + high) / 2


def buffer_shift(pka: float, acid_mol: float, base_mol: float, volume: float,
                 added_mol: float, added: str = "acid",
                 added_volume: float = 0.0) -> tuple[float, float]:
    """(pH before, pH after) adding strong acid or base. Still right once the buffer is used up."""
    _positive(acid_moles=acid_mol, base_moles=base_mol, volume=volume)
    if added not in ("acid", "base") or added_mol < 0 or added_volume < 0:
        raise ValueError("Add a non-negative amount of 'acid' or 'base'.")
    ka = 10 ** -pka
    before = _solve_ph((acid_mol + base_mol) / volume, ka, base_mol / volume, 0)
    final = volume + added_volume
    cation = (base_mol + (added_mol if added == "base" else 0)) / final
    anion = (added_mol if added == "acid" else 0) / final
    return before, _solve_ph((acid_mol + base_mol) / final, ka, cation, anion)


# ---------- titration curves ----------
@dataclass(frozen=True)
class Solution:
    """An acid or base. pks: pKa values (acid) or pKb values (base); empty means strong."""
    kind: str
    conc: float
    pks: tuple[float, ...] = ()
    equivalents: int = 1  # H+ or OH- per formula, strong only

    @property
    def steps(self) -> int:
        return len(self.pks) or self.equivalents

    def charge(self, ph: float, conc: float) -> float:
        """Net charge (mol/L) this solute contributes, with its spectator ions."""
        sign = 1 if self.kind == "base" else -1
        if not self.pks:
            return sign * conc * self.equivalents
        pkas = sorted(14 - p for p in self.pks) if self.kind == "base" else list(self.pks)
        lost = sum(i * x for i, x in enumerate(alpha_fractions(ph, pkas)))  # protons given up
        return conc * (len(self.pks) - lost) if self.kind == "base" else -conc * lost


@dataclass(frozen=True)
class Point:
    volume: float
    ph: float
    sharp: bool = True


@dataclass(frozen=True)
class TitrationCurve:
    volumes: list[float]
    phs: list[float]
    equivalence: list[Point]
    half: list[Point]


def titration_ph(analyte: Solution, titrant: Solution, v_analyte: float, v_added: float) -> float:
    """pH after adding v_added of titrant (same volume unit as v_analyte)."""
    total = v_analyte + v_added
    ca, ct = analyte.conc * v_analyte / total, titrant.conc * v_added / total
    low, high = -2.0, 16.0
    for _ in range(60):
        mid = (low + high) / 2
        h = 10 ** -mid
        excess = h - KW / h + analyte.charge(mid, ca) + titrant.charge(mid, ct)
        low, high = (mid, high) if excess > 0 else (low, mid)
    return (low + high) / 2


def titration_curve(analyte: Solution, titrant: Solution, v_analyte: float,
                    points: int = 300) -> TitrationCurve:
    for s in (analyte, titrant):
        _positive(concentration=s.conc, equivalents=s.equivalents)
        if s.kind not in ("acid", "base") or len(s.pks) > 3 or list(s.pks) != sorted(s.pks):
            raise ValueError("Give up to three pK values in increasing order.")
    _positive(analyte_volume=v_analyte)
    if analyte.kind == titrant.kind:
        raise ValueError("Titrate an acid with a base, or a base with an acid.")
    if len(titrant.pks) > 1:
        raise ValueError("The titrant must be strong or have a single pK.")
    step = analyte.conc * v_analyte / (titrant.conc * titrant.equivalents)

    def at(v):
        return titration_ph(analyte, titrant, v_analyte, v)

    equivalence = []
    for k in range(1, analyte.steps + 1):
        v = k * step
        jump = abs(at(v + 0.02 * step) - at(v - 0.02 * step))
        equivalence.append(Point(v, at(v), jump > 1))
    half = [Point((k - 0.5) * step, at((k - 0.5) * step)) for k in range(1, analyte.steps + 1)]
    end = (analyte.steps + 0.6) * step
    volumes = {end * i / points for i in range(points + 1)}
    volumes |= {p.volume + d * step for p in equivalence for d in (-0.01, -0.002, 0, 0.002, 0.01)}
    ordered = sorted(volumes)
    return TitrationCurve(ordered, [at(v) for v in ordered], equivalence, half)


INDICATORS = {"methyl orange": (3.1, 4.4), "methyl red": (4.4, 6.2),
              "bromothymol blue": (6.0, 7.6), "phenolphthalein": (8.2, 10.0)}


def best_indicator(ph: float) -> str:
    return min(INDICATORS, key=lambda name: abs(sum(INDICATORS[name]) / 2 - ph))


def titration_region(curve: TitrationCurve, analyte: Solution, volume: float) -> str:
    """Plain-language description of where a volume sits on the curve."""
    step = curve.equivalence[0].volume
    near = 0.02 * step
    if volume <= near:
        return "Start: only the analyte is in the flask."
    for i, p in enumerate(curve.equivalence, 1):
        if abs(volume - p.volume) <= near:
            return f"Equivalence point {i}: moles of titrant match {i} proton step(s)."
    if volume > curve.equivalence[-1].volume:
        return "Past the last equivalence point: excess titrant sets the pH."
    n = int(volume // step)
    if not analyte.pks:
        return "Excess strong analyte sets the pH."
    letter = "pKa" if analyte.kind == "acid" else "pKb"
    if abs(volume - curve.half[n].volume) <= near:
        note = "pH ≈ pKa" if analyte.kind == "acid" else "pOH ≈ pKb"
        return f"Half-equivalence: {note} ({letter}{n + 1} = {analyte.pks[n]:g})."
    return "Buffer region: both members of a conjugate pair are present."
