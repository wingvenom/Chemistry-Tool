"""Heating curves, and the phase diagrams of water and carbon dioxide. Pure Python; no GUI imports.

Temperatures are in kelvin and pressures in atm in the phase diagram; heating curves use °C, g and J.
Bad input raises ValueError with a sentence to show.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

PHASES = ("solid", "liquid", "gas")
ZERO_C = 273.15

# ---------- heating curve ----------
WATER_SOURCE = ("Water at 1 atm, rounded general chemistry values. OpenStax, Chemistry 2e, section 10.3, works with nearly the "
                "same ones: 2.09, 4.18 and 1.86 J/(g·°C), 6.01 and 40.67 kJ/mol")
# key: (symbol, unit, value for water)
CONSTANTS = {"c_solid": ("c of the solid", "J/(g·°C)", "2.09"), "c_liquid": ("c of the liquid", "J/(g·°C)", "4.184"),
             "c_gas": ("c of the gas", "J/(g·°C)", "2.01"), "melt": ("Melting point", "°C", "0"),
             "boil": ("Boiling point", "°C", "100"), "fusion": ("Heat of fusion", "J/g", "334"),
             "vapor": ("Heat of vaporization", "J/g", "2260")}
WATER = {key: float(value) for key, (_, _, value) in CONSTANTS.items()}

CHANGES = {("solid", "liquid"): "melting", ("liquid", "solid"): "freezing", ("liquid", "gas"): "boiling",
           ("gas", "liquid"): "condensing", ("solid", "gas"): "sublimation", ("gas", "solid"): "deposition"}


@dataclass(frozen=True)
class Stage:
    name: str      # "warming the solid", "melting", ...
    start: float   # °C
    end: float     # equal to start on a flat part
    heat: float    # J, negative when heat is given off
    text: str      # the working

    @property
    def flat(self) -> bool:
        return self.start == self.end


@dataclass(frozen=True)
class Heating:
    stages: tuple[Stage, ...]
    total: float  # J
    answer: str
    steps: tuple[str, ...]
    notes: tuple[str, ...]


def _n(x: float) -> str:
    return f"{x:.6g}"


def _minus(x: float) -> str:
    return f"({_n(x)})" if x < 0 else _n(x)


def choices_at(temperature: float, constants: dict | None = None) -> tuple[str, ...]:
    """The two phases that can exist at exactly the melting or boiling point, otherwise ()."""
    k = {**WATER, **(constants or {})}
    return PHASES[:2] if temperature == k["melt"] else PHASES[1:] if temperature == k["boil"] else ()


def heating(mass: float, start: float, end: float, constants: dict | None = None,
            first: str = "", last: str = "") -> Heating:
    """Heat to take `mass` g from `start` to `end` °C at constant pressure.

    first and last name the phase when that end is exactly at the melting or boiling point. Left out, the substance
    still has the change ahead of it at the start, and has not gone through it yet at the end.
    """
    k = {**WATER, **(constants or {})}
    for key, value in {"mass": mass, "start": start, "end": end, **k}.items():
        if not math.isfinite(value):
            raise ValueError(f"{CONSTANTS[key][0] if key in CONSTANTS else key.capitalize()} must be a number.")
    if mass <= 0:
        raise ValueError("The mass must be above zero.")
    for key in ("c_solid", "c_liquid", "c_gas", "fusion", "vapor"):
        if k[key] <= 0:
            raise ValueError(f"{CONSTANTS[key][0]} must be above zero.")
    if k["boil"] <= k["melt"]:
        raise ValueError("The boiling point must be above the melting point.")
    if min(start, end, k["melt"]) < -ZERO_C:
        raise ValueError("No temperature can be below absolute zero, -273.15 °C.")
    up = end > start or (end == start and (not (first and last) or PHASES.index(last) >= PHASES.index(first)))

    def phase(temperature: float, wanted: str) -> int:
        here = choices_at(temperature, k)
        if not here:
            return 0 if temperature < k["melt"] else 1 if temperature < k["boil"] else 2
        if wanted in here:
            return PHASES.index(wanted)
        return PHASES.index(here[0 if up else 1])

    a, b = phase(start, first), phase(end, last)
    if start == end and choices_at(start, k) and not last:
        b = PHASES.index(next(p for p in choices_at(start, k) if p != PHASES[a]))
    if (b - a) * (1 if up else -1) < 0:
        raise ValueError(f"A {PHASES[a]} at {_n(start)} °C can't become a {PHASES[b]} at {_n(end)} °C that way round.")
    if start == end and a == b:
        raise ValueError("The start and end are the same, so no heat is needed.")
    stages, at, now = [], start, a
    while True:
        target = end if now == b else k["melt"] if {now, now + (1 if up else -1)} == {0, 1} else k["boil"]
        name = PHASES[now]
        if target != at:
            c, dt = k[f"c_{name}"], target - at
            q = mass * c * dt
            stages.append(Stage(f"{'warming' if up else 'cooling'} the {name}", at, target, q,
                                f"{'Warm' if up else 'Cool'} the {name} from {_n(at)} to {_n(target)} °C: q = m·c·ΔT = "
                                f"{_n(mass)} × {_n(c)} × {_minus(dt)} = {_n(q)} J"))
            at = target
        if now == b:
            break
        following = now + (1 if up else -1)
        fusion = {now, following} == {0, 1}
        heat, symbol = (k["fusion"], "ΔHfus") if fusion else (k["vapor"], "ΔHvap")
        word = CHANGES[name, PHASES[following]]
        q = mass * heat * (1 if up else -1)
        sign = "" if up else "−"
        stages.append(Stage(word, at, at, q, f"{word.capitalize()} at {_n(at)} °C, where the temperature stays flat: q = {sign}m·{symbol} = "
                            f"{sign}{_n(mass)} × {_n(heat)} = {_n(q)} J"))
        now = following
    total = sum(s.heat for s in stages)
    notes = []
    for temperature, which, chosen in ((start, "start", a), (end, "end", b)):
        if choices_at(temperature, k):
            notes.append(f"At the {which}, {_n(temperature)} °C, it is counted as {PHASES[chosen]}.")
    steps = [s.text for s in stages]
    if len(stages) > 1:
        steps.append(f"Total: q = {' + '.join(_minus(s.heat) for s in stages)} = {_n(total)} J")
    answer = f"q = {total / 1000:.5g} kJ\nHeat is {'absorbed' if total > 0 else 'given off'}"
    return Heating(tuple(stages), total, answer, tuple(steps), tuple(notes))


# ---------- phase diagram ----------
ATM = 101325.0  # Pa
TOP = 2000.0  # atm. Above about 2058 atm water freezes to other kinds of ice, which are left out
HOTTEST = 1100.0  # K, as far as the CO2 equations go
NEAR = 0.05  # K: this close to a line counts as on it, so 100 °C and 1 atm is the boiling point (really 99.97 °C)


@dataclass(frozen=True)
class Substance:
    name: str
    triple: tuple[float, float]    # K, atm
    critical: tuple[float, float]  # K, atm
    coldest: float                 # K
    view: tuple[float, float, float]  # K, K, lowest atm: a good first view
    source: str


SUBSTANCES = {
    "Water": Substance("Water", (273.16, 611.657 / ATM), (647.096, 22.064e6 / ATM), 130.0, (150.0, 800.0, 1e-5),
                       "IAPWS R14-08(2011) for ice melting and sublimation, and IAPWS SR1-86(1992) for boiling"),
    "CO2": Substance("CO2", (216.592, 0.51795e6 / ATM), (304.1282, 7.3773e6 / ATM), 150.0, (150.0, 400.0, 1e-2),
                     "R. Span and W. Wagner, J. Phys. Chem. Ref. Data 25, 1509 (1996)")}


def sublimation(substance: str, t: float) -> float:
    """Pressure (atm) where solid and gas meet, for t at or below the triple point."""
    tt, pt = SUBSTANCES[substance].triple
    if substance == "Water":
        r = t / tt
        return pt * math.exp((-21.2144006 * r ** 0.00333333333 + 27.3203819 * r ** 1.20666667 - 6.10598130 * r ** 1.70333333) / r)
    r = 1 - t / tt
    return pt * math.exp(tt / t * (-14.740846 * r + 2.4327015 * r ** 1.9 - 5.3061778 * r ** 2.9))


def vaporization(substance: str, t: float) -> float:
    """Pressure (atm) where liquid and gas meet, from the triple point to the critical point."""
    tc, pc = SUBSTANCES[substance].critical
    r = 1 - t / tc
    if substance == "Water":
        powers = ((-7.85951783, 1), (1.84408259, 1.5), (-11.7866497, 3), (22.6807411, 3.5), (-15.9618719, 4), (1.80122502, 7.5))
    else:
        powers = ((-7.0602087, 1), (1.9391218, 1.5), (-1.6463597, 2), (-3.2995634, 4))
    return pc * math.exp(tc / t * sum(a * r ** n for a, n in powers))


def melting(substance: str, t: float) -> float | None:
    """Pressure (atm) where solid and liquid meet, or None where there is no such pressure below TOP."""
    tt, pt = SUBSTANCES[substance].triple
    r = t / tt
    if substance == "Water":  # ice floats, so more pressure lowers its melting point
        if not 251.165 <= t <= tt:
            return None
        p = pt * (1 + sum(a * (1 - r ** n) for a, n in ((1195393.37, 3), (80818.3159, 25.75), (3338.26860, 103.75))))
    else:
        if t < tt:
            return None
        p = pt * (1 + 1955.5390 * (r - 1) + 2055.4593 * (r - 1) ** 2)
    return p if p <= TOP else None


def column(substance: str, t: float) -> list[tuple[str, float, float]]:
    """The phases at one temperature, as (phase, lowest pressure, highest pressure) going up."""
    (tt, _), (tc, pc) = SUBSTANCES[substance].triple, SUBSTANCES[substance].critical
    melt = melting(substance, t)
    if t > tc:
        return [("gas", 0.0, pc), ("supercritical fluid", pc, TOP)]
    if t >= tt:
        low = vaporization(substance, t)
        if melt is None or substance == "Water":
            return [("gas", 0.0, low), ("liquid", low, TOP)]
        return [("gas", 0.0, low), ("liquid", low, max(low, melt)), ("solid", max(low, melt), TOP)]
    low = sublimation(substance, t)
    if melt is None:
        return [("gas", 0.0, low), ("solid", low, TOP)]
    return [("gas", 0.0, low), ("solid", low, max(low, melt)), ("liquid", max(low, melt), TOP)]


def _check(substance: str, t: float, p: float) -> None:
    s = SUBSTANCES[substance]
    if not (math.isfinite(t) and math.isfinite(p)) or t <= 0:
        raise ValueError("The temperature must be above absolute zero.")
    if p <= 0:
        raise ValueError("The pressure must be above zero.")
    if not s.coldest <= t <= HOTTEST:
        raise ValueError(f"The data for {s.name} runs from {s.coldest - ZERO_C:.0f} to {HOTTEST - ZERO_C:.0f} °C "
                         f"({s.coldest:.0f} to {HOTTEST:.0f} K).")
    if p > TOP:
        raise ValueError(f"The diagram stops at {TOP:.0f} atm. Above that there are other kinds of solid.")


def _plain_phase(substance: str, t: float, p: float) -> str:
    return next((name for name, _, high in column(substance, t) if p < high), column(substance, t)[-1][0])


@dataclass(frozen=True)
class Spot:
    phase: str      # the phase, or the phases that meet there joined by " + "
    text: str       # a sentence
    special: bool = False  # on a line, or at the triple or critical point


def phase_at(substance: str, t: float, p: float) -> Spot:
    """What the substance is at t (K) and p (atm)."""
    _check(substance, t, p)
    s = SUBSTANCES[substance]
    for (t0, p0), phase, words in ((s.triple, "solid + liquid + gas", "the triple point: solid, liquid and gas exist together"),
                                   (s.critical, "critical point", "the critical point: liquid and gas become the same")):
        if abs(t - t0) <= NEAR and abs(p / p0 - 1) <= 0.01:
            return Spot(phase, f"{s.name} is at {words}", True)
    either = [_plain_phase(substance, t + d, p) for d in (-NEAR, NEAR)]
    if either[0] != either[1] and "supercritical fluid" not in either:
        pair = sorted(either, key=PHASES.index)
        return Spot(" + ".join(pair), f"{s.name} is on the {CHANGES[pair[0], pair[1]]} line: {pair[0]} and {pair[1]} exist together", True)
    phase = _plain_phase(substance, t, p)
    return Spot(phase, f"{s.name} is a {phase}")


@dataclass(frozen=True)
class Change:
    before: str
    after: str
    name: str
    t: float  # K
    p: float  # atm


def changes(substance: str, start: tuple[float, float], end: tuple[float, float]) -> tuple[Change, ...]:
    """Phase changes met going straight across the diagram (log pressure) between two (K, atm) points."""
    _check(substance, *start)
    _check(substance, *end)
    (t0, p0), (t1, p1) = start, end
    log0, log1 = math.log(p0), math.log(p1)

    def at(x: float) -> tuple[float, float]:
        return t0 + (t1 - t0) * x, math.exp(log0 + (log1 - log0) * x)

    found, count = [], 6000
    low, before = 0.0, _plain_phase(substance, *start)
    for i in range(1, count + 1):
        x = i / count
        after = _plain_phase(substance, *(at(x) if i < count else end))
        if after != before:
            a, b = low, x
            for _ in range(50):
                middle = (a + b) / 2
                a, b = (middle, b) if _plain_phase(substance, *at(middle)) == before else (a, middle)
            found.append(Change(before, after, CHANGES.get((before, after), ""), *at(b)))
            before = after
        low = x
    return tuple(found)


def journey(substance: str, start: tuple[float, float], end: tuple[float, float], show) -> tuple[str, tuple[str, ...]]:
    """(one-line summary, a sentence per change). show(t, p) writes a point in the reader's units."""
    if start == end:
        return "A and B are the same point", ()
    met = changes(substance, start, end)
    if not met:
        here, there = phase_at(substance, *start), phase_at(substance, *end)
        if here.special != there.special:  # one end is where phases meet
            way = ("From the line where phases meet into the", there) if here.special else ("Up to the line where phases meet, from the", here)
            return f"{way[0]} {way[1].phase}", ()
        return f"No phase change: it stays a {_plain_phase(substance, *start)}", ()
    names = [c.name or f"{c.before} to {c.after}" for c in met]
    lines = []
    for c in met:
        where = show(c.t, c.p)
        if c.name:
            lines.append(f"{c.name.capitalize()}: {c.before} to {c.after} at {where}")
        else:
            lines.append(f"{c.before.capitalize()} to {c.after} near {where}. This is gradual, with no boiling and no sharp line")
    return ", then ".join(names).capitalize(), tuple(lines)
