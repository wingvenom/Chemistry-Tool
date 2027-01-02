"""Nuclei: decay equations, decay over time and binding energy. Isotope data comes from element_data.py."""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from functools import lru_cache

from engines.atoms import SUBSCRIPT, SUPERSCRIPT
from engines.common import TIME, _n, _positive
from engines.element_data import ISOTOPE_SOURCE, load_elements
from engines.rates import integrated_rate

SOURCE = ISOTOPE_SOURCE
U_MEV = 931.49410372  # MeV in 1 u, CODATA 2022
NEUTRON = 1.00866491606  # u, CODATA 2022

YEAR = 365.2422 * 86400  # the tropical year that half-life tables use
DECAY_TIME = {**TIME, "days": (86400, 0), "years": (YEAR, 0), "thousand years": (1e3 * YEAR, 0), "million years": (1e6 * YEAR, 0),
              "billion years": (1e9 * YEAR, 0),
              "trillion years": (1e12 * YEAR, 0), "ms": (1e-3, 0), "µs": (1e-6, 0)}
# the spellings in the isotope table, in seconds
_TABLE_UNITS = {"ysec": 1e-24, "zsec": 1e-21, "asec": 1e-18, "psec": 1e-12, "nsec": 1e-9, "usec": 1e-6, "msec": 1e-3, "sec": 1,
                "minute": 60, "hour": 3600, "day": 86400, "year": YEAR, "kyear": 1e3 * YEAR, "Myear": 1e6 * YEAR,
                "Gyear": 1e9 * YEAR, "Tyear": 1e12 * YEAR, "Pyear": 1e15 * YEAR, "Eyear": 1e18 * YEAR, "Zyear": 1e21 * YEAR,
                "Yyear": 1e24 * YEAR}

# name: (change in Z, change in A, what is given off or taken in, the codes that stand for it in the isotope table)
DECAYS = {
    "Alpha (α)": (-2, -4, "⁴₂He", ("A",)),
    "Beta minus (β⁻)": (1, 0, "⁰₋₁e + ν̄ₑ", ("B-",)),
    "Beta plus (β⁺)": (-1, 0, "⁰₊₁e + νₑ", ("B+", "e+")),
    "Electron capture": (-1, 0, "νₑ", ("B+", "EC")),
    "Gamma (γ)": (0, 0, "⁰₀γ", ())}
WORDS = {"Alpha (α)": "An alpha particle carries off 2 protons and 2 neutrons",
         "Beta minus (β⁻)": "A neutron becomes a proton, giving off an electron and an antineutrino",
         "Beta plus (β⁺)": "A proton becomes a neutron, giving off a positron and a neutrino",
         "Electron capture": "A proton takes in an inner electron and becomes a neutron, giving off a neutrino",
         "Gamma (γ)": "The nucleus drops to a lower energy level. Its protons and neutrons stay the same"}


@lru_cache(maxsize=1)
def _elements():
    return tuple(load_elements())


@dataclass(frozen=True)
class Nuclide:
    z: int
    a: int
    excited: bool = False  # Tc-99m

    @property
    def symbol(self) -> str:
        return _elements()[self.z - 1]["symbol"]

    @property
    def name(self) -> str:
        return f"{self.symbol}-{self.a}{'m' if self.excited else ''}"

    @property
    def text(self) -> str:
        return f"{str(self.a).translate(SUPERSCRIPT)}{'ᵐ' if self.excited else ''}{str(self.z).translate(SUBSCRIPT)}{self.symbol}"

    @property
    def data(self):
        """[mass number, % abundance, half-life, its unit, radioactive], or None when it isn't in the table."""
        return next((i for i in _elements()[self.z - 1]["isotopes"] if i[0] == self.a), None)


def read_nuclide(text: str) -> Nuclide:
    """U-238, U238, 238U, uranium-238 or Tc-99m."""
    plain = text.strip().translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹–−", "0123456789--"))
    if not plain:
        raise ValueError("Type a nuclide, such as U-238.")
    found = re.fullmatch(r"([A-Za-z]+)[\s-]*(\d+)\s*(m?)", plain)
    if found:
        word, mass, excited = found.groups()
    else:
        found = re.fullmatch(r"(\d+)(m?)[\s-]*([A-Za-z]+)", plain)
        if not found:
            raise ValueError(f"Can't read '{text.strip()}'. Write the symbol and mass number, such as U-238.")
        mass, excited, word = found.groups()
    for el in _elements():
        if word == el["symbol"] or len(word) > 2 and word.lower() == el["name"].lower():
            a = int(mass)
            if a < el["z"]:
                raise ValueError(f"{el['symbol']} has {el['z']} protons, so its mass number can't be {a}.")
            if a > 320:
                raise ValueError(f"No nucleus has a mass number of {a}.")
            return Nuclide(el["z"], a, bool(excited))
    raise ValueError(f"Unknown element '{word}'. Symbols need their capital letter, such as U or Th.")


# ---------- isotopes ----------
_SHORT = {"A": "α", "B-": "β⁻", "B+": "β⁺/EC", "EC": "EC", "e+": "β⁺", "2B-": "2β⁻", "2B+": "2β⁺"}


@dataclass(frozen=True)
class Isotope:
    nuclide: Nuclide
    mass: float  # u
    abundance: float | None  # % of the natural element
    half_life: float | None  # s, None when stable or not listed
    stable: bool
    decays: tuple[str, ...]


def isotopes(symbol: str) -> tuple[Isotope, ...]:
    """Every isotope in the table for one element, lightest first."""
    el = next((e for e in _elements() if e["symbol"] == symbol), None)
    if el is None:
        raise ValueError(f"Unknown element '{symbol}'.")
    found = []
    for a, abundance, half, unit, radioactive in el["isotopes"]:
        # every stable isotope has a natural abundance, so any other is only missing its half-life
        stable = bool(abundance) and not radioactive
        found.append(Isotope(Nuclide(el["z"], a), el["masses"][a], abundance, half * _TABLE_UNITS[unit] if half and unit and not stable else None,
                             stable, () if stable else tuple(_SHORT[m] for m in el["decays"][a])))
    return tuple(found)


# ---------- decay equations ----------
@dataclass(frozen=True)
class Decay:
    parent: Nuclide
    daughter: Nuclide
    mode: str
    equation: str
    steps: tuple[str, ...]
    note: str  # whether this decay is known for this nuclide

    @property
    def answer(self) -> str:
        return f"{self.equation}\nDaughter: {self.daughter.name}"


def _known(parent: Nuclide, mode: str) -> str:
    """What the isotope table says about this decay."""
    codes, data = DECAYS[mode][3], parent.data
    if mode == "Gamma (γ)" or parent.excited:
        return "Gamma emission usually follows another decay, or comes from a long-lived excited state such as Tc-99m."\
            if mode == "Gamma (γ)" else f"The table lists ground states only, so it can't say how {parent.name} decays."
    if data is None:
        return f"{parent.name} isn't in the isotope table, so this equation is only bookkeeping."
    listed = _elements()[parent.z - 1]["decays"][parent.a]
    if set(codes) & set(listed):
        both = mode in ("Beta plus (β⁺)", "Electron capture") and "B+" in listed
        return f"{parent.name} is listed as decaying this way." + (
            " The table counts positron emission and electron capture together." if both else "")
    if not listed:
        return f"{parent.name} {'has no decay listed' if data[4] or data[1] is None else 'is stable'}, so this equation is only bookkeeping."
    names = [name for name, (*_, c) in DECAYS.items() if set(c) & set(listed)]
    usual = f" It decays by {' or '.join(n.lower() for n in names)}." if names else ""
    return f"{parent.name} isn't listed as decaying this way.{usual}"


def _parts(z: int, a: int) -> str:
    return " and ".join(f"{count} {word}{'' if count == 1 else 's'}" for count, word in ((z, "proton"), (a - z, "neutron")))


def decay(nuclide: str, mode: str) -> Decay:
    """The daughter and balanced equation for one of DECAYS."""
    if mode not in DECAYS:
        raise ValueError(f"Choose one of: {', '.join(DECAYS)}.")
    parent = read_nuclide(nuclide)
    dz, da, particle, _ = DECAYS[mode]
    z, a = parent.z + dz, parent.a + da
    if z < 1 or a < 1 or a < z or z > 118:
        raise ValueError(f"{parent.name} can't decay this way: it would leave {_parts(z, a)}"
                         + (", and no element past 118 is known." if z > 118 else "."))
    daughter = Nuclide(z, a)
    left = f"{parent.text}{'*' if mode == 'Gamma (γ)' and not parent.excited else ''}" + (" + ⁰₋₁e" if mode == "Electron capture" else "")
    equation = f"{left} → {daughter.text} + {particle}"
    given = {"Alpha (α)": (4, 2), "Beta minus (β⁻)": (0, -1), "Beta plus (β⁺)": (0, 1), "Electron capture": (0, 0), "Gamma (γ)": (0, 0)}[mode]
    sign = lambda x: f"({x})" if x < 0 else str(x)
    taken = (f"{parent.a} + 0", f"{parent.z} + (-1)") if mode == "Electron capture" else (str(parent.a), str(parent.z))
    balance = [f"Mass numbers: {taken[0]} = {a} + {given[0]}", f"Charges: {taken[1]} = {z} + {sign(given[1])}"]
    if mode == "Electron capture":
        balance = [f"Mass numbers: {taken[0]} = {a}", f"Charges: {taken[1]} = {z}"]
    steps = [WORDS[mode],
             f"Parent {parent.name}: {_parts(parent.z, parent.a)}",
             f"Daughter {daughter.name}: {_parts(z, a)}", *(b.replace("-", "−") for b in balance)]
    return Decay(parent, daughter, mode, equation, tuple(steps), _known(parent, mode))


# ---------- decay over time ----------
def show_time(seconds: float) -> str:
    """A time in the unit that suits its size."""
    if seconds >= 1e15 * YEAR:
        return f"{_n(seconds / YEAR)} years"
    for unit, size in (("trillion years", 1e12 * YEAR), ("billion years", 1e9 * YEAR), ("million years", 1e6 * YEAR), ("years", YEAR), ("days", 86400), ("h", 3600),
                       ("min", 60), ("s", 1), ("ms", 1e-3), ("µs", 1e-6)):
        if seconds >= size * 0.99999999:
            value = seconds / size
            return f"{float(_n(value)):,.0f} {unit}" if 1e5 <= value < 1e7 else f"{_n(value)} {unit}"
    return f"{_n(seconds)} s"


def half_life(nuclide: str) -> float:
    """Half-life in seconds, from the isotope table."""
    found = read_nuclide(nuclide)
    if found.excited:
        raise ValueError(f"The table lists ground states only. Type the half-life of {found.name} yourself.")
    data = found.data
    if data is None:
        raise ValueError(f"{found.name} isn't in the isotope table. Type its half-life yourself.")
    if data[2] and data[3]:
        return data[2] * _TABLE_UNITS[data[3]]
    if data[1] and not data[4]:
        raise ValueError(f"{found.name} is stable, so it has no half-life.")
    raise ValueError(f"No half-life is listed for {found.name}. Type it yourself.")


def _half_lives(count: float) -> None:
    if count > 1000:
        raise ValueError("That is more than 1000 half-lives: nothing measurable is left.")


def decay_solve(target: str, half: float | None = None, start: float | None = None, left: float | None = None,
                time: float | None = None) -> tuple[float, tuple[str, ...]]:
    """First-order decay solved for "left", "time", "start" or "half". Times in s. Returns (value, working)."""
    known = {"half": half, "start": start, "left": left, "time": time}
    names = {"half": "half-life", "start": "starting_amount", "left": "amount_left", "time": "time_passed"}
    known.pop(target)
    for key, value in known.items():
        if value is None:
            raise ValueError(f"Type the {names[key].replace('_', ' ')}.")
        _positive(**{names[key].capitalize(): value})
    if target in ("time", "half") and left >= start:
        raise ValueError("The amount left must be less than the starting amount.")
    steps = []
    if target == "half":
        k = integrated_rate(1, a0=start, at=left, t=time)
        value = math.log(2) / k
        steps = [f"k = ln({_n(start)} ÷ {_n(left)}) ÷ {show_time(time)} = {_n(k)} s⁻¹", f"t½ = ln 2 ÷ k = {show_time(value)}"]
        return value, tuple(steps)
    k = math.log(2) / half
    steps.append(f"k = ln 2 ÷ t½ = 0.69315 ÷ {show_time(half)} = {_n(k)} s⁻¹")
    if target == "time":
        value = integrated_rate(1, a0=start, at=left, k=k)
        steps += [f"t = ln({_n(start)} ÷ {_n(left)}) ÷ k = {show_time(value)}", f"That is {_n(value / half)} half-lives"]
        return value, tuple(steps)
    count = time / half
    _half_lives(count)
    steps.append(f"Half-lives passed = {show_time(time)} ÷ {show_time(half)} = {_n(count)}")
    if target == "left":
        value = integrated_rate(1, a0=start, k=k, t=time)
        steps.append(f"N = N₀ × (1/2)^{_n(count)} = {_n(start)} × {_n(value / start)} = {_n(value)}")
    else:
        value = integrated_rate(1, at=left, k=k, t=time)
        steps.append(f"N₀ = N × 2^{_n(count)} = {_n(left)} × {_n(value / left)} = {_n(value)}")
    return value, tuple(steps)


def decay_curve(half: float, start: float, until: float, points: int = 200) -> tuple[list[float], list[float]]:
    """(times in s, amounts) from 0 to `until`."""
    times = [until * i / points for i in range(points + 1)]
    return times, [start * 0.5 ** (t / half) for t in times]


# ---------- binding energy ----------
@dataclass(frozen=True)
class Binding:
    nuclide: Nuclide
    mass: float  # of the neutral atom, u
    defect: float  # u
    total: float  # MeV
    per_nucleon: float  # MeV
    steps: tuple[str, ...]

    @property
    def answer(self) -> str:
        return (f"Binding energy = {self.total:.5g} MeV\nPer nucleon = {self.per_nucleon:.4g} MeV\n"
                f"Mass defect = {self.defect:.6g} u")


def binding(nuclide: str) -> Binding:
    found = read_nuclide(nuclide)
    if found.excited:
        raise ValueError("The table lists ground states only. Leave out the m.")
    mass = _elements()[found.z - 1]["masses"].get(found.a)
    if mass is None:
        raise ValueError(f"No mass is listed for {found.name}.")
    hydrogen, n = _elements()[0]["masses"][1], found.a - found.z
    parts = found.z * hydrogen + n * NEUTRON
    defect = parts - mass
    total = defect * U_MEV
    steps = (f"{found.name}: {_parts(found.z, found.a)}, mass of the atom {mass:.6f} u",
             f"Separate parts = {found.z} × {hydrogen:.6f} + {n} × {NEUTRON:.6f} = {parts:.6f} u",
             "Hydrogen atoms stand in for protons, so that the electrons on both sides cancel",
             f"Mass defect = {parts:.6f} − {mass:.6f} = {defect:.6f} u",
             f"Binding energy = {defect:.6f} u × 931.494 MeV/u = {total:.5g} MeV",
             f"Per nucleon = {total:.5g} MeV ÷ {found.a} = {total / found.a:.4g} MeV")
    return Binding(found, mass, defect, total, total / found.a, steps)
