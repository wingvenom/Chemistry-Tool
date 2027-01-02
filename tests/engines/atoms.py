"""Atoms: electron configurations, Slater's rules, the hydrogen atom's lines and the photoelectric effect.

Nothing here draws. A configuration is a dict of {(n, l): electrons}, so (3, 2) is 3d.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from engines.common import C_LIGHT, H, _n, _positive
from engines.mol_props import SYMBOLS, _TABLE

Config = dict[tuple[int, int], int]
LETTERS = "spdf"
# the filling order: lowest n + l first, then lowest n
ORDER = tuple(sorted(((n, l) for n in range(1, 8) for l in range(min(n, 4))), key=lambda s: (sum(s), s[0])))
NOBLE = {"He": 2, "Ne": 10, "Ar": 18, "Kr": 36, "Xe": 54, "Rn": 86, "Og": 118}

# ---------- measured configurations ----------
CONFIG_SOURCE = "NIST Atomic Spectra Database, through the mendeleev 1.5.0 Python package"
# ground states that break the filling order. Only what lies outside the noble-gas core is listed.
EXCEPTIONS = {
    "Cr": "3d5 4s1", "Cu": "3d10 4s1", "Nb": "4d4 5s1", "Mo": "4d5 5s1", "Ru": "4d7 5s1", "Rh": "4d8 5s1",
    "Pd": "4d10", "Ag": "4d10 5s1", "La": "5d1 6s2", "Ce": "4f1 5d1 6s2", "Gd": "4f7 5d1 6s2",
    "Pt": "4f14 5d9 6s1", "Au": "4f14 5d10 6s1", "Ac": "6d1 7s2", "Th": "6d2 7s2", "Pa": "5f2 6d1 7s2",
    "U": "5f3 6d1 7s2", "Np": "5f4 6d1 7s2", "Cm": "5f7 6d1 7s2", "Lr": "5f14 7s2 7p1",
    "Ds": "5f14 6d9 7s1", "Rg": "5f14 6d10 7s1"}
# ions whose measured ground state isn't what "highest n leaves first" gives, outside the atom's noble-gas core
ION_EXCEPTIONS = {
    ("V", 1): "3d4", ("Co", 1): "3d8", ("Ni", 1): "3d9", ("Y", 1): "5s2", ("La", 1): "5d2", ("Ce", 1): "4f1 5d2",
    ("Ce", 2): "4f2", ("Lu", 1): "4f14 6s2", ("Lu", 2): "4f14 6s1", ("Hf", 1): "4f14 5d1 6s2", ("Ac", 1): "7s2",
    ("Ac", 2): "7s1", ("Th", 1): "6d1 7s2", ("Th", 2): "5f1 6d1", ("Th", 3): "5f1", ("Pa", 1): "5f2 7s2",
    ("U", 1): "5f3 7s2", ("U", 2): "5f4", ("Np", 2): "5f5", ("Cm", 1): "5f7 7s2", ("Cm", 2): "5f8",
    ("Rf", 1): "5f14 6d1 7s2", ("Rf", 2): "5f14 7s2", ("Rf", 3): "5f14 7s1", ("Db", 1): "5f14 6d2 7s2",
    ("Db", 2): "5f14 6d2 7s1", ("Sg", 1): "5f14 6d3 7s2", ("Sg", 2): "5f14 6d3 7s1", ("Bh", 1): "5f14 6d4 7s2",
    ("Bh", 2): "5f14 6d4 7s1", ("Hs", 1): "5f14 6d5 7s2", ("Hs", 2): "5f14 6d5 7s1", ("Hs", 3): "5f14 6d4 7s1"}


def name_of(subshell: tuple[int, int]) -> str:
    return f"{subshell[0]}{LETTERS[subshell[1]]}"


def capacity(subshell: tuple[int, int]) -> int:
    return 4 * subshell[1] + 2


def _filled(electrons: int) -> Config:
    """Electrons placed by the filling order alone."""
    config: Config = {}
    for subshell in ORDER:
        if electrons <= 0:
            break
        config[subshell] = min(electrons, capacity(subshell))
        electrons -= config[subshell]
    return config


def _read(text: str) -> Config:
    return {(int(part[0]), LETTERS.index(part[1])): int(part[2:]) for part in text.split()}


def _core(z: int) -> int:
    """Electrons in the noble gas before element z."""
    return max((n for n in NOBLE.values() if n < z), default=0)


def _tidy(config: Config) -> Config:
    return {s: config[s] for s in sorted(config) if config[s]}


def atomic_number(symbol: str) -> int:
    symbol = symbol.strip()
    if symbol not in SYMBOLS:
        raise ValueError(f"Unknown element '{symbol}'. Write the symbol, such as Fe.")
    return _TABLE.GetAtomicNumber(symbol)


def charge_limits(z: int) -> tuple[int, int]:
    """(most negative, most positive) charge shown: no further than the noble gas on either side."""
    gap = min(n for n in NOBLE.values() if n >= z) - z
    # f-block ions beyond these aren't met in chemistry, and after the f block 4f and 5f stay full
    cap = 4 if 58 <= z <= 71 else 5 if 93 <= z <= 103 else z - 68 if 72 <= z <= 86 else z - 100 if z > 103 else z - _core(z)
    return -gap if gap <= 4 else 0, min(8, cap)


def _rule_ion(config: Config, z: int, charge: int) -> Config:
    """Take electrons from the highest n first (s before d), and from the noble-gas core only at the end."""
    config, core = dict(config), set(_filled(_core(z)))
    for _ in range(charge):
        outer = [s for s in config if s not in core] or list(config)
        last = max(outer)
        config[last] -= 1
        if not config[last]:
            del config[last]
    return config


@dataclass(frozen=True)
class Electrons:
    """Everything the periodic table shows about the electrons of one atom or ion."""
    symbol: str
    z: int
    charge: int
    config: Config
    full: str  # "1s2 2s2 2p6", without superscripts: see pretty()
    short: str  # "[Ne] 3s1"
    valence: int
    unpaired: int
    notes: tuple[str, ...] = ()

    @property
    def magnetism(self) -> str:
        return "paramagnetic" if self.unpaired else "diamagnetic"


def write(config: Config) -> str:
    return " ".join(f"{name_of(s)}{n}" for s, n in sorted(config.items()))


def pretty(text: str) -> str:
    """ "[Ar] 3d5 4s1" with raised electron counts."""
    parts = [p if p.startswith("[") or len(p) < 3 else p[:2] + p[2:].translate(SUPERSCRIPT) for p in text.split()]
    return " ".join(parts)


SUPERSCRIPT = str.maketrans("0123456789+-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻")
SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")


def ion_name(symbol: str, charge: int) -> str:
    if not charge:
        return symbol
    size = "" if abs(charge) == 1 else str(abs(charge))
    return symbol + (size + ("+" if charge > 0 else "-")).translate(SUPERSCRIPT)


def core_of(found: Electrons) -> Config:
    """The closed noble-gas core inside an atom or ion: [Ar] for Fe, but [He] for Ne and O²⁻, so the outer shell is left."""
    return _filled(_core(found.z))


def _shorten(config: Config, z: int, charge: int) -> str:
    """Noble-gas notation. A neutral noble gas uses the one before it, and an ion such as Na+ is just [Ne]."""
    limit = z if not charge else 119
    for gas, count in sorted(NOBLE.items(), key=lambda item: -item[1]):
        core = _filled(count)
        if count < limit and all(config.get(s) == n for s, n in core.items()):
            return f"[{gas}] {write({s: n for s, n in config.items() if s not in core})}".strip()
    return write(config)


def unpaired_in(subshell: tuple[int, int], electrons: int) -> int:
    half = capacity(subshell) // 2
    return electrons if electrons <= half else 2 * half - electrons


def electrons(symbol: str, charge: int = 0) -> Electrons:
    """The ground state of an atom or ion in the gas phase."""
    z = atomic_number(symbol)
    low, high = charge_limits(z)
    if not low <= charge <= high:
        raise ValueError(f"{symbol} is shown with charges from {low:+d} to {high:+d}.")
    core, notes = _filled(_core(z)), []
    normal = _filled(z)
    atom = core | _read(EXCEPTIONS[symbol]) if symbol in EXCEPTIONS else normal
    if not charge:
        config = atom
        if atom != normal:
            notes.append(f"Exception: the filling order alone would give {pretty(_shorten(normal, z, 0))}.")
        if z > 103:
            notes.append("Predicted: too few atoms have been made to measure it fully.")
    elif charge < 0:
        config = dict(atom)
        for _ in range(-charge):
            place = next(s for s in ORDER if config.get(s, 0) < capacity(s))
            config[place] = config.get(place, 0) + 1
    else:
        config = rule = _rule_ion(atom, z, charge)
        if (symbol, charge) in ION_EXCEPTIONS:
            config = core | _read(ION_EXCEPTIONS[symbol, charge])
            notes.append(f"{'Predicted' if z > 103 else 'Measured'}. The usual rule (highest n leaves first) would give {pretty(_shorten(rule, z, charge))}.")
        elif any(l >= 2 for (n, l) in config if (n, l) not in core) and max(atom)[1] == 0 and max(atom) not in config:
            notes.append(f"{name_of(max(atom))} is emptied before {name_of(max(s for s in config if s not in core))}.")
    config = _tidy(config)
    return Electrons(symbol, z, charge, config, write(config) or "no electrons", _shorten(config, z, charge) or "no electrons",
                     _valence(config, atom, core), sum(unpaired_in(s, n) for s, n in config.items()), tuple(notes))


def _valence(config: Config, atom: Config, core: Config) -> int:
    """Electrons outside the noble-gas core. A full f subshell, or a d subshell full beneath two s electrons, isn't counted."""
    total = 0
    for (n, l), count in config.items():
        if (n, l) in core:
            continue
        inner_d = l == 2 and atom.get((n, 2)) == 10 and atom.get((n + 1, 0)) == 2
        if count == capacity((n, l)) and (l == 3 or inner_d):
            continue
        total += count
    return total


def shells(found: Electrons) -> list[int]:
    """Electrons in shells n = 1, 2, 3 and so on."""
    return [sum(c for (n, _), c in found.config.items() if n == shell) for shell in range(1, max((n for n, _ in found.config), default=0) + 1)]


def outer_zeff(symbol: str) -> float:
    """Slater's Z_eff on an outermost electron of the neutral atom: the trend across the periodic table. An estimate."""
    found = electrons(symbol)
    return slater(found, max(found.config))[0]


def boxes(subshell: tuple[int, int], count: int) -> list[str]:
    """Hund's rule: one spin up in each orbital first, then down. Each box is "", "↑" or "↑↓"."""
    size = 2 * subshell[1] + 1
    return ["↑↓" if i < count - size else "↑" if i < count else "" for i in range(size)]


def last_electron(found: Electrons) -> tuple[tuple[int, int], int, int, str]:
    """(subshell, m_l, sign of m_s, which electron is meant).

    Atoms: the last one added by the filling order. Cations: the next one to leave. m_l is counted up from -l.
    """
    if not found.config:
        raise ValueError(f"{ion_name(found.symbol, found.charge)} has no electrons.")
    if found.charge > 0:
        core = _filled(_core(found.z))
        place, which = max([s for s in found.config if s not in core] or list(found.config)), "the next one to be removed"
    else:
        place, which = max(found.config, key=ORDER.index), "the last one added by the filling order"
    size, count = 2 * place[1] + 1, found.config[place]
    return place, (count - 1) % size - place[1], 1 if count <= size else -1, which


def slater(found: Electrons, subshell: tuple[int, int]) -> tuple[float, float, tuple[str, ...]]:
    """(Z_eff, shielding S, working) felt by one electron of a subshell. An estimate."""
    config = found.config
    if not config.get(subshell):
        raise ValueError(f"There is no electron in {name_of(subshell)}.")
    n, l = subshell
    steps, total = [], 0.0

    def add(count, weight, where):
        nonlocal total
        if count:
            total += count * weight
            steps.append(f"{where}: {count} × {weight:.2f} = {count * weight:.2f}")

    if l < 2:
        same = sum(config.get((n, k), 0) for k in (0, 1)) - 1
        add(same, 0.30 if n == 1 else 0.35, f"others in {n}s" if n == 1 else f"others in {n}s, {n}p")
        add(sum(c for (m, _), c in config.items() if m == n - 1), 0.85, f"shell {n - 1}")
        add(sum(c for (m, _), c in config.items() if m < n - 1), 1.00, f"shells below {n - 1}")
    else:
        add(config[subshell] - 1, 0.35, f"others in {name_of(subshell)}")
        add(sum(c for (m, k), c in config.items() if m < n or m == n and k < l), 1.00, f"everything inside {name_of(subshell)}")
    steps.append(f"S = {total:.2f}")
    steps.append(f"Z_eff = Z − S = {found.z} − {total:.2f} = {found.z - total:.2f}")
    return found.z - total, total, tuple(steps)


# ---------- light ----------
EV = 1.602176634e-19  # J, exact
RYDBERG = 10973731.568157  # 1/m, CODATA 2022, for an infinitely heavy nucleus
RYDBERG_H = RYDBERG / (1 + 1 / 1836.152673426)  # for hydrogen's own nucleus
HYDROGEN_EV = H * C_LIGHT * RYDBERG_H / EV  # 13.598 eV
HYDROGEN_SOURCE = "Bohr model with the CODATA 2022 Rydberg constant, corrected for hydrogen's nucleus. Wavelengths are in vacuum"
SERIES = {1: "Lyman", 2: "Balmer", 3: "Paschen", 4: "Brackett", 5: "Pfund", 6: "Humphreys"}
VISIBLE = (380, 750)  # nm; where it ends differs from book to book
COLOURS = ((380, 450, "violet"), (450, 485, "blue"), (485, 500, "cyan"), (500, 565, "green"), (565, 590, "yellow"),
           (590, 625, "orange"), (625, 750.0001, "red"))
MOST_LEVEL = 100


def light_region(nm: float) -> str:
    """The colour of visible light, or the part of the spectrum it is in."""
    if nm < VISIBLE[0]:
        return "ultraviolet" if nm >= 10 else "X-ray" if nm >= 0.01 else "gamma ray"
    if nm > VISIBLE[1]:
        return "infrared" if nm < 1e6 else "microwave" if nm < 1e9 else "radio"
    return next(name for low, high, name in COLOURS if low <= nm < high)


def light_rgb(nm: float) -> str:
    """Roughly what a wavelength looks like, as #rrggbb. Grey when it can't be seen."""
    if not VISIBLE[0] <= nm <= VISIBLE[1]:
        return "#8a8a8a"
    points = ((380, (110, 0, 160)), (430, (90, 0, 255)), (460, (0, 70, 255)), (490, (0, 230, 240)), (520, (0, 220, 40)),
              (575, (245, 235, 0)), (605, (255, 140, 0)), (640, (255, 20, 0)), (750, (130, 0, 0)))
    for (a, first), (b, second) in zip(points, points[1:]):
        if nm <= b:
            part = (nm - a) / (b - a)
            return "#%02x%02x%02x" % tuple(round(x + (y - x) * part) for x, y in zip(first, second))
    raise AssertionError("unreachable")


def hydrogen_energy(n: int) -> float:
    """E_n in eV."""
    return -HYDROGEN_EV / n ** 2


@dataclass(frozen=True)
class Line:
    start: int
    end: int
    energy: float  # eV, positive
    nm: float
    absorbed: bool
    region: str
    series: str
    steps: tuple[str, ...]

    @property
    def answer(self) -> str:
        colour = f"{self.region}, visible" if VISIBLE[0] <= self.nm <= VISIBLE[1] else f"{self.region}, not visible"
        return (f"λ = {self.nm:.5g} nm ({colour})\nPhoton energy = {self.energy:.4g} eV\n"
                f"Light is {'absorbed' if self.absorbed else 'emitted'}")


def _level(value, which: str) -> int:
    if value is None or not math.isfinite(value) or value != int(value) or not 1 <= value <= MOST_LEVEL:
        raise ValueError(f"The {which} level must be a whole number from 1 to {MOST_LEVEL}.")
    return int(value)


def hydrogen_line(start: float, end: float) -> Line:
    """The photon when hydrogen's electron moves between two levels."""
    start, end = _level(start, "starting"), _level(end, "final")
    if start == end:
        raise ValueError("Choose two different levels: no light is involved when the electron stays where it is.")
    first, last = hydrogen_energy(start), hydrogen_energy(end)
    change, nm = last - first, 1e9 / (RYDBERG_H * abs(1 / start ** 2 - 1 / end ** 2))
    up, name = change > 0, SERIES.get(min(start, end), "")
    show = lambda value: f"{value:#.4g}".replace("-", "−", 1)
    steps = [f"E(n={start}) = −{HYDROGEN_EV:.3f} eV ÷ {start}² = {show(first)} eV",
             f"E(n={end}) = −{HYDROGEN_EV:.3f} eV ÷ {end}² = {show(last)} eV",
             f"ΔE = {show(last)} − ({show(first)}) = {show(change)} eV",
             "ΔE is positive, so the atom absorbs a photon" if up else "ΔE is negative, so the atom emits a photon",
             f"λ = hc ÷ |ΔE| = 1239.84 eV·nm ÷ {abs(change):.5g} eV = {nm:.5g} nm"]
    steps.append(f"In joules: {abs(change):.5g} eV × 1.6022e-19 J/eV = {abs(change) * EV:.4g} J")
    if name:
        steps.append(f"Lower level n = {min(start, end)}: part of the {name} series")
    return Line(start, end, abs(change), nm, up, light_region(nm), name, tuple(steps))


# ---------- photoelectric effect ----------
WORK_SOURCE = "HyperPhysics (Georgia State University), from the CRC Handbook of Chemistry and Physics"
# eV. Published values differ by a few tenths, as they depend on how clean the surface is and how it was cut
WORK_FUNCTIONS = {"Cs": 2.1, "K": 2.3, "Na": 2.28, "Ca": 2.9, "Mg": 3.68, "Al": 4.08, "Pb": 4.14, "Zn": 4.3, "Fe": 4.5, "Cu": 4.7,
                  "Ni": 5.01, "Au": 5.1}

WORK_UNITS = {"eV": (1, 0), "J": (1 / EV, 0)}
LIGHT_UNITS = {"nm": ("wavelength", 1e-9), "Hz": ("frequency", 1), "THz": ("frequency", 1e12)}


@dataclass(frozen=True)
class Photoelectric:
    photon: float  # eV
    kinetic: float | None  # eV, None below the threshold
    threshold_hz: float
    threshold_nm: float
    steps: tuple[str, ...]

    @property
    def answer(self) -> str:
        limits = f"Threshold frequency = {self.threshold_hz:.4g} Hz ({self.threshold_nm:.4g} nm)"
        if self.kinetic is None:
            return f"No electrons are emitted\n{limits}"
        return (f"Maximum electron energy = {self.kinetic:.3g} eV\n"
                f"Stopping voltage = {self.kinetic:.3g} V\n{limits}")


def photoelectric(work_ev: float, wavelength: float | None = None, frequency: float | None = None) -> Photoelectric:
    """Give the wavelength in m or the frequency in Hz."""
    if (wavelength is None) == (frequency is None):
        raise ValueError("Give either the wavelength or the frequency of the light.")
    _positive(work_function=work_ev, **({"wavelength": wavelength} if frequency is None else {"frequency": frequency}))
    if frequency is None:
        photon = H * C_LIGHT / wavelength / EV
        steps = [f"E(photon) = hc ÷ λ = 1239.84 eV·nm ÷ {_n(wavelength * 1e9)} nm = {photon:#.4g} eV"]
    else:
        photon = H * frequency / EV
        steps = [f"E(photon) = h × ν = 4.1357e-15 eV·s × {_n(frequency)} Hz = {photon:#.4g} eV"]
    hz = work_ev * EV / H
    steps.append(f"Threshold frequency = φ ÷ h = {_n(work_ev)} eV ÷ 4.1357e-15 eV·s = {hz:.4g} Hz")
    if photon < work_ev:
        steps.append(f"The photon has less energy than φ = {_n(work_ev)} eV, so brighter light wouldn't help: each electron takes up one photon")
        kinetic = None
    else:
        kinetic = photon - work_ev
        steps += [f"KE(max) = E(photon) − φ = {photon:#.4g} − {_n(work_ev)} = {kinetic:#.3g} eV",
                  f"In joules: {kinetic:#.3g} eV × 1.6022e-19 J/eV = {kinetic * EV:.3g} J",
                  f"Stopping voltage = KE(max) ÷ e = {kinetic:#.3g} V"]
    return Photoelectric(photon, kinetic, hz, C_LIGHT / hz * 1e9, tuple(steps))


def photoelectric_from(light: float, unit: str, work_ev: float) -> Photoelectric:
    """photoelectric() for a number typed in one of LIGHT_UNITS."""
    kind, size = LIGHT_UNITS[unit]
    return photoelectric(work_ev, **{kind: light * size})
