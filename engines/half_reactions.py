"""Half-reactions: writing, balancing and joining them, and splitting salts into the ions that react."""
from __future__ import annotations

import math
import re
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations

from engines.mol_props import parse_formula
from engines.oxidation import (GROUP_1, GROUP_2, HALOGENS, IONS, METALS, NEGATIVE, _SHAPES, _bare, _counts, _flat, _ion,
                               _parts, _shape, _split, _tally, _tokens, oxidation_numbers)
from engines.stoich import _nullspace


# ---------- half-reactions ----------
def _key(species: str) -> tuple:
    counts, charge = parse_formula(species)
    return frozenset(counts.items()), charge


WATER, PROTON, HYDROXIDE, ELECTRON = "H2O", "H+", "OH-", "e-"
MEDIUM = {_key(WATER): WATER, _key(PROTON): PROTON, _key("H3O+"): PROTON, _key(HYDROXIDE): HYDROXIDE}


def _side(terms) -> str:
    return " + ".join(f"{n} {s}" if n > 1 else s for s, n in terms) or "nothing"


def _write(net: dict[str, int], electrons: int = 0) -> str:
    """net: {species: + made, - used}. electrons: + taken up, - given off."""
    left = [(s, -n) for s, n in net.items() if n < 0]
    right = [(s, n) for s, n in net.items() if n > 0]
    if electrons > 0:
        left.append((ELECTRON, electrons))
    elif electrons < 0:
        right.append((ELECTRON, -electrons))
    return f"{_side(left)} -> {_side(right)}"


@dataclass(frozen=True)
class Half:
    """A half-reaction. electrons: + for a reduction, - for an oxidation."""
    net: tuple[tuple[str, int], ...]
    electrons: int

    @property
    def text(self) -> str:
        return _write(dict(self.net), self.electrons)

    def times(self, k: int) -> "Half":
        return Half(tuple((s, n * k) for s, n in self.net), self.electrons * k)

    def basic(self) -> "Half":
        """The same half-reaction in base: every H+ is neutralised by OH-."""
        net = Counter(dict(self.net))
        h = net.pop(PROTON, 0)
        net[WATER] += h
        net[HYDROXIDE] -= h
        return Half(tuple((s, n) for s, n in net.items() if n), self.electrons)


def _balance_half(used: list[str], made: list[str], helpers: list[str]) -> Half | None:
    """Balance with as few extra species as will do. None if there is no single answer."""
    fixed = list(dict.fromkeys(used + made))
    for extra in (h for size in range(3) for h in combinations(helpers, size)):
        for medium in ((), (PROTON,), (WATER,), (WATER, PROTON)):
            species = [*fixed, *(h for h in extra if h not in fixed), *(m for m in medium if m not in fixed), ELECTRON]
            parsed = [parse_formula(s) for s in species]
            elements = sorted({el for c, _ in parsed for el in c})
            rows = [[Fraction(c.get(el, 0)) for c, _ in parsed] for el in elements]
            rows.append([Fraction(q) for _, q in parsed])
            basis = _nullspace(rows, len(species))
            if len(basis) != 1 or not all(basis[0]):
                continue
            scale = math.lcm(*(v.denominator for v in basis[0]))
            values = [int(v * scale) for v in basis[0]]
            if (values[0] > 0) == (species[0] in used):
                values = [-v for v in values]
            amounts = dict(zip(species, values))
            if all(amounts[s] < 0 for s in used) and all(amounts[s] > 0 for s in made):
                common = math.gcd(*values)
                electrons = -amounts.pop(ELECTRON) // common
                return Half(tuple((s, n // common) for s, n in amounts.items()), electrons)
    return None


def _combine(oxidation: Half, reduction: Half) -> tuple[str, int, int, int]:
    """(overall equation, electrons in it, oxidation multiplier, reduction multiplier)."""
    lose, take = -oxidation.electrons, reduction.electrons
    n = math.lcm(lose, take)
    a, b = n // lose, n // take
    names, net = {}, Counter()
    for half in (reduction.times(b), oxidation.times(a)):
        for species, k in half.net:
            names.setdefault(_key(species), species)
            net[_key(species)] += k
    amounts = {names[k]: v for k, v in net.items() if v}
    if not amounts:
        raise ValueError("The two half-reactions cancel completely: they are the same one.")
    common = math.gcd(n, *amounts.values())
    return _write({s: v // common for s, v in amounts.items()}), n // common, a, b


# ---------- salts to ions, so the half-reactions show what really reacts ----------
_STRONG_ACIDS = {_counts(a): a[1:] if a[1] != "2" else a[2:] for a in ("HCl", "HBr", "HI", "HNO3", "HClO4", "HClO3", "H2SO4")}
_SOLUBLE = {"NO3", "ClO4", "ClO3", "C2H3O2", "CH3COO", "SO4", "Cl", "Br", "I"}


def _pieces(species: str) -> dict[str, int]:
    """Every ion a salt is made of, dissolved or not: {name: how many}."""
    bare = _bare(species)
    if parse_formula(bare)[1] or len(_parts(bare)) > 1:
        return {}
    tokens = _tokens(bare)
    whole = _tally(tokens)
    metals = METALS & set(whole)
    left, ions = _split(tokens, False, bool(metals))
    if not metals and "NH4" not in ions:
        return {}
    out = {_ion(ion, IONS[ion]): n for ion, n in ions.items()}
    for row in oxidation_numbers(bare):
        if row.element in left and row.value is not None and row.value.denominator == 1 and (
                row.element in metals and 0 < row.value < 5 or
                row.element in ("S", "Se", *HALOGENS) and row.value == NEGATIVE.get(row.element, -1)):
            out[_ion(row.element, int(row.value))] = left[row.element]
    return out


def _dissolve(species: str) -> dict[str, int]:
    """{ion: how many} for a strong electrolyte in water, or the species itself."""
    bare = _bare(species)
    whole = {bare: 1}
    counts, charge = parse_formula(bare)
    if charge or len(_parts(bare)) > 1:
        return whole
    acid = _STRONG_ACIDS.get(frozenset(counts.items()))
    if acid:
        return {PROTON: counts["H"], _ion(acid, -counts["H"]): 1}
    tokens = _tokens(bare)
    first, number, _ = tokens[0]
    ammonium = isinstance(first, tuple) and _SHAPES.get(_shape(first)) == "NH4"
    bare_ammonium = _shape(tokens[:2]) == (("N", 1), ("H", 4)) and len(tokens) > 2
    if first in GROUP_1 or ammonium or bare_ammonium:
        rest = tokens[2:] if bare_ammonium else tokens[1:]
        number = 1 if bare_ammonium else number
        cation = "NH4^+" if ammonium or bare_ammonium else f"{first}+"
        kinds = {el for el, *_ in _flat(rest)}
        if kinds == {"O", "H"}:
            return {cation: number, HYDROXIDE: number}
        if not rest or kinds <= {"O"} or kinds <= {"H"} or kinds <= {"N"} or kinds <= {"C"} or kinds <= {"P"}:
            return whole  # oxides, hydrides and the like react as solids
        what, n, text = rest[0]
        if len(rest) == 1 and (isinstance(what, tuple) or n == number * (1 if what in HALOGENS else .5)):
            return {cation: number, _ion(text, -number // n): n}
        body = bare[bare.index(rest[0][2], len(str(tokens[0][2]))):] if not bare_ammonium else bare[3:]
        if isinstance(what, tuple):
            return whole
        return {cation: number, _ion(body, -number): 1}
    ions = _pieces(bare)
    names = {re.sub(r"(\^\d*)?[+-]$", "", i) for i in ions}
    metal = names & METALS
    anions = names - metal
    if len(metal) != 1 or not anions or sum(parse_formula(i)[1] * n for i, n in ions.items()):
        return whole
    metal, = metal
    oxyhalide = metal in GROUP_2 and anions <= {"ClO", "OCl", "ClO2", "BrO3", "IO3", "MnO4"}
    solid = (anions & set(HALOGENS) and (metal in ("Ag", "Pb", "Hg", "Tl") or "Cu+" in ions)
             or "SO4" in anions and metal in ("Ag", "Pb", "Ca", "Sr", "Ba", "Hg"))
    return ions if (anions <= _SOLUBLE or oxyhalide) and not solid else whole
