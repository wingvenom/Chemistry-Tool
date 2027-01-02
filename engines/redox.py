"""Oxidation numbers, redox equations and standard cells. Pure Python; no GUI imports.

Formulas are typed as everywhere else in the app: Cr2O7^2-, Fe^3+, KMnO4, CuSO4·5H2O.
Bad input raises ValueError with a sentence fit to show the user.

  oxidation_numbers("Fe3O4")                          every element, with the rule that decided it
  analyze("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "acid")  what is oxidized, both half-reactions, balance
  cell(find("Cu^2+ + 2 e- -> Cu"), find(...))         cathode, anode, overall equation, E°cell, n
"""
from __future__ import annotations

import math
import re
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

from engines.calc_engine import ELECTRONEGATIVITY, _nullspace, _split_equation, balance_equation
from engines.mol_props import SYMBOLS, parse_formula

__all__ = ["oxidation_numbers", "analyze", "cell", "find", "search", "POTENTIALS", "SOURCE", "signed"]

# ---------- what is known about the elements ----------
GROUP_1 = {"Li", "Na", "K", "Rb", "Cs", "Fr"}
GROUP_2 = {"Be", "Mg", "Ca", "Sr", "Ba", "Ra"}
NONMETALS = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "Ge", "As", "Se", "Br", "Sb", "Te", "I", "At",
             "He", "Ne", "Ar", "Kr", "Xe", "Rn"}
METALS = SYMBOLS - NONMETALS
HALOGENS = ("F", "Cl", "Br", "I")  # most electronegative first
# metals that nearly always have one value; only used when the charges leave more than one unknown
USUAL = {"Al": 3, "Zn": 2, "Cd": 2, "Ag": 1, "Sc": 3, "Y": 3, "La": 3, "B": 3}
# what the more electronegative partner takes when there is no better rule
NEGATIVE = {"Cl": -1, "Br": -1, "I": -1, "S": -2, "Se": -2, "Te": -2, "N": -3, "P": -3, "As": -3}
# highest value each element reaches in ordinary compounds (8 if not listed)
HIGHEST = {**dict.fromkeys(GROUP_1 | {"H"}, 1), **dict.fromkeys(GROUP_2 | {"Zn", "Cd", "Kr", "Hg", "O"}, 2),
           **dict.fromkeys(("B", "Al", "Ga", "In", "Tl", "Sc", "Y", "La", "Ag", "Ac"), 3),
           **dict.fromkeys(("C", "Si", "Ge", "Sn", "Pb", "Ti", "Zr", "Hf", "Ce", "Th", "Ni", "Co", "Cu"), 4),
           **dict.fromkeys(("N", "P", "As", "Sb", "Bi", "V", "Nb", "Ta", "Pd", "Au", "Pa"), 5),
           **dict.fromkeys(("S", "Se", "Te", "Cr", "Mo", "W", "Fe", "Rh", "Pt", "U"), 6),
           **dict.fromkeys(("Cl", "Br", "I", "Mn", "Tc", "Re", "Np"), 7), "F": 0}
LOWEST = {"O": -2, "S": -2, "Se": -2, "Te": -2, "N": -3, "P": -3, "As": -3, "Cl": -1, "Br": -1, "I": -1, "H": -1}

# Ions and ligands recognised inside a longer formula
IONS = {"NH4": 1, "OH": -1, "CN": -1, "SCN": -1, "OCN": -1, "NO3": -1, "NO2": -1, "NH2": -1, "ClO": -1, "ClO2": -1,
        "ClO3": -1, "ClO4": -1, "BrO3": -1, "IO3": -1, "IO4": -1, "MnO4": -1, "HCO3": -1, "HSO4": -1, "HSO3": -1,
        "H2PO4": -1, "C2H3O2": -1, "CH3COO": -1, "SO4": -2, "SO3": -2, "S2O3": -2, "S4O6": -2, "S2O8": -2, "CO3": -2,
        "C2O4": -2, "CrO4": -2, "Cr2O7": -2, "HPO4": -2, "SeO4": -2, "MoO4": -2, "WO4": -2, "SiO3": -2, "PO4": -3,
        "AsO4": -3, "AsO3": -3, "BO3": -3, "VO4": -3, "SiO4": -4, "P2O7": -4,
        # these only when written in brackets, because the letters are ambiguous without them
        "N3": -1, "OCl": -1, "NH3": 0, "H2O": 0, "CO": 0}
IN_BRACKETS = {"N3", "OCl", "NH3", "H2O", "CO"}


def _counts(text: str) -> frozenset:
    return frozenset(parse_formula(text)[0].items())


_PEROXO = "contains an O–O bond: S stays at its maximum of +6, and the two linked O atoms are -1"
_DISULFIDE = "contains S–S pairs, S2^2-, so each S is -1"
# formulas where the usual rules mislead: {counts: ({element: value}, why)}
SPECIAL = {
    **{_counts(f"{m}S2"): ({"S": -1, m: 2}, _DISULFIDE) for m in ("Fe", "Co", "Ni", "Mn")},
    _counts("TlI3"): ({"Tl": 1, "I": Fraction(-1, 3)}, "contains Tl+ and the triiodide ion I3^-, not Tl^3+"),
    _counts("CrO5"): ({"Cr": 6, "O": Fraction(-6, 5)}, "contains two peroxide groups: four O are -1 and one is -2"),
    _counts("SiC"): ({"Si": 4, "C": -4}, "carbon is the more electronegative of the two"),
}
# what really hides behind some averages: {counts: {element: ((value, atoms), ...)}}
MIXED = {**{_counts(f"{m}3O4"): {m: ((2, 1), (3, 2))} for m in ("Fe", "Mn", "Co")},
         _counts("Pb3O4"): {"Pb": ((2, 2), (4, 1))}, _counts("I3"): {"I": ((0, 2), (-1, 1))},
         _counts("S2O8"): {"O": ((-1, 2), (-2, 6))}}
# whole-number averages that still hide unlike atoms: (element, atoms, O atoms)
UNLIKE = {("N", 2, 1), ("N", 2, 3), ("S", 2, 3), ("S", 4, 6)}


def signed(value) -> str:
    """+6, -1, +8/3 or 0."""
    value = Fraction(value)
    return "0" if not value else f"{'+' if value > 0 else '-'}{abs(value)}"


def _ion(group: str, charge: int) -> str:
    """Fe and 2 -> Fe^2+; MnO4 and -1 -> MnO4^-; Cl and -1 -> Cl-."""
    if not charge:
        return group
    size = "" if abs(charge) == 1 else str(abs(charge))
    return f"{group}{'^' if size or group[-1].isdigit() else ''}{size}{'+' if charge > 0 else '-'}"


def _bare(species: str) -> str:
    return re.sub(r"\s*\((aq|s|l|g)\)$", "", species.strip()).strip()


# ---------- reading a formula piece by piece ----------
# A token is (element or tuple of tokens, how many, the text it came from).
def _tokens(body: str) -> tuple:
    out, pos = [], 0
    while pos < len(body):
        if body[pos] in "([":
            depth, end = 1, pos
            while depth:
                end += 1
                depth += (body[end] in "([") - (body[end] in ")]")
            inner, text, pos = _tokens(body[pos + 1:end]), body[pos + 1:end], end + 1
        else:
            text = re.match(r"[A-Z][a-z]?", body[pos:])[0]
            inner, pos = text, pos + len(text)
        number = re.match(r"\d*", body[pos:])[0]
        pos += len(number)
        out.append((inner, int(number or 1), text))
    return tuple(out)


def _shape(tokens) -> tuple:
    return tuple((_shape(what) if isinstance(what, tuple) else what, n) for what, n, _ in tokens)


_SHAPES = {_shape(_tokens(name)): name for name in IONS}


def _parts(formula: str) -> list[tuple[int, str]]:
    """The body of a formula without its charge, split at hydrate dots: [(how many, text)]."""
    s = _bare(formula)
    s = re.sub(r"(?:\^\d*)?[+-]$", "", s)
    found = []
    for part in re.split(r"[·.*]", s):
        lead = re.match(r"\d*", part)[0]
        found.append((int(lead or 1), part[len(lead):]))
    return found


def _tally(tokens, times=1) -> Counter:
    total: Counter = Counter()
    for what, n, _ in tokens:
        total.update(_tally(what, n * times) if isinstance(what, tuple) else {what: n * times})
    return total


def _split(tokens, organic: bool, metal: bool) -> tuple[Counter, Counter]:
    """(what is left, {ion name: how many}) after taking out the ions that can be recognised."""
    ions: Counter = Counter()

    def walk(items, times, outer):
        rest = []
        for what, n, text in items:
            if not isinstance(what, tuple):
                rest.append((what, n, text))
                continue
            name = _SHAPES.get(_shape(what))
            if name and (name != "CO" or metal):
                ions[name] += n * times
            else:
                rest.append((walk(what, n * times, True), n, text))
        flat = [t for t in rest if not isinstance(t[0], Counter)]
        for group, _n, _t in (t for t in rest if isinstance(t[0], Counter)):
            left.update(group)
        # then ions written without brackets, at the end (CuSO4) or the start (NH4Cl)
        for from_end in (True, False):
            for size in range(min(len(flat), 5), 0, -1):
                piece = flat[-size:] if from_end else flat[:size]
                name = _SHAPES.get(_shape(piece))
                alone = size == len(flat) and len(rest) == len(flat) and not outer and not ions
                allowed = name in ("NH4", "NH2") if organic else name and (from_end or name == "NH4")
                if name and allowed and name not in IN_BRACKETS and not alone:
                    ions[name] += times
                    flat = flat[:-size] if from_end else flat[size:]
                    break
        return _tally(flat, times)

    left: Counter = Counter()
    left.update(walk(tokens, 1, False))
    return +left, ions


# ---------- oxidation numbers ----------
@dataclass(frozen=True)
class Oxidation:
    element: str
    atoms: int
    value: Fraction | None  # None when the formula alone doesn't settle it
    rule: str
    average: bool = False
    where: str = ""  # the ion it sits in, when the same element has more than one value

    @property
    def text(self) -> str:
        place = f" in {self.where}" if self.where else ""
        if self.value is None:
            return f"{self.element}{place}: not settled by the formula alone"
        return f"{self.element}{place}: {signed(self.value)}{' (average)' if self.average else ''}"


def _hydrogen(whole: Counter) -> tuple[int | None, str]:
    partners = set(whole) - {"H"}
    if partners and partners <= METALS | {"B", "Si", "Ge"}:
        low = "a metal" if partners & METALS else f"{min(partners)}, which is less electronegative"
        return -1, f"H is -1 in a hydride, bonded to {low}"
    if "B" in partners and partners & {"C", "N", "P"} and not partners & {"O", *HALOGENS}:
        return None, "H could sit on B (-1) or on another nonmetal (+1)"
    return 1, "H is +1 when bonded to nonmetals"


def _check(element: str, value: Fraction, name: str) -> None:
    high, low = HIGHEST.get(element, 8), LOWEST.get(element, -4)
    if low <= value <= high:
        return
    limit = f"above its maximum of {signed(high)}" if value > high else f"below its minimum of {signed(low)}"
    raise ValueError(f"{element} would have to be {signed(value)} in {name}, which is {limit}. Check the formula and its "
                     f"charge." + (" If both are right, it has O–O bonds, which a formula alone can't place."
                                   if value > high and "O" in name else ""))


def _solve(counts: Counter, charge: int, whole: Counter, name: str, part: bool) -> dict:
    """{element: (value or None, rule)} for one unit that carries `charge`."""
    found: dict[str, tuple] = {}
    special = SPECIAL.get(frozenset(counts.items()))
    if special and sum(Fraction(v) * counts[el] for el, v in special[0].items()) == charge:
        return {el: (Fraction(v), f"{name} {special[1]}") for el, v in special[0].items()}

    if len(counts) == 1:
        (el, n), = counts.items()
        value = Fraction(charge, n)
        if part:
            why = f"{el} makes up the remaining charge of {signed(charge)}" + (f", shared by {n} atoms" if n > 1 else "")
        elif not charge:
            why = "a free element is always 0"
        elif n == 1:
            why = "a one-atom ion has its own charge as its oxidation number"
        elif el == "O":
            why = {Fraction(-1): "O is -1 in peroxides", Fraction(-1, 2): "O is -1/2 in superoxides"}.get(
                value, f"{n} atoms share the charge of {signed(charge)}")
        else:
            why = f"{n} atoms share the charge of {signed(charge)}"
        _check(el, value, name)
        return {el: (value, why)}

    def remaining():
        return Fraction(charge) - sum(v * counts[el] for el, (v, _) in found.items())

    def unknown():
        return [el for el in counts if el not in found]

    for el in counts:
        if el == "F":
            found[el] = Fraction(-1), "F is always -1 in compounds"
        elif el in GROUP_1:
            found[el] = Fraction(1), "group 1 metals are always +1 in compounds"
        elif el in GROUP_2:
            found[el] = Fraction(2), "group 2 metals are always +2 in compounds"
    if "H" in counts:
        value, why = _hydrogen(whole)
        if value is None:
            return {el: found.get(el, (None, why)) for el in counts}
        found["H"] = Fraction(value), why
    if "O" in counts:
        others = [el for el in unknown() if el != "O"]
        value = remaining() / counts["O"]
        if others:
            found["O"] = Fraction(-2), "O is -2 in most compounds"
            metal = others[0]
            if len(others) == 1 and metal in ("Zn", "Cd") and remaining() / counts[metal] == 4:
                found["O"] = Fraction(-1), f"O is -1 in peroxides ({metal} can't go above +2)"
        elif value == -2:
            found["O"] = value, "O is -2 in most compounds"
        elif "F" in counts and 0 <= value <= 2:
            found["O"] = value, "F is the only element more electronegative than O, so O can't be negative here"
        elif value in (Fraction(-1), Fraction(-1, 2), Fraction(-1, 3)):
            kind = {1: "peroxides", 2: "superoxides", 3: "ozonides"}[value.denominator]
            found["O"] = value, f"O is {signed(value)} in {kind}: the other elements are fixed, and O takes the rest"

    if len(unknown()) > 1:  # metals with one usual value
        for el in [e for e in unknown() if e in USUAL][:len(unknown()) - 1]:
            found[el] = Fraction(USUAL[el]), f"{el} is nearly always {signed(USUAL[el])} in compounds"
    organic = "C" in whole and "H" in whole and not METALS & set(whole)
    why_not = ""
    guessed = ""
    while len(unknown()) > 1:
        left = unknown()
        most = max(left, key=lambda e: ELECTRONEGATIVITY.get(e, 1.9 if e in METALS else 2.1))
        if {"N", "Cl"} <= set(left) and "O" not in counts:
            why_not = "N and Cl are almost equally electronegative, so the usual rules don't say which one is negative"
            break
        if organic and counts[most] > 1 and most in ("N", "S", "Se"):
            why_not = f"the {most} atoms may be bonded to each other, which needs the structure"
            break
        if "O" in counts and most not in HALOGENS and not (set(left) in ({"C", "N"}, {"C", "S"}) and "H" not in counts):
            why_not = (f"{most} is negative in some molecules with this formula and positive in others"
                       if most in NEGATIVE and organic else "")
            break
        if most not in NEGATIVE:
            break
        found[most] = Fraction(NEGATIVE[most]), (f"{most} is the more electronegative partner, so it takes its usual "
                                                 f"{signed(NEGATIVE[most])}")
        guessed = most
    left = unknown()
    if len(left) == 1:
        el, = left
        value = remaining() / counts[el]
        high = HIGHEST.get(el, 8)
        doubtful = value.denominator > 1 and guessed in ("N", "P", "As") or not -4 <= value <= high
        if guessed and guessed not in HALOGENS and doubtful:
            why_not = f"{guessed} at its usual {signed(NEGATIVE[guessed])} would leave {el} at {signed(value)}"
            del found[guessed]
        else:
            peroxo = (counts["S"], counts["O"]) in ((2, 8), (1, 5)) and el == "S" and value > 6
            if peroxo:
                total = remaining() + 2 * -counts["O"] - 6 * counts["S"]
                found["S"] = Fraction(6), f"{name} {_PEROXO}"
                found["O"] = total / counts["O"], f"{name} {_PEROXO}"
                return found
            top = HALOGENS[:HALOGENS.index(el)] if el in HALOGENS else ()
            lone = el in HALOGENS and not {"O", "N", *top} & set(counts)
            chain = el in ("Br", "I", "Cl") and counts[el] % 2 and counts[el] > 1 and value == Fraction(-1, counts[el])
            if lone and value != -1 and not chain:
                found[el] = Fraction(-1), f"{el} is -1 with a less electronegative partner"
            else:
                _check(el, value, name)
                shared = f" over {counts[el]} atoms" if counts[el] > 1 else ""
                told = [f"{counts[e]} × ({signed(v)})" for e, (v, _) in found.items()]
                found[el] = value, (f"{' + '.join(told)} + {counts[el]} × {el} = {signed(charge)}, "
                                    f"so {el} is {signed(value)}{shared}")
    left = unknown()
    if left:
        total = f"{' and '.join(left)} together must add up to {signed(remaining())}"
        for el in left:
            found[el] = None, total + (f"; {why_not}" if why_not else ", and no rule says how they share it")
    elif remaining():
        told = ", ".join(f"{counts[el]} × {el} at {signed(v)}" for el, (v, _) in found.items())
        total = sum(v * counts[el] for el, (v, _) in found.items())
        raise ValueError(f"The charges in {name} don't add up: {told} gives {signed(total)}, not {signed(charge)}. "
                         f"Check the formula and its charge.")
    return found


@lru_cache(maxsize=512)
def oxidation_numbers(formula: str) -> tuple[Oxidation, ...]:
    """The oxidation number of every element, with the rule that decided it."""
    counts, charge = parse_formula(formula)
    if not counts:
        raise ValueError("An electron has no oxidation number. Type a formula or an ion.")
    parts = _parts(formula)
    rows: list[tuple] = []  # element, atoms, value, rule, average, unit
    for index, (times, body) in enumerate(parts):
        tokens = _tokens(body)
        whole = _tally(tokens)
        own = charge if index == 0 else 0  # the charge belongs to the first part, waters are neutral
        if own and times > 1:
            raise ValueError(f"Write {formula.strip()} without the number in front.")
        rows += _units(tokens, whole, own, _ion(body, own), times)
    merged: dict[tuple, list] = {}
    for el, atoms, value, rule, average, unit in rows:
        row = merged.setdefault((el, value, average), [0, rule, unit])
        row[0] += atoms
    several = Counter(el for el, _v, _a in merged)
    found = [Oxidation(el, atoms, value, rule, average, unit if several[el] > 1 else "")
             for (el, value, average), (atoms, rule, unit) in merged.items()]
    order = list(dict.fromkeys(re.findall(r"[A-Z][a-z]?", formula)))
    return tuple(sorted(found, key=lambda row: order.index(row.element)))


def _units(tokens, whole: Counter, charge: int, name: str, times: int) -> list[tuple]:
    organic = "C" in whole and "H" in whole and not METALS & set(whole)

    def rows(counts, q, unit, n, part, note=""):
        out = []
        for el, (value, rule) in _solve(counts, q, whole if part else counts, unit, part).items():
            average = value is not None and (
                value.denominator > 1 or el == "C" and counts["C"] > 1
                or (el, counts[el], counts["O"]) in UNLIKE)
            hidden = MIXED.get(frozenset(counts.items()), {}).get(el)
            if hidden and average:
                rule += " (really " + " and ".join(f"{k} at {signed(v)}" for v, k in hidden) + ")"
            elif average and counts[el] > 1:
                rule += "; the atoms need not be alike, so this is an average"
            out.append((el, counts[el] * n, value, note + rule, average, unit))
        return out

    # one unknown is settled by the charges; two, or one element in two places, needs the ions inside
    simple, problem = None, None
    try:
        simple = rows(whole, charge, name, times, False)
    except ValueError as exc:
        problem = exc
    repeated = [el for el, n in Counter(t[0] for t in _flat(tokens)).items() if n > 1 and el not in ("H", "O", "C")]
    guesses = simple is None or any(r[2] is None for r in simple) or any("more electronegative partner" in r[3] for r in simple)
    if not guesses and not repeated or simple and _shape(tokens) in _SHAPES:
        return simple
    left, ions = _split(tokens, organic, bool(METALS & set(whole)))
    if not ions:
        if problem:
            raise problem
        return simple
    rest = charge - sum(IONS[ion] * n for ion, n in ions.items())
    if not left and rest:
        raise ValueError(f"The ions in {name} add up to {signed(charge - rest)}, not {signed(charge)}. Check the formula.")
    out = []
    if left:
        label = "".join(f"{el}{n if n > 1 else ''}" for el, n in left.items())
        seen = ", ".join(f"{n if n > 1 else ''}{' ' if n > 1 else ''}{_ion(ion, IONS[ion])}" for ion, n in ions.items())
        out += rows(left, rest, label if len(left) > 1 else name, times, True, f"with {seen} recognised, ")
    for ion, n in ions.items():
        unit = _ion(ion, IONS[ion])
        inside = Counter(parse_formula(ion)[0])
        out += [(el, k, v, f"in {unit}, {rule}", avg, unit)
                for el, k, v, rule, avg, _ in rows(inside, IONS[ion], unit, n * times, False)]
    return out


def _flat(tokens):
    for token in tokens:
        if isinstance(token[0], tuple):
            yield from _flat(token[0])
        else:
            yield token


def oxidation_lines(formula: str) -> tuple[list[str], tuple]:
    """(the rule behind each number, a table) for the calculator."""
    found = oxidation_numbers(formula)
    lines = [f"{r.element}{f' in {r.where}' if r.where else ''}: {r.rule}" for r in found]
    charge = parse_formula(formula)[1]
    if all(r.value is not None for r in found):
        sums = " + ".join(f"{r.atoms} × ({signed(r.value)})" for r in found)
        lines.append(f"Check: {sums} = {signed(charge)}")
    table = (("Element", "Atoms", "Each", "Total"),
             *((r.element + (f" ({r.where})" if r.where else ""), str(r.atoms),
                "?" if r.value is None else ("avg " if r.average else "") + signed(r.value),
                "?" if r.value is None else signed(r.value * r.atoms)) for r in found))
    return lines, table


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


# ---------- reading an equation ----------
MEDIA = {"As typed": "", "In acid": "acid", "In base": "base"}  # button -> analyze()'s medium


@dataclass(frozen=True)
class Change:
    element: str
    start: Fraction
    end: Fraction
    species: str  # the reactant it is in

    @property
    def text(self) -> str:
        inside = "" if _bare(self.species) == self.element else f" in {self.species}"
        return f"{self.element}{inside}, {signed(self.start)} to {signed(self.end)}"


@dataclass(frozen=True)
class RedoxResult:
    redox: bool
    balanced: str
    oxidized: tuple[Change, ...] = ()
    reduced: tuple[Change, ...] = ()
    oxidizing_agents: tuple[str, ...] = ()
    reducing_agents: tuple[str, ...] = ()
    electrons: int = 0
    oxidation: Half | None = None
    reduction: Half | None = None
    kind: str = ""  # "disproportionation", "comproportionation" or ""
    medium: str = ""
    steps: tuple[str, ...] = ()
    notes: tuple[str, ...] = ()
    e_cell: tuple[str, str, str] | None = None  # (cathode E°, anode E°, E°cell) when the table has both


def _states(species: str) -> dict[str, dict[Fraction, int]]:
    """{element: {oxidation number: atoms}}, with well-known averages taken apart."""
    hidden = MIXED.get(frozenset(parse_formula(species)[0].items()), {})
    out: dict[str, dict] = {}
    for row in oxidation_numbers(species):
        if row.value is None:
            raise ValueError(f"The oxidation numbers in {species} aren't settled by its formula: {row.rule}.")
        if row.element in hidden and row.average:
            out[row.element] = {Fraction(v): n for v, n in hidden[row.element]}
        else:
            slot = out.setdefault(row.element, {})
            slot[row.value] = slot.get(row.value, 0) + row.atoms
    return out


def _joined_carbon(left, right, states, balanced) -> bool:
    """True if only the averages of carbon move, as when an ester forms, and no carbon gains or loses."""
    if balanced is None:
        return False
    totals, organic = [], False
    for side in (balanced.reactants, balanced.products):
        totals.append(sum(n * v * k for n, s in side for v, k in states[s].get("C", {}).items()))
    for s in left + right:
        counts = parse_formula(s)[0]
        if "C" in counts and "H" not in counts:
            return False
        organic = organic or counts.get("C", 0) > 1
    return organic and totals[0] == totals[1]


def analyze(equation: str, medium: str = "") -> RedoxResult:
    """medium "" balances what was typed. "acid" or "base" adds H2O, H+ and OH- where needed."""
    if medium not in ("", "acid", "base"):
        raise ValueError("The solution must be acid or base.")
    left, right = _split_equation(equation)
    if any(_bare(s) in ("e-", "e^-") for s in left + right):
        raise ValueError("That is already a half-reaction. Type the full equation without electrons.")
    states = {s: _states(s) for s in dict.fromkeys(left + right)}
    try:
        balanced, problem = balance_equation(equation), None
    except ValueError as exc:
        balanced, problem = None, exc

    lost, gained = _changes(left, right, states, balanced, medium)
    notes = []
    if not lost and not gained:
        if balanced is None:
            raise ValueError(f"No element changes its oxidation number, so this isn't redox. It also doesn't balance: {problem}")
        if any("C" in states[s] for s in left) and _joined_carbon(left, right, states, balanced):
            notes.append("The average for C shifts only because molecules are joined or split. No electrons are transferred.")
        return RedoxResult(False, balanced.text, steps=tuple(_number_lines(states)), notes=tuple(notes))

    halves = [_half(changes, left, right, states) for changes in (lost, gained)]
    if not lost or not gained:
        made = halves[0] or halves[1]
        word, other = ("oxidation", "reduced") if lost else ("reduction", "oxidized")
        shown = f" On its own it is {made.basic().text if medium == 'base' else made.text}" if made else ""
        raise ValueError(f"Only an {word} was found, and nothing is {other}. A species is missing.{shown}"
                         .replace("an reduction", "a reduction"))
    oxidizing = _agents(gained, left, states)
    reducing = _agents(lost, left, states)
    basic = medium == "base" or not medium and any(_bare(s) in ("OH-", "OH^-", "NaOH", "KOH", "LiOH", "Ba(OH)2", "Ca(OH)2")
                                                  for s in left + right)
    oxidation, reduction = (h.basic() if h and basic else h for h in halves)
    steps = _number_lines(states)
    if oxidation and reduction and not (oxidation.electrons < 0 < reduction.electrons):
        oxidation = reduction = None
    if oxidation and reduction:
        steps += [f"Oxidation: {oxidation.text}", f"Reduction: {reduction.text}"]

    several = not medium and balanced is None and "unique" in str(problem) and bool(oxidation and reduction)
    if several:  # MnO4^- with H2O2: many balances conserve atoms, but only one matches the electrons
        notes.append("More than one set of coefficients conserves atoms here. This is the one where the electrons match.")
    if medium or several:
        if not (oxidation and reduction):
            raise ValueError(f"Couldn't split this into two half-reactions in {medium}. Check that every product is there, "
                             f"or type the whole equation and use As typed.")
        text, electrons, a, b = _combine(oxidation, reduction)
        steps.append(f"Match the electrons: oxidation × {a}, reduction × {b}")
        steps.append(f"Add and cancel: {text}")
        shown = {_key(s) for s, _ in (*oxidation.net, *reduction.net)}
        spare = [i for s in dict.fromkeys(left + right) for i in _dissolve(s) if _key(i) not in shown and _key(i) not in MEDIUM]
        typed = {_bare(s) for s in left + right}
        idle = [i for i in dict.fromkeys(spare) if i in typed and not parse_formula(i)[1]]
        ions = [i for i in dict.fromkeys(spare) if i not in idle]
        if ions:
            notes.append("Net ionic equation. Spectators left out: " + ", ".join(ions))
        if idle:
            notes.append("Left out because it isn't needed in either half-reaction: " + ", ".join(idle))
    else:
        if balanced is None:
            text = str(problem).rstrip(".") + "."
            raise ValueError(text if "unique" in text else
                             f"{text} If water, H+ or OH- was left out, choose In acid or In base to add it.")
        text = balanced.text
        electrons = _count_electrons(lost, gained, balanced, states)
        if electrons is None:
            raise ValueError("The electrons lost and gained don't match. Check the formulas and charges.")
        electrons = int(electrons) if electrons == int(electrons) else electrons
        if oxidation and reduction:
            steps.append("The half-reactions show the ions that react. Spectator ions are left out.")
        else:
            notes.append("No half-reactions shown: the formulas don't split into two ionic halves.")
        steps.append(f"Balanced: {text}")
    steps.append(f"Electrons: {electrons} lost and {electrons} gained in the equation as written")

    pairs = ({(c.element, c.start) for c in lost} & {(c.element, c.start) for c in gained},
             {(c.element, c.end) for c in lost} & {(c.element, c.end) for c in gained})
    kind = "disproportionation" if pairs[0] else "comproportionation" if pairs[1] else ""
    if kind:
        el, value = next(iter(pairs[0] or pairs[1]))
        steps.append(f"{el} at {signed(value)} is both oxidized and reduced: disproportionation" if pairs[0] else
                     f"{el} is both oxidized and reduced, and ends at {signed(value)}: comproportionation")
    if any(row.average for s in states for row in oxidation_numbers(s) if row.element in {c.element for c in lost + gained}):
        notes.append("Some oxidation numbers used here are averages over several atoms.")
    return RedoxResult(True, text, tuple(lost), tuple(gained), oxidizing, reducing, electrons, oxidation, reduction, kind,
                       "base" if basic else "acid" if medium or several else "", tuple(steps), tuple(notes),
                       _table_potential(oxidation, reduction))


def _number_lines(states) -> list[str]:
    return ["Oxidation numbers in " + s + ": " + ", ".join(
        f"{r.element} {signed(r.value)}{' (average)' if r.average else ''}" for r in oxidation_numbers(s)) for s in states]


def _spectator(el: str, species) -> bool:
    """True if `el` only ever sits in an ion that a dissolved salt sets free, like K in KMnO4."""
    found = [(s, ion) for s in species for ion in _dissolve(s) if el in parse_formula(ion)[0]]
    return bool(found) and all(ion != _bare(s) for s, ion in found)


def _changes(left, right, states, balanced, medium) -> tuple[list[Change], list[Change]]:
    """(oxidized, reduced), pairing each element's old and new values."""
    def values(side, el):
        return {v for s in side for v in states[s].get(el, {})}

    lost, gained, spare = [], [], []
    joined = any("C" in states[s] for s in left) and _joined_carbon(left, right, states, balanced)
    for el in dict.fromkeys(e for s in left + right for e in states[s]):
        if el == "C" and joined:
            continue
        before, after = values(left, el), values(right, el)
        if el in ("O", "H"):  # water, H+ or OH- may not have been typed
            usual = {Fraction(-2 if el == "O" else 1)}
            before, after = before | usual, after | usual
        if not before or not after:
            if medium and _spectator(el, left + right):
                continue  # left out of the net ionic equation anyway
            raise ValueError(f"{el} is only on one side of the equation.")
        if before == after:
            continue
        old, new = before - after or before, after - before or after
        if len(old) > 1 and len(before - after) == 0:  # no value disappears: take the nearest one above or below
            old = {min(before, key=lambda v: min(abs(v - n) for n in new))}
        if len(new) > 1 and len(after - before) == 0:
            new = {min(after, key=lambda v: min(abs(v - o) for o in old))}
        if len(old) > 1 and len(new) > 1:
            raise ValueError(f"{el} has several starting and final oxidation numbers, so the pairs aren't clear. "
                             f"Split this into separate reactions.")
        for a in sorted(old):
            for b in sorted(new):
                source = next((s for s in left if a in states[s].get(el, {})), WATER if el == "O" else PROTON)
                if el in ("O", "H") and a in (-2, 1):
                    source = _donor(el, a, left, states) or source
                (lost if b > a else gained).append(Change(el, a, b, _bare(source)))
        spare.append((el, before, after, old, new))
    ozone = next((s for s in left if _key(s) == _key("O3")), None)
    if lost and not gained and ozone:  # one O of each O3 is reduced, and the rest leaves as O2
        gained.append(Change("O", Fraction(0), Fraction(-2), _bare(ozone)))
    if bool(lost) != bool(gained):  # the same element may also go the other way, like H in NaH + H2O
        up = not lost
        for el, before, after, old, new in spare:
            usual = {Fraction(-2)} if el == "O" else {Fraction(1)} if el == "H" else set()
            for b in new:
                starts = [v for v in before | usual if v not in old and (v < b) == up and v != b]
                if starts:
                    a = starts[0]
                    source = _donor(el, a, left, states) or next((s for s in left if a in states[s].get(el, {})),
                                                                 WATER if el == "O" else PROTON)
                    (lost if up else gained).append(Change(el, a, b, _bare(source)))
                    break
            else:
                for a in old:
                    ends = [v for v in after | usual if v not in new and (v > a) == up and v != a]
                    if ends:
                        source = next(s for s in left if a in states[s].get(el, {}))
                        (lost if up else gained).append(Change(el, a, ends[0], _bare(source)))
                        break
            if lost and gained:
                break
    return lost, gained


def _donor(el: str, value, left, states) -> str | None:
    """Which typed reactant gives up H at +1 or O at -2: acids and water before anything else."""
    have = [s for s in left if value in states[s].get(el, {})]

    def rank(s):
        if _key(s) == _key(PROTON) or _key(s) == _key("H3O+"):
            return 0
        if el == "H" and re.match(r"H\d?[A-Z]", _bare(s)) and _key(s) != _key(WATER):
            return 1
        return 2 if _key(s) == _key(WATER) else 3
    return min(have, key=rank, default=None)


def _agents(changes, left, states) -> tuple[str, ...]:
    return tuple(dict.fromkeys(
        _bare(s) for c in changes for s in ([c.species] if c.element in ("O", "H") else
                                            [s for s in left if c.start in states[s].get(c.element, {})])))


def _count_electrons(lost, gained, balanced, states) -> Fraction | None:
    """Electrons moved in the balanced equation, or None if losses and gains don't agree."""
    def atoms(terms, el):
        found: Counter = Counter()
        for n, s in terms:
            for value, k in states[s].get(el, {}).items():
                found[value] += n * k
        return found

    up = down = Fraction(0)
    for el in dict.fromkeys(c.element for c in lost + gained):
        before, after = atoms(balanced.reactants, el), atoms(balanced.products, el)
        net = sum(v * k for v, k in after.items()) - sum(v * k for v, k in before.items())
        ways = [[c for c in side if c.element == el] for side in (lost, gained)]
        if not ways[1]:
            up += net
        elif not ways[0]:
            down -= net
        else:  # both ways: count one of them by a value that is used up, or newly made, and nothing else
            for index, mine in enumerate(ways):
                other = ways[1 - index]
                if all(c.start not in after and c.start not in {o.start for o in other} for c in mine):
                    part = sum(abs(c.end - c.start) * before[c.start] for c in mine)
                elif all(c.end not in before and c.end not in {o.end for o in other} for c in mine):
                    part = sum(abs(c.end - c.start) * after[c.end] for c in mine)
                else:
                    continue
                up += part if index == 0 else part + net
                down += part if index == 1 else part - net
                break
            else:
                return None
    return up if up == down and up > 0 else None


def _half(changes, left, right, states) -> Half | None:
    """Build one half-reaction from everything that is oxidized, or reduced, in it."""
    if not changes:
        return None
    used, made, helpers = [], [], []

    def core(species, el, value):
        for ion in _dissolve(species):
            if _key(ion) in MEDIUM:
                continue
            if value in _states(ion).get(el, {}):
                return ion
        return None

    for c in changes:
        for side, value, into in ((left, c.start, used), (right, c.end, made)):
            if (c.element, value) in (("O", -2), ("H", 1)):
                continue  # water or H+ is added by the balancing
            into += [ion for s in side if value in states[s].get(c.element, {}) and (ion := core(s, c.element, value))]
    if any(_key(s) == _key("O3") for s in used):
        made += [_bare(s) for s in right if _key(s) == _key("O2")]

    def unique(names):
        return list({_key(n): n for n in reversed(names)}.values())[::-1]

    used, made = unique(used), unique(made)
    mine = [set(dict(_key(s)[0])) - {"H", "O"} for s in (*used, *made)]
    inside = [set().union(*mine[:len(used)]), set().union(*mine[len(used):])]
    missing = inside[0] ^ inside[1]
    if missing:
        nearby = [i for s in left + right for i in _dissolve(s)]  # what was typed comes first
        nearby += [i for s in (*used, *made, *left, *right) for i in _pieces(s)]
        helpers = [h for h in unique(nearby) if missing & {el for el, _ in _key(h)[0]} and _key(h) not in
                   {_key(s) for s in (*used, *made)} and (len(_key(h)[0]) > 1 or sum(n for _, n in _key(h)[0]) == 1)]
    if [_key(s) for s in (*used, *made)] == [_key("O3"), _key("O2")]:
        return Half(((used[0], -1), (PROTON, -2), (made[0], 1), (WATER, 1)), 2)
    half = _balance_half(used, made, helpers[:6])
    if half:  # reject a balance that also changes the same element in some other way
        for el in {c.element for c in changes}:
            moved: Counter = Counter()
            for s, n in half.net:
                for value, k in _states(s).get(el, {}).items():
                    moved[value] += n * k
            if any(moved[v] for v in set(moved) - {x for c in changes if c.element == el for x in (c.start, c.end)}):
                return None
    return half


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


# ---------- standard reduction potentials ----------
SOURCE = "OpenStax, Chemistry 2e, Appendix L: Standard Electrode (Half-Cell) Potentials (CC BY 4.0), 25 °C"
# Values are the book's own digits. H3O+ is written as H+, and halves of molecules are doubled.
_TABLE = """
F2 + 2 e- -> 2 F- | 2.866 | fluorine fluoride
H2O2 + 2 H+ + 2 e- -> 2 H2O | 1.776 | hydrogen peroxide
Au+ + e- -> Au | 1.692 | gold
PbO2 + SO4^2- + 4 H+ + 2 e- -> PbSO4 + 2 H2O | 1.69 | lead battery sulfate
2 HClO + 2 H+ + 2 e- -> Cl2 + 2 H2O | 1.611 | hypochlorous acid chlorine
Ce^4+ + e- -> Ce^3+ | 1.61 | cerium
MnO4^- + 8 H+ + 5 e- -> Mn^2+ + 4 H2O | 1.507 | permanganate manganese
Au^3+ + 3 e- -> Au | 1.498 | gold
HClO + H+ + 2 e- -> Cl- + H2O | 1.482 | hypochlorous acid chloride
Cl2 + 2 e- -> 2 Cl- | 1.35827 | chlorine chloride
Cr2O7^2- + 14 H+ + 6 e- -> 2 Cr^3+ + 7 H2O | 1.232 | dichromate chromium
MnO2 + 4 H+ + 2 e- -> Mn^2+ + 2 H2O | 1.23 | manganese dioxide
O2 + 4 H+ + 4 e- -> 2 H2O | 1.229 | oxygen water
Pt^2+ + 2 e- -> Pt | 1.20 | platinum
ClO4^- + 2 H+ + 2 e- -> ClO3^- + H2O | 1.189 | perchlorate chlorate
Br2 + 2 e- -> 2 Br- | 1.0873 | bromine bromide
Pd^2+ + 2 e- -> Pd | 0.987 | palladium
NO3^- + 4 H+ + 3 e- -> NO + 2 H2O | 0.957 | nitrate nitric oxide
NO3^- + 3 H+ + 2 e- -> HNO2 + H2O | 0.92 | nitrate nitrous acid
2 Hg^2+ + 2 e- -> Hg2^2+ | 0.92 | mercury
ClO- + H2O + 2 e- -> Cl- + 2 OH- | 0.89 | hypochlorite bleach chloride
Hg^2+ + 2 e- -> Hg | 0.851 | mercury
Ag+ + e- -> Ag | 0.7996 | silver
Hg2^2+ + 2 e- -> 2 Hg | 0.7973 | mercury
Fe^3+ + e- -> Fe^2+ | 0.771 | iron
O2 + 2 H+ + 2 e- -> H2O2 | 0.695 | oxygen hydrogen peroxide
MnO4^- + 2 H2O + 3 e- -> MnO2 + 4 OH- | 0.558 | permanganate manganese dioxide
I2 + 2 e- -> 2 I- | 0.5355 | iodine iodide
Cu+ + e- -> Cu | 0.521 | copper
NiO2 + 2 H2O + 2 e- -> Ni(OH)2 + 2 OH- | 0.49 | nickel battery
O2 + 2 H2O + 4 e- -> 4 OH- | 0.401 | oxygen hydroxide
Fe(CN)6^3- + e- -> Fe(CN)6^4- | 0.36 | ferricyanide ferrocyanide iron
ClO4^- + H2O + 2 e- -> ClO3^- + 2 OH- | 0.36 | perchlorate chlorate
Cu^2+ + 2 e- -> Cu | 0.34 | copper
Hg2Cl2 + 2 e- -> 2 Hg + 2 Cl- | 0.26808 | calomel mercury chloride
AgCl + e- -> Ag + Cl- | 0.22233 | silver chloride
Cu^2+ + e- -> Cu+ | 0.153 | copper
Sn^4+ + 2 e- -> Sn^2+ | 0.151 | tin
S + 2 H+ + 2 e- -> H2S | 0.142 | sulfur hydrogen sulfide
NO3^- + H2O + 2 e- -> NO2^- + 2 OH- | 0.10 | nitrate nitrite
2 H+ + 2 e- -> H2 | 0.00 | hydrogen standard electrode SHE
MnO2 + 2 H2O + 2 e- -> Mn(OH)2 + 2 OH- | -0.05 | manganese dioxide
Pb^2+ + 2 e- -> Pb | -0.1262 | lead
CrO4^2- + 4 H2O + 3 e- -> Cr(OH)3 + 5 OH- | -0.13 | chromate chromium
Sn^2+ + 2 e- -> Sn | -0.1375 | tin
Ni^2+ + 2 e- -> Ni | -0.257 | nickel
Co^2+ + 2 e- -> Co | -0.28 | cobalt
In^3+ + 3 e- -> In | -0.3382 | indium
PbSO4 + 2 e- -> Pb + SO4^2- | -0.3505 | lead battery sulfate
Cd^2+ + 2 e- -> Cd | -0.4030 | cadmium
Cr^3+ + e- -> Cr^2+ | -0.407 | chromium
Fe^2+ + 2 e- -> Fe | -0.447 | iron
S + 2 e- -> S^2- | -0.47627 | sulfur sulfide
Ga^3+ + 3 e- -> Ga | -0.549 | gallium
Cr^3+ + 3 e- -> Cr | -0.744 | chromium
Zn^2+ + 2 e- -> Zn | -0.7618 | zinc
2 H2O + 2 e- -> H2 + 2 OH- | -0.8277 | water hydrogen hydroxide
Fe(OH)2 + 2 e- -> Fe + 2 OH- | -0.88 | iron hydroxide
Cr^2+ + 2 e- -> Cr | -0.913 | chromium
Mn^2+ + 2 e- -> Mn | -1.185 | manganese
V^2+ + 2 e- -> V | -1.19 | vanadium
Zn(OH)2 + 2 e- -> Zn + 2 OH- | -1.245 | zinc hydroxide
Ti^2+ + 2 e- -> Ti | -1.630 | titanium
Al^3+ + 3 e- -> Al | -1.662 | aluminum aluminium
U^3+ + 3 e- -> U | -1.79 | uranium
Be^2+ + 2 e- -> Be | -1.847 | beryllium
Mg^2+ + 2 e- -> Mg | -2.372 | magnesium
La^3+ + 3 e- -> La | -2.52 | lanthanum
Na+ + e- -> Na | -2.71 | sodium
Ca^2+ + 2 e- -> Ca | -2.868 | calcium
Sr^2+ + 2 e- -> Sr | -2.89 | strontium
Ba^2+ + 2 e- -> Ba | -2.912 | barium
K+ + e- -> K | -2.931 | potassium
Rb+ + e- -> Rb | -2.98 | rubidium
Li+ + e- -> Li | -3.04 | lithium
"""


@dataclass(frozen=True)
class Potential:
    text: str
    e0: Decimal  # as printed, so the last digit is known
    words: str
    half: Half

    @property
    def couple(self) -> str:
        """Short name: Cu^2+ / Cu."""
        def main(sign):
            return " + ".join(s for s, n in self.half.net if n * sign > 0 and _key(s) not in MEDIUM) or "H2O"
        if self.text.startswith("2 H+ +"):
            return "H+ / H2"
        return f"{main(-1)} / {main(1)}"

    @property
    def volts(self) -> str:
        return f"{self.e0:+f} V" if self.e0 else "0.00 V"


def _read_half(text: str) -> Half:
    net, electrons = {}, 0
    for side, sign in zip(text.split(" -> "), (-1, 1)):
        for term in side.split(" + "):
            number, _, species = term.rpartition(" ")
            if species == ELECTRON:
                electrons = int(number or 1)
            else:
                net[species] = sign * int(number or 1)
    return Half(tuple(net.items()), electrons)


POTENTIALS = tuple(Potential(text, Decimal(e0), words, _read_half(text))
                   for text, e0, words in (map(str.strip, line.split("|")) for line in _TABLE.strip().splitlines()))


def _plain(text: str) -> str:
    """For searching: Cu2+, Cu^2+ and Cu²⁺ are the same."""
    return text.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻₀₁₂₃₄₅₆₇₈₉−", "0123456789+-0123456789-")).replace("^", "")


def search(words: str) -> list[Potential]:
    """Table rows that contain every word typed: a symbol, an ion or a name. Blank gives them all."""
    wanted = _plain(words).split()

    def match(row, word):
        species = [_plain(s) for s, _ in row.half.net]
        if word in species:
            return 3
        if re.fullmatch(r"[A-Z][a-z]?", word) and word in SYMBOLS:  # Co is cobalt, not copper or CO
            return 2 if any(word in dict(_key(s)[0]) for s, _ in row.half.net) else 0
        low = word.lower()
        if any(name.startswith(low) for name in row.words.lower().split()):
            return 2
        return int(any(low in s.lower() for s in species))

    scored = [(min((match(row, w) for w in wanted), default=1), row) for row in POTENTIALS]
    best = [row for score, row in scored if score >= 2]
    return best or [row for score, row in scored if score]


def find(text: str) -> Potential:
    for row in POTENTIALS:
        if row.text == text:
            return row
    raise ValueError("Pick two half-reactions from the table.")


def _ratio(half: Half) -> frozenset:
    """The same for a half-reaction however it is multiplied or whichever way it runs."""
    return frozenset((_key(s), Fraction(n, half.electrons)) for s, n in half.net)


def _difference(cathode: Decimal, anode: Decimal) -> str:
    """Cathode minus anode, to the decimal places of the less precise value (hydrogen's zero is exact)."""
    places = [-v.as_tuple().exponent for v in (cathode, anode) if v] or [2]
    return f"{cathode - anode:.{min(places)}f}"


def _table_potential(oxidation, reduction):
    if not (oxidation and reduction):
        return None
    rows = {_ratio(p.half): p for p in POTENTIALS}
    anode, cathode = rows.get(_ratio(oxidation)), rows.get(_ratio(reduction))
    if not anode or not cathode:
        return None
    return cathode.volts, anode.volts, _difference(cathode.e0, anode.e0)


@dataclass(frozen=True)
class Cell:
    cathode: Potential
    anode: Potential
    overall: str
    e_cell: str  # volts, rounded to the places the table supports
    n: int
    verdict: str  # as calc_engine.spontaneity
    flow: str
    steps: tuple[str, ...]
    notes: tuple[str, ...] = ()


def cell(first: Potential, second: Potential, cathode: int = 0) -> Cell:
    """Join two table rows. cathode: 0 puts the higher E° there, 1 or 2 forces that half-reaction."""
    if first is second or first.text == second.text:
        raise ValueError("Pick two different half-reactions.")
    top, bottom = first, second
    if cathode == 2 or not cathode and second.e0 > first.e0:
        top, bottom = second, first
    backwards = Half(tuple((s, -n) for s, n in bottom.half.net), -bottom.half.electrons)
    overall, n, a, b = _combine(backwards, top.half)
    e = _difference(top.e0, bottom.e0)
    value = top.e0 - bottom.e0
    verdict = "at equilibrium" if not value else "spontaneous" if value > 0 else "nonspontaneous"
    shown = [f"({v:f})" if v < 0 else f"{v:f}" if v else "0.00" for v in (top.e0, bottom.e0)]
    steps = (f"Cathode (reduction): {top.text}, E° = {top.volts}",
             f"Anode (oxidation, reversed): {backwards.text}, table E° = {bottom.volts}",
             f"Match the electrons: cathode × {b}, anode × {a}",
             f"Overall: {overall}",
             f"E°cell = E°(cathode) − E°(anode) = {shown[0]} − {shown[1]} = {e} V",
             "E° values are never multiplied by the coefficients: a potential is energy per charge, not a total")
    notes = []
    sides = [{_key(s) for s, _ in p.half.net} for p in (top, bottom)]
    acid, base = _key(PROTON), _key(HYDROXIDE)
    if acid in sides[0] and base in sides[1] or base in sides[0] and acid in sides[1]:
        notes.append("One half-reaction is written for acid and the other for base, so the two sides must be kept in "
                     "separate solutions.")
    if value < 0:
        notes.append(f"It only runs if a power supply gives more than {e.lstrip('-')} V (electrolysis).")
    flow = f"{bottom.couple} (anode) to {top.couple} (cathode), through the wire"
    return Cell(top, bottom, overall, e, n, verdict, flow, steps, tuple(notes))
