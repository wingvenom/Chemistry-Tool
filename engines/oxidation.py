"""Oxidation numbers: what is known about the elements, reading a formula piece by piece, and the rules.

  oxidation_numbers("Fe3O4")   every element, with the rule that decided it
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache

from engines.bonds import ELECTRONEGATIVITY
from engines.mol_props import SYMBOLS, parse_formula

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
