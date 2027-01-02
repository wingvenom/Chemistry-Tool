"""Redox equations: what is oxidized and reduced, both half-reactions, and the balanced equation.

Pure Python; no GUI imports. Formulas are typed as everywhere else in the app: Cr2O7^2-, Fe^3+, KMnO4, CuSO4·5H2O.
Bad input raises ValueError with a sentence fit to show the user.

  oxidation_numbers("Fe3O4")                          every element, with the rule that decided it
  analyze("MnO4^- + Fe^2+ -> Mn^2+ + Fe^3+", "acid")  what is oxidized, both half-reactions, balance
  cell(find("Cu^2+ + 2 e- -> Cu"), find(...))         cathode, anode, overall equation, E°cell, n

analyze() is here. The rest is re-exported from engines.oxidation, engines.half_reactions and engines.potentials.
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction

from engines.half_reactions import (ELECTRON, HYDROXIDE, MEDIUM, PROTON, WATER, Half, _balance_half, _combine, _dissolve,
                                    _key, _pieces)
from engines.mol_props import parse_formula
from engines.oxidation import (GROUP_1, GROUP_2, HALOGENS, HIGHEST, IN_BRACKETS, IONS, LOWEST, METALS, MIXED, NEGATIVE,
                               NONMETALS, SPECIAL, UNLIKE, USUAL, Oxidation, _bare, oxidation_lines, oxidation_numbers,
                               signed)
from engines.potentials import POTENTIALS, SOURCE, Cell, Potential, _table_potential, cell, find, search
from engines.stoich import _split_equation, balance_equation

__all__ = ["oxidation_numbers", "analyze", "cell", "find", "search", "POTENTIALS", "SOURCE", "signed"]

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
