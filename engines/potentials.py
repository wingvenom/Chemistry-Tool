"""Standard reduction potentials, and the cells made from them.

  cell(find("Cu^2+ + 2 e- -> Cu"), find(...))   cathode, anode, overall equation, E°cell, n
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction

from engines.half_reactions import ELECTRON, HYDROXIDE, MEDIUM, PROTON, Half, _combine, _key
from engines.mol_props import SYMBOLS

# ---------- the table ----------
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


# ---------- cells ----------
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
