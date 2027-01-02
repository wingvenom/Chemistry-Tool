"""Salts in water at 25 °C: pH of a salt solution, and solubility against pH or a complex ion. No GUI imports.

Concentrations are mol/L and activities are ignored. Bad input raises ValueError with a sentence to show.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass

from engines import calc_engine as ce
from engines import phpka
from engines.mol_props import SYMBOLS, parse_formula

KW = phpka.KW
SOURCE = ("OpenStax, Chemistry 2e, Appendices H (Ka), I (Kb) and K (Kf), CC BY 4.0, 25 °C")

# acid: (its ions, one proton lost at a time; Ka values)
ACIDS = {"HF": (("F^-",), (6.4e-4,)), "HNO2": (("NO2^-",), (4.6e-4,)), "HCOOH": (("HCOO^-",), (1.8e-4,)),
         "CH3COOH": (("CH3COO^-",), (1.8e-5,)), "HClO": (("ClO^-",), (2.9e-8,)), "HCN": (("CN^-",), (4.9e-10,)),
         "H2CO3": (("HCO3^-", "CO3^2-"), (4.3e-7, 4.7e-11)), "H2SO3": (("HSO3^-", "SO3^2-"), (1.6e-2, 6.4e-8)),
         "H2C2O4": (("HC2O4^-", "C2O4^2-"), (6.0e-2, 6.1e-5)), "H2S": (("HS^-", "S^2-"), (8.9e-8, 1.0e-19)),
         "H3PO4": (("H2PO4^-", "HPO4^2-", "PO4^3-"), (7.5e-3, 6.2e-8, 4.2e-13))}
# base: (its conjugate acid, Kb)
BASES = {"NH3": ("NH4^+", 1.8e-5), "CH3NH2": ("CH3NH3^+", 4.4e-4), "(CH3)2NH": ("(CH3)2NH2^+", 5.9e-4),
         "(CH3)3N": ("(CH3)3NH^+", 6.3e-5), "C6H5NH2": ("C6H5NH3^+", 4.3e-10)}
STRONG_ACID, STRONG_BASE, OWN_ACID, OWN_BASE = "Strong acid", "Strong base", "Type Ka", "Type Kb"

# (metal, its charge, ligand): (Kf, ligands on each ion)
COMPLEXES = {("Ag", 1, "NH3"): (1.7e7, 2), ("Ag", 1, "CN"): (1e21, 2), ("Ag", 1, "SCN"): (1.2e10, 4), ("Ag", 1, "Cl"): (1.8e5, 2),
             ("Al", 3, "F"): (7e19, 6), ("Cd", 2, "NH3"): (1.3e7, 4), ("Cd", 2, "CN"): (3e18, 4), ("Co", 2, "NH3"): (1.3e5, 6),
             ("Co", 3, "NH3"): (2.3e33, 6), ("Cu", 1, "CN"): (1.0e16, 2), ("Cu", 2, "NH3"): (1.7e13, 4),
             ("Cu", 2, "CN"): (1.0e25, 4), ("Fe", 2, "CN"): (1.5e35, 6), ("Fe", 3, "CN"): (2e43, 6), ("Hg", 2, "Cl"): (1.1e16, 4),
             ("Ni", 2, "NH3"): (2.0e8, 6), ("Zn", 2, "CN"): (2.1e19, 4), ("Zn", 2, "OH"): (2e15, 4), ("Pb", 2, "I"): (3.0e4, 4)}


@dataclass(frozen=True)
class Found:
    answer: str
    steps: tuple[str, ...]
    value: float
    verdict: str = ""


def _n(x: float) -> str:
    return f"{x:.4g}"


def _positive(value: float | None, name: str) -> float:
    if value is None or not math.isfinite(value) or value <= 0:
        raise ValueError(f"{name} must be above zero.")
    return value


def _list(text: str, name: str) -> tuple[float, ...]:
    """ "4.3e-7, 4.7e-11" as numbers."""
    try:
        found = tuple(float(x) for x in text.split(",") if x.strip())
    except ValueError:
        raise ValueError(f"{name} is not a number.") from None
    if not found:
        raise ValueError(f"Type {name}.")
    if any(not math.isfinite(x) for x in found):
        raise ValueError(f"{name} is not a number.")
    return found


# ---------- pH of a salt solution ----------
def ions_of(acid: str, ka: str = "") -> tuple[str, ...]:
    """The ions an acid's salts can hold, from one proton lost to all of them."""
    if acid in ACIDS:
        return ACIDS[acid][0]
    if acid != OWN_ACID:
        return ()
    count = len([x for x in ka.split(",") if x.strip()])
    names = {2: ("HA^-", "A^2-"), 3: ("H2A^-", "HA^2-", "A^3-")}
    return names.get(count, ("A^-",))


def salt_ph(acid: str, base: str, conc: float, ion: str = "", ka: str = "", kb: str = "") -> Found:
    """pH of a salt made from `acid` and `base`. ka and kb, when given, replace the table's values.

    conc is the salt's, with one anion in each formula unit and as many 1+ ions as it takes to balance it.
    """
    _positive(conc, "The concentration")
    kas = () if acid == STRONG_ACID else _list(ka, "Ka") if ka.strip() or acid not in ACIDS else ACIDS[acid][1]
    kbs = () if base == STRONG_BASE else _list(kb, "Kb") if kb.strip() or base not in BASES else (BASES[base][1],)
    if any(k <= 0 for k in (*kas, *kbs)):
        raise ValueError("Ka and Kb must be above zero.")
    if acid in ACIDS and len(kas) != len(ACIDS[acid][1]):
        raise ValueError(f"{acid} needs {len(ACIDS[acid][1])} Ka value{'s, separated by commas' if len(ACIDS[acid][1]) > 1 else ''}.")
    if len(kas) > 3 or list(kas) != sorted(kas, reverse=True):
        raise ValueError("Give up to three Ka values, largest first.")
    if len(kbs) > 1:
        raise ValueError("Give one Kb value.")
    ions = ions_of(acid, ka)
    charge = ions.index(ion) + 1 if ion in ions else max(1, len(ions))
    anion = ions[charge - 1] if ions else "The anion"
    cation = BASES[base][0] if base in BASES else "BH^+"
    cations = charge * conc
    pkas = [-math.log10(k) for k in kas]
    acid_k = KW / kbs[0] if kbs else 0.0  # Ka of the cation

    def excess(ph: float) -> float:
        """Positive charge minus negative charge."""
        h = 10 ** -ph
        plus = cations * h / (h + acid_k) if kbs else cations
        minus = conc * sum(i * a for i, a in enumerate(phpka.alpha_fractions(ph, pkas))) if pkas else cations
        return h + plus - KW / h - minus

    low, high = -2.0, 16.0
    for _ in range(100):
        middle = (low + high) / 2
        low, high = (middle, high) if excess(middle) > 0 else (low, middle)
    ph = (low + high) / 2

    give = kas[charge] if charge < len(kas) else 0.0           # the anion as an acid
    take = KW / kas[charge - 1] if kas else 0.0                # the anion as a base
    steps, why = [], []
    if not kas:
        why.append("The anion comes from a strong acid, so it doesn't react with water")
    if not kbs:
        why.append("The cation comes from a strong base, so it doesn't react with water")
    if kbs:
        why.append(f"{cation} is the conjugate acid of a weak base, so it gives H+ to water")
        steps.append(f"Ka({cation}) = Kw ÷ Kb = 1e-14 ÷ {_n(kbs[0])} = {_n(acid_k)}")
    if kas:
        why.append(f"{anion} is the conjugate base of a weak acid, so it takes H+ from water")
        which = f"Ka{charge}" if len(kas) > 1 else "Ka"
        steps.append(f"Kb({anion}) = Kw ÷ {which} = 1e-14 ÷ {_n(kas[charge - 1])} = {_n(take)}")
    if give:
        why.append(f"{anion} can also give up another H+")
        steps.append(f"Ka({anion}) = Ka{charge + 1} = {_n(give)}")
    if bool(kbs) + bool(take) + bool(give) == 1:  # one reaction: the usual textbook way
        k, made, kind = (acid_k, "H+", "acid") if kbs else (take, "OH-", "base")
        x = (-k + math.sqrt(k * k + 4 * k * (cations if kbs else conc))) / 2
        start = cations if kbs else conc
        steps += [f"Call the {made} made x. Then:", f"x² ÷ ({_n(start)} − x) = {_n(k)}"]
        steps.append(f"x = {_n(x)} M")
        if kind == "base":
            steps.append(f"pOH = −log({_n(x)}) = {-math.log10(x):.2f}")
            steps.append(f"pH = 14 − pOH = {14 + math.log10(x):.2f}")
        else:
            steps.append(f"pH = −log({_n(x)}) = {-math.log10(x):.2f}")
    elif kbs or kas:
        sour, basic = max(acid_k, give), take
        sign = "about the same as" if 0.9 < sour / basic < 1.1 else "larger than" if sour > basic else "smaller than"
        steps.append(f"Compare them: the larger Ka, {_n(sour)}, is {sign} Kb, {_n(basic)}")
        if not give and charge == 1:
            steps.append(f"Shortcut when both ions react: pH ≈ ½(pKa of {cation} + pKa of the acid) = "
                         f"½({-math.log10(acid_k):.2f} + {pkas[0]:.2f}) = {(pkas[0] - math.log10(acid_k)) / 2:.2f}")
        elif give and not kbs:
            steps.append(f"Shortcut for an ion between two Ka values: pH ≈ ½(pKa{charge} + pKa{charge + 1}) = "
                         f"½({pkas[charge - 1]:.2f} + {pkas[charge]:.2f}) = {(pkas[charge - 1] + pkas[charge]) / 2:.2f}")
    if kas or kbs:
        steps.append(f"All equilibria together, water's included, balancing the charges: pH = {ph:.2f}")
    verdict = "neutral" if not (kas or kbs) else "very nearly neutral" if abs(ph - 7) < 0.05 else "acidic" if ph < 7 else "basic"
    return Found(f"pH = {ph:.2f}\nThe solution is {verdict}", (*(f"{w}." for w in why), *steps), ph, verdict)


# ---------- solids ----------
# anion: (charge, acid in ACIDS or None for a strong one). Longer names first when reading
_ANIONS = {"CH3COO": (1, "CH3COOH"), "CH3CO2": (1, "CH3COOH"), "C2H3O2": (1, "CH3COOH"), "HCOO": (1, "HCOOH"), "C2O4": (2, "H2C2O4"),
           "CO3": (2, "H2CO3"), "SO3": (2, "H2SO3"), "PO4": (3, "H3PO4"), "NO2": (1, "HNO2"), "ClO": (1, "HClO"), "CN": (1, "HCN"),
           "F": (1, "HF"), "S": (2, "H2S"), "OH": (1, ""), "Cl": (1, None), "Br": (1, None), "I": (1, None), "SCN": (1, None),
           "CrO4": (2, ""), "AsO4": (3, ""), "SO4": (2, ""), "IO3": (1, ""), "N3": (1, "")}


@dataclass(frozen=True)
class Solid:
    formula: str
    metal: str
    m: int        # cations in the formula
    charge: int   # of each cation
    anion: str
    n: int        # anions in the formula
    z: int        # size of the anion's charge

    @property
    def cation(self) -> str:
        return f"{self.metal}^{self.charge if self.charge > 1 else ''}+"

    @property
    def negative(self) -> str:
        return f"{self.anion}^{self.z if self.z > 1 else ''}-"

    @property
    def dissolving(self) -> str:
        def count(k):
            return f"{k} " if k > 1 else ""
        return f"{self.formula}(s) -> {count(self.m)}{self.cation} + {count(self.n)}{self.negative}"


def read_solid(formula: str) -> Solid:
    """ "Ca3(PO4)2" as its ions."""
    text = re.sub(r"\(s\)$", "", formula.strip())
    parse_formula(text)  # a clear message for anything that isn't a formula
    for anion in sorted(_ANIONS, key=len, reverse=True):
        match = re.fullmatch(rf"(NH4|Hg2|[A-Z][a-z]?|\(NH4\))(\d*)(?:\({anion}\)(\d+)|{anion}(\d*))", text)
        if not match:
            continue
        metal = match[1].strip("()")
        m, n, z = int(match[2] or 1), int(match[3] or match[4] or 1), _ANIONS[anion][0]
        if (metal in SYMBOLS or metal in ("NH4", "Hg2")) and metal != "H" and n * z % m == 0:
            return Solid(text, metal, m, n * z // m, anion, n, z)
    raise ValueError(f"'{formula.strip()}' isn't a salt I can split into ions. Write it like Mg(OH)2, CaF2 or Ca3(PO4)2.")


def _per_litre(solid: Solid, s: float) -> str:
    return f"{_n(s * ce.molar_mass(formula=solid.formula))} g/L"


def _ksp_text(solid: Solid) -> str:
    def part(ion, k):
        return f"[{ion}]" + (f"^{k}" if k > 1 else "")
    return f"{part(solid.cation, solid.m)} × {part(solid.negative, solid.n)}"


def _too_much(s: float) -> list[str]:
    return ["That is far more than a litre of water could hold, so in practice all of it dissolves at this pH."] if s > 10 else []


def _solubility(solid: Solid, s: float) -> str:
    if s > 10:
        return f"All of it dissolves at this pH\n(the formula gives {_n(s)} M)"
    return f"Solubility = {_n(s)} M\n= {_per_litre(solid, s)}"


def _check_ph(ph: float) -> float:
    if ph is None or not -1 <= ph <= 15:
        raise ValueError("The pH must be between -1 and 15.")
    return ph


AMPHOTERIC = ("Al", "Zn", "Pb", "Sn", "Cr", "Be", "Ga")


def hydroxide_solubility(formula: str, ksp: float, ph: float) -> Found:
    """Solubility of a hydroxide in a solution held at one pH."""
    solid = read_solid(formula)
    _positive(ksp, "Ksp")
    _check_ph(ph)
    if solid.anion != "OH":
        raise ValueError(f"{solid.formula} isn't a hydroxide. Use “Salt of a weak acid” for it.")
    oh = KW / 10 ** -ph
    s = ksp / oh ** solid.n
    steps = [solid.dissolving, f"pOH = 14 − {ph:g} = {14 - ph:g}", f"[OH^-] = 10^−{14 - ph:g} = {_n(oh)} M, kept there by the buffer",
             f"Ksp = {_ksp_text(solid)}", f"[{solid.cation}] = {_n(ksp)} ÷ ({_n(oh)})^{solid.n} = {_n(s)} M, which is the solubility",
             *_too_much(s)]
    alone = ce.molar_solubility(ksp, 1, solid.n)
    if alone * solid.n > 1e-6:  # otherwise water's own OH- decides
        steps.append(f"For comparison, in plain water it is {_n(alone)} M, as the OH^- it releases holds it back.")
    if solid.metal in AMPHOTERIC and ph > 9:
        steps.append(f"Careful: {solid.metal} hydroxide dissolves again in strong base as a complex ion, which this leaves out.")
    return Found(_solubility(solid, s), tuple(steps), s)


def weak_salt_solubility(formula: str, ksp: float, ph: float, pkas: str = "") -> Found:
    """Solubility of a salt whose anion picks up H+, in a solution held at one pH."""
    solid = read_solid(formula)
    _positive(ksp, "Ksp")
    _check_ph(ph)
    if solid.anion == "OH":
        raise ValueError(f"{solid.formula} is a hydroxide. Use “Hydroxide” for it.")
    acid = _ANIONS[solid.anion][1]
    if pkas.strip():
        values = list(_list(pkas, "The pKa"))
    elif acid:
        values = [-math.log10(k) for k in ACIDS[acid][1]]
    elif acid is None:
        values = []
    else:
        raise ValueError(f"Type the pKa of the acid that {solid.negative} comes from.")
    share = phpka.alpha_fractions(ph, values)[-1] if values else 1.0
    alone = ce.molar_solubility(ksp, solid.m, solid.n)
    s = alone * share ** (-solid.n / (solid.m + solid.n))
    steps = [solid.dissolving, f"Ksp = {_ksp_text(solid)}"]
    if values:
        steps.append(f"pKa {', '.join(f'{p:.2f}' for p in values)}: at pH {ph:g}, a fraction {_n(share)} of it stays as {solid.negative}. "
                     "The rest has picked up H+")
    else:
        steps.append(f"{solid.negative} comes from a strong acid, so it doesn't pick up H+ and the pH makes no difference.")
    a, b = (f"{k}s" if k > 1 else "s" for k in (solid.m, solid.n))
    steps += [f"With solubility s: [{solid.cation}] = {a}, [{solid.negative}] = {_n(share)} × {b}",
              f"{_n(ksp)} = ({a})^{solid.m} × ({_n(share)} × {b})^{solid.n}", f"s = {_n(s)} M", *_too_much(s)]
    if values:
        if not pkas.strip():
            steps.append("The pKa comes from OpenStax, Chemistry 2e, Appendix H.")
        steps.append(f"If no H+ were picked up it would be {_n(alone)} M, so this pH makes it {_n(s / alone)} times as soluble.")
    return Found(_solubility(solid, s), tuple(steps), s)


def complex_solubility(formula: str, ksp: float, ligand: str, conc: float, kf: float | None = None,
                       count: float | None = None) -> Found:
    """Solubility when the metal ion forms a complex, counting the ligand that gets used up."""
    solid = read_solid(formula)
    _positive(ksp, "Ksp")
    _positive(conc, "The ligand concentration")
    name = re.sub(r"(\^\d*)?[+-]$", "", ligand.strip())
    if not name:
        raise ValueError("Type the ligand, like NH3.")
    parse_formula(name)
    if name == solid.anion:
        raise ValueError(f"{name} is also the salt's own ion, which would push the other way. Choose a different ligand.")
    known = COMPLEXES.get((solid.metal, solid.charge, name))
    looked_up = bool(known) and kf is None and count is None
    if looked_up:
        kf, count = known
    if kf is None or count is None:
        raise ValueError(f"The table has no complex of {solid.cation} with {name}. Type Kf and the ligands per ion." if not known else
                         f"Type both Kf and the ligands per ion, or leave both blank for the table's {known[0]:g} and {known[1]}.")
    _positive(kf, "Kf")
    if count != int(count) or not 1 <= count <= 8:
        raise ValueError("The ligands per ion must be a whole number from 1 to 8.")
    p, m, n = int(count), solid.m, solid.n

    def at(free: float) -> tuple[float, float]:
        """(solubility, metal in the complex) when this much ligand is left."""
        grip = kf * free ** p
        s = (ksp * (1 + grip) ** m / (m ** m * n ** n)) ** (1 / (m + n))
        return s, m * s * grip / (1 + grip)

    low, high = 0.0, conc
    for _ in range(200):
        middle = (low + high) / 2
        low, high = (middle, high) if middle + p * at(middle)[1] < conc else (low, middle)
    free = (low + high) / 2
    s, bound = at(free)
    water, ignoring = at(0.0)[0], at(conc)[0]
    unit = f"{solid.metal}({name}){p if p > 1 else ''}"
    steps = [solid.dissolving + f", Ksp = {_n(ksp)}",
             f"{solid.cation} + {f'{p} ' if p > 1 else ''}{name} -> {unit} complex, Kf = {_n(kf)}"]
    if m == n == 1:
        steps += [f"Add them: K = Ksp × Kf = {_n(ksp)} × {_n(kf)} = {_n(ksp * kf)}",
                  f"With solubility s, {name} left is {_n(conc)} − {f'{p}s' if p > 1 else 's'}, so:",
                  f"{_n(ksp * kf)} = s² ÷ ({_n(conc)} − {f'{p}s' if p > 1 else 's'}){f'^{p}' if p > 1 else ''}"]
    else:
        steps.append(f"Both hold at once: Ksp = {_ksp_text(solid)}, and the ligand left is {_n(conc)} − {p} × [complex]")
    steps += [f"s = {_n(s)} M", f"Check: {_n(bound)} M of complex uses {_n(p * bound)} M of {name}, leaving {_n(free)} M",
              f"Without allowing for the ligand used up, it would come out as {_n(ignoring)} M.",
              f"In plain water it is {_n(water)} M, so the complex makes it {_n(s / water)} times as soluble."]
    if looked_up:
        steps.append("Kf comes from OpenStax, Chemistry 2e, Appendix K.")
    if solid.anion == "OH" and name == "NH3":
        steps.append("NH3 also makes OH^-, which holds a hydroxide back. That is left out, so the real value is lower.")
    return Found(f"Solubility = {_n(s)} M\n= {_per_litre(solid, s)}", tuple(steps), s)
