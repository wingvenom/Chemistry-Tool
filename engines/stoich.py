"""Formulas and equations: molar mass, percent composition, balancing, net ionic equations, yields.

Masses are in grams. Bad input raises ValueError with a message fit to show the user.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from fractions import Fraction
from functools import reduce

from rdkit import Chem

from engines.common import _TABLE, _positive
from engines.mol_props import SYMBOLS, parse_formula


# ---------- mass ----------
def molar_mass(formula: str | None = None, smiles: str | None = None) -> float:
    """Average molar mass (g/mol) from a formula OR a SMILES string."""
    if (formula is None) == (smiles is None):
        raise ValueError("Give exactly one of formula or smiles.")
    if smiles is not None:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None or not mol.GetNumAtoms():
            raise ValueError(f"Invalid SMILES: '{smiles}'")
        mol = Chem.AddHs(mol)
        return sum(_TABLE.GetAtomicWeight(a.GetSymbol()) for a in mol.GetAtoms())
    counts, _ = parse_formula(formula)
    return sum(_TABLE.GetAtomicWeight(el) * n for el, n in counts.items())


def grams_to_moles(grams: float, mm: float) -> float:
    """Moles from a mass in g and a molar mass in g/mol."""
    _positive(molar_mass=mm)
    return grams / mm


def moles_to_grams(moles: float, mm: float) -> float:
    """Mass in g from moles and a molar mass in g/mol."""
    _positive(molar_mass=mm)
    return moles * mm


# ---------- balancing ----------
@dataclass(frozen=True)
class BalancedEquation:
    reactants: tuple[tuple[int, str], ...]
    products: tuple[tuple[int, str], ...]

    @property
    def text(self) -> str:
        def side(terms):
            return " + ".join(f"{n if n > 1 else ''}{' ' if n > 1 else ''}{s}" for n, s in terms)
        return f"{side(self.reactants)} -> {side(self.products)}"


def _split_equation(equation: str) -> tuple[list[str], list[str]]:
    sides = re.split(r"<=>|->|→|⇌|=", equation)
    if len(sides) != 2:
        raise ValueError("Write the equation as: reactants -> products")
    result = []
    for side in sides:
        terms = [t.strip() for t in re.split(r"\s+\+\s*|\+(?=[A-Z\[(e])", side.strip())]
        terms = [re.sub(r"^\d+\s*(?=[A-Z\[(e])", "", t) for t in terms]  # old coefficients
        if not all(terms):
            raise ValueError("A side of the equation has a missing species.")
        result.append(terms)
    return result[0], result[1]


def _nullspace(rows: list[list[Fraction]], width: int) -> list[list[Fraction]]:
    pivots: list[int] = []
    r = 0
    for col in range(width):
        pivot = next((i for i in range(r, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[r], rows[pivot] = rows[pivot], rows[r]
        rows[r] = [v / rows[r][col] for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col]:
                rows[i] = [a - rows[i][col] * b for a, b in zip(rows[i], rows[r])]
        pivots.append(col)
        r += 1
    basis = []
    for free in (c for c in range(width) if c not in pivots):
        vector = [Fraction(0)] * width
        vector[free] = Fraction(1)
        for i, col in enumerate(pivots):
            vector[col] = -rows[i][free]
        basis.append(vector)
    return basis


def balance_equation(equation: str) -> BalancedEquation:
    """Smallest whole-number coefficients, conserving atoms and charge."""
    left, right = _split_equation(equation)
    species = left + right
    parsed = [parse_formula(s) for s in species]
    signs = [1] * len(left) + [-1] * len(right)
    only_left = {e for c, _ in parsed[:len(left)] for e in c}
    only_right = {e for c, _ in parsed[len(left):] for e in c}
    if only_left != only_right:
        raise ValueError("Elements on only one side: " + ", ".join(sorted(only_left ^ only_right)))
    rows = [[Fraction(s * c.get(e, 0)) for (c, _), s in zip(parsed, signs)] for e in sorted(only_left)]
    rows.append([Fraction(s * q) for (_, q), s in zip(parsed, signs)])
    basis = _nullspace(rows, len(species))
    if not basis:
        raise ValueError("This equation cannot be balanced. Check formulas and charges.")
    if len(basis) > 1:
        raise ValueError("No unique balance: it combines independent reactions, or a species "
                         "is repeated. Split it into separate equations.")
    scale = math.lcm(*(v.denominator for v in basis[0]))
    values = [int(v * scale) for v in basis[0]]
    divisor = reduce(math.gcd, values)
    values = [v // divisor for v in values]
    if all(v <= 0 for v in values):
        values = [-v for v in values]
    if not all(v > 0 for v in values):
        raise ValueError("Cannot balance with every species on its stated side. "
                         "Check for a missing or misplaced species.")
    terms = list(zip(values, species))
    return BalancedEquation(tuple(terms[:len(left)]), tuple(terms[len(left):]))


# ---------- empirical formula and percent composition ----------
@dataclass(frozen=True)
class EmpiricalResult:
    formula: str
    counts: dict[str, int]
    mass: float
    molecular_formula: str | None = None


def _hill(counts: dict[str, int]) -> str:
    first = ["C", "H"] if "C" in counts else []
    order = [e for e in first if e in counts] + sorted(e for e in counts if e not in first)
    return "".join(f"{e}{counts[e] if counts[e] > 1 else ''}" for e in order)


def empirical_formula(amounts: dict[str, float], *, percent: bool = False,
                      molar_mass_hint: float | None = None, tolerance: float = 0.1,
                      max_multiplier: int = 8) -> EmpiricalResult:
    """From element masses (g) or mass percentages (percent=True, must total about 100)."""
    if not amounts:
        raise ValueError("Enter at least one element.")
    for element, value in amounts.items():
        if element not in SYMBOLS:
            raise ValueError(f"Unknown element '{element}'")
        _positive(**{element: value})
    if percent and abs(sum(amounts.values()) - 100) > 1:
        raise ValueError(f"Percentages total {sum(amounts.values()):.2f}, not 100.")
    moles = {e: v / _TABLE.GetAtomicWeight(e) for e, v in amounts.items()}
    low = min(moles.values())
    for k in range(1, max_multiplier + 1):
        scaled = {e: n / low * k for e, n in moles.items()}
        if all(abs(v - round(v)) <= tolerance for v in scaled.values()):
            break
    else:
        raise ValueError("No small whole-number ratio fits. Check the data or raise the tolerance.")
    counts = {e: round(v) for e, v in scaled.items()}
    divisor = reduce(math.gcd, counts.values())
    counts = {e: n // divisor for e, n in counts.items()}
    mass = sum(_TABLE.GetAtomicWeight(e) * n for e, n in counts.items())
    molecular = None
    if molar_mass_hint is not None:
        times = round(molar_mass_hint / mass)
        if times < 1 or abs(molar_mass_hint - times * mass) > 0.03 * molar_mass_hint:
            raise ValueError("Molar mass is not a multiple of the empirical formula mass.")
        molecular = _hill({e: n * times for e, n in counts.items()})
    return EmpiricalResult(_hill(counts), counts, mass, molecular)


def percent_composition(formula: str) -> list[tuple[str, int, float, float]]:
    """(element, atoms, grams in one mole, mass %) for each element, in the order written."""
    counts, _ = parse_formula(formula)
    if not counts:
        raise ValueError("Type a formula.")
    total = sum(_TABLE.GetAtomicWeight(el) * n for el, n in counts.items())
    return [(el, n, n * _TABLE.GetAtomicWeight(el), 100 * n * _TABLE.GetAtomicWeight(el) / total) for el, n in counts.items()]


# ---------- net ionic ----------
_CATIONS = {"H": (1,), "Li": (1,), "Na": (1,), "K": (1,), "NH4": (1,), "Ag": (1,), "Mg": (2,),
            "Ca": (2,), "Sr": (2,), "Ba": (2,), "Zn": (2,), "Ni": (2,), "Cu": (2,), "Pb": (2,),
            "Fe": (2, 3), "Al": (3,)}
_ANIONS = {"F": 1, "Cl": 1, "Br": 1, "I": 1, "NO3": 1, "OH": 1, "ClO3": 1, "ClO4": 1,
           "C2H3O2": 1, "CH3COO": 1, "HCO3": 1, "SO4": 2, "SO3": 2, "CO3": 2, "CrO4": 2,
           "S": 2, "PO4": 3}
_ALKALI = {"Li", "Na", "K", "NH4"}


def _soluble(cation: str, anion: str) -> bool:
    if cation == "H":  # only strong acids dissociate
        return anion in {"Cl", "Br", "I", "NO3", "ClO3", "ClO4", "SO4"}
    if cation in _ALKALI or anion in {"NO3", "ClO3", "ClO4", "C2H3O2", "CH3COO", "HCO3"}:
        return True
    if anion in {"Cl", "Br", "I"}:
        return cation not in {"Ag", "Pb"}
    if anion == "F":
        return cation not in {"Mg", "Ca", "Sr", "Ba", "Pb"}
    if anion == "SO4":
        return cation not in {"Ag", "Pb", "Ca", "Sr", "Ba"}
    if anion == "OH":
        return cation in {"Sr", "Ba"}
    return False


def _label(group: str, charge: int) -> str:
    size = abs(charge)
    sign = "+" if charge > 0 else "-"
    single = re.fullmatch(r"[A-Z][a-z]?\d+", group)
    return f"{group}{'^' if size > 1 or single else ''}{size if size > 1 else ''}{sign}"


def _salts() -> dict[frozenset, tuple[str, str, dict[str, int]]]:
    table = {}
    for cation, charges in _CATIONS.items():
        for q in charges:
            for anion, a in _ANIONS.items():
                n_cat, n_an = a // math.gcd(q, a), q // math.gcd(q, a)
                counts: dict[str, int] = {}
                for group, n in ((cation, n_cat), (anion, n_an)):
                    for el, k in parse_formula(group)[0].items():
                        counts[el] = counts.get(el, 0) + k * n
                ions = {_label(cation, q): n_cat, _label(anion, -a): n_an}
                table.setdefault(frozenset(counts.items()), (cation, anion, ions))
    return table


_SALTS = _salts()


@dataclass(frozen=True)
class NetIonicResult:
    balanced: str
    complete_ionic: str
    net_ionic: str
    spectators: tuple[str, ...]


def net_ionic_equation(equation: str,
                       electrolytes: dict[str, dict[str, int]] | None = None) -> NetIonicResult:
    """Net ionic equation using common solubility rules.

    (s), (l) and (g) species are never split. `electrolytes` overrides the rules:
    {"species": {"ion": count}}, or {"species": {}} to keep a species whole.
    H2SO4 is treated as giving 2H+ and SO4^2-.
    """
    balanced = balance_equation(equation)
    sides = []
    for terms in (balanced.reactants, balanced.products):
        side: dict[str, int] = {}
        for n, name in terms:
            state = re.search(r"\((aq|s|l|g)\)$", name)
            bare = name[:state.start()].strip() if state else name
            ions = (electrolytes or {}).get(bare)
            if ions is None and not (state and state[1] != "aq"):
                counts, charge = parse_formula(bare)
                salt = _SALTS.get(frozenset(counts.items())) if charge == 0 else None
                if salt and (_soluble(salt[0], salt[1]) or (state and state[1] == "aq")):
                    ions = salt[2]
            for ion, k in (ions or {bare: 1}).items():
                side[ion] = side.get(ion, 0) + n * k
        sides.append(side)
    left, right = sides
    common = {s: min(left[s], right[s]) for s in left if s in right}
    net = [{s: n - common.get(s, 0) for s, n in side.items() if n > common.get(s, 0)}
           for side in sides]

    def write(a, b):
        def half(d):
            return " + ".join(f"{n} {s}" if n > 1 else s for s, n in d.items())
        return f"{half(a)} -> {half(b)}"

    values = [n for d in net for n in d.values()]
    if values:
        divisor = reduce(math.gcd, values)
        net = [{s: n // divisor for s, n in d.items()} for d in net]
    text = write(*net) if net[0] and net[1] else "No reaction (all species are spectators)"
    return NetIonicResult(balanced.text, write(left, right), text, tuple(common))


def salt_ions(formula: str) -> tuple[str, int, str, int]:
    """'CaF2' -> ('Ca^2+', 1, 'F-', 2) for common ionic salts."""
    counts, charge = parse_formula(formula)
    salt = _SALTS.get(frozenset(counts.items())) if charge == 0 else None
    if not salt or salt[0] == "H":
        raise ValueError(f"'{formula}' is not a salt made of the common ions I know.")
    (cation, m), (anion, n) = salt[2].items()
    return cation, m, anion, n


# ---------- stoichiometry ----------
@dataclass(frozen=True)
class Amount:
    moles: float
    grams: float


@dataclass(frozen=True)
class StoichResult:
    balanced: str
    limiting: tuple[str, ...]
    products: dict[str, Amount]
    leftover: dict[str, Amount]


def _amount(species: str, moles: float) -> Amount:
    return Amount(moles, moles * molar_mass(formula=species))


def limiting_reagent(equation: str, grams: dict[str, float] | None = None,
                     moles: dict[str, float] | None = None) -> StoichResult:
    """Amounts of reactants in grams and/or moles. Unlisted reactants are in excess."""
    balanced = balance_equation(equation)
    coeffs = {s: n for n, s in balanced.reactants}
    grams, moles = grams or {}, moles or {}
    if set(grams) & set(moles):
        raise ValueError("Give each reactant in grams or moles, not both.")
    unknown = (set(grams) | set(moles)) - set(coeffs)
    if unknown:
        raise ValueError("Not a reactant in this equation: " + ", ".join(sorted(unknown)))
    have = dict(moles)
    have.update({s: g / molar_mass(formula=s) for s, g in grams.items()})
    if not have:
        raise ValueError("Enter the amount of at least one reactant.")
    for s, n in have.items():
        _positive(**{s: n})
    extent = min(n / coeffs[s] for s, n in have.items())
    limiting = tuple(s for s, n in have.items() if math.isclose(n / coeffs[s], extent, rel_tol=1e-3))
    return StoichResult(
        balanced.text, limiting,
        {s: _amount(s, n * extent) for n, s in balanced.products},
        {s: _amount(s, max(0.0, n - coeffs[s] * extent) if s not in limiting else 0.0)
         for s, n in have.items()})


def theoretical_yield(equation: str, product: str, grams: dict[str, float] | None = None,
                      moles: dict[str, float] | None = None) -> Amount:
    """Amount of one product from the reactant amounts."""
    result = limiting_reagent(equation, grams, moles)
    if product not in result.products:
        raise ValueError(f"'{product}' is not a product of this equation.")
    return result.products[product]


def percent_yield(actual: float, theoretical: float) -> float:
    """Both in the same unit. Above 100 usually means an impure or wet product."""
    _positive(theoretical_yield=theoretical)
    if actual < 0:
        raise ValueError("Actual yield cannot be negative.")
    return 100 * actual / theoretical


def stoichiometry(equation: str, species: str, amount: float,
                  unit: str = "g") -> dict[str, Amount]:
    """Amounts of every species that go with `amount` (g or mol) of one of them."""
    balanced = balance_equation(equation)
    coeffs = {s: n for n, s in balanced.reactants + balanced.products}
    if species not in coeffs:
        raise ValueError(f"'{species}' is not in the equation.")
    if unit not in ("g", "mol"):
        raise ValueError("Unit must be g or mol.")
    _positive(amount=amount)
    moles = amount / molar_mass(formula=species) if unit == "g" else amount
    return {s: _amount(s, moles * n / coeffs[species]) for s, n in coeffs.items()}
