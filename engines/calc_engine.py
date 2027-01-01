"""Chemistry calculators. Pure Python + RDKit; no GUI imports.

Units: grams, moles, litres, mol/L; gas law in atm, L, mol, K.
Bad input raises ValueError with a message fit to show the user.
Values are plain floats, so a wrong unit cannot be detected: convert before calling.

degree_of_unsaturation is re-exported from engines.mol_props. Spectroscopy code should
import it from there (or here) and not repeat the formula.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass
from fractions import Fraction
from functools import reduce

from rdkit import Chem
from rdkit.Chem import AllChem

from engines.phpka import ratio_for_ph
from engines.mol_props import SYMBOLS, degree_of_unsaturation, parse_formula

__all__ = ["degree_of_unsaturation", "molar_mass", "balance_equation", "empirical_formula",
           "net_ionic_equation", "grams_to_moles", "moles_to_grams", "limiting_reagent",
           "theoretical_yield", "percent_yield", "molarity", "molality", "solve_dilution",
           "mass_for_solution", "buffer_prep", "serial_dilution", "ideal_gas",
           "stoichiometry", "ice_table", "molar_solubility", "ksp_from_solubility", "gibbs",
           "nernst", "colligative", "osmotic_pressure", "vapor_pressure", "beer_lambert",
           "rate_law", "kinetics", "arrhenius", "bond_polarity", "dipole_estimate",
           "vant_hoff_factor", "bond_dipole", "molecule_bond_polarities"]

# ---------- constants ----------
R = 0.082057366  # L·atm/(mol·K)
R_J = 8.314462618  # J/(mol·K)
FARADAY = 96485.33212  # C/mol
LOG_SLOPE = math.log(10) * R_J * 298.15 / FARADAY  # 0.05916 V at 25 °C
H = 6.62607015e-34  # Planck constant, J·s
C_LIGHT = 299792458.0  # m/s

# unit -> (scale, offset) into the base unit, which is listed first
CONC = {"M": (1, 0), "mM": (1e-3, 0)}
VOL = {"L": (1, 0), "mL": (1e-3, 0)}
MASS = {"kg": (1, 0), "g": (1e-3, 0)}
TEMP = {"K": (1, 0), "°C": (1, 273.15)}
PRES = {"atm": (1, 0), "kPa": (1 / 101.325, 0), "mmHg": (1 / 760, 0), "bar": (1 / 1.01325, 0)}
ENERGY = {"kJ/mol": (1, 0), "J/mol": (1e-3, 0)}
ENTROPY = {"J/(mol·K)": (1, 0), "kJ/(mol·K)": (1000, 0)}
TIME = {"s": (1, 0), "min": (60, 0), "h": (3600, 0)}
LENGTH = {"nm": (1e-9, 0), "m": (1, 0)}

_TABLE = Chem.GetPeriodicTable()


def _positive(**values: float) -> None:
    for name, value in values.items():
        if not (math.isfinite(value) and value > 0):
            raise ValueError(f"{name.replace('_', ' ')} must be a positive number.")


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


# ---------- empirical formula ----------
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


# ---------- solutions ----------
def molarity(moles: float, liters: float) -> float:
    """mol per litre of solution."""
    _positive(solution_volume=liters)
    return moles / liters


def molality(moles: float, kg_solvent: float) -> float:
    """mol per kg of solvent."""
    _positive(solvent_mass=kg_solvent)
    return moles / kg_solvent


def solve_dilution(c1: float | None = None, v1: float | None = None,
                   c2: float | None = None, v2: float | None = None) -> dict[str, float]:
    """C1V1 = C2V2: leave exactly one value as None."""
    values = {"c1": c1, "v1": v1, "c2": c2, "v2": v2}
    missing = [k for k, v in values.items() if v is None]
    if len(missing) != 1:
        raise ValueError("Leave exactly one of C1, V1, C2, V2 blank.")
    _positive(**{k: v for k, v in values.items() if v is not None})
    key = missing[0]
    if key in ("c1", "v1"):
        values[key] = values["c2"] * values["v2"] / values["v1" if key == "c1" else "c1"]
    else:
        values[key] = values["c1"] * values["v1"] / values["v2" if key == "c2" else "c2"]
    if values["c2"] > values["c1"] * (1 + 1e-9):
        raise ValueError("A dilution cannot raise the concentration (C2 > C1).")
    return values


def mass_for_solution(target_molarity: float, liters: float, mm: float,
                      purity: float = 1.0) -> float:
    """Grams of solid to weigh out. purity is a fraction (0.98 = 98 %)."""
    _positive(molarity=target_molarity, volume=liters, molar_mass=mm, purity=purity)
    if purity > 1:
        raise ValueError("Purity is a fraction between 0 and 1.")
    return target_molarity * liters * mm / purity


@dataclass(frozen=True)
class Buffer:
    base_to_acid: float
    acid: Amount
    base: Amount
    warning: str = ""


def buffer_prep(ph: float, pka: float, total_molarity: float, liters: float,
                mm_acid: float, mm_base: float) -> Buffer:
    """Henderson-Hasselbalch: weigh both the acid and its conjugate base."""
    _positive(total_molarity=total_molarity, volume=liters, mm_acid=mm_acid, mm_base=mm_base)
    ratio = ratio_for_ph(ph, pka)
    total = total_molarity * liters
    n_acid = total / (1 + ratio)
    n_base = total - n_acid
    warning = "pH is more than 1 unit from pKa: weak buffering." if abs(ph - pka) > 1 else ""
    return Buffer(ratio, Amount(n_acid, n_acid * mm_acid), Amount(n_base, n_base * mm_base), warning)


@dataclass(frozen=True)
class DilutionStep:
    tube: int
    concentration: float
    transfer: float
    diluent: float


def serial_dilution(stock: float, factor: float, steps: int,
                    final_volume: float) -> list[DilutionStep]:
    """Each tube takes `transfer` from the one before (tube 1 from stock).

    final_volume is what is mixed in each tube, before the next transfer removes some.
    """
    _positive(stock=stock, final_volume=final_volume, steps=steps)
    if factor <= 1 or steps != int(steps):
        raise ValueError("Factor must be above 1 and steps a whole number.")
    transfer = final_volume / factor
    return [DilutionStep(i, stock / factor ** i, transfer, final_volume - transfer)
            for i in range(1, int(steps) + 1)]


def ideal_gas(p: float | None = None, v: float | None = None,
              n: float | None = None, t: float | None = None) -> dict[str, float]:
    """PV = nRT (atm, L, mol, K): leave exactly one value as None."""
    values = {"p": p, "v": v, "n": n, "t": t}
    missing = [k for k, x in values.items() if x is None]
    if len(missing) != 1:
        raise ValueError("Leave exactly one of P, V, n, T blank.")
    _positive(**{k: x for k, x in values.items() if x is not None})
    key = missing[0]
    values[key] = {"p": lambda: n * R * t / v, "v": lambda: n * R * t / p,
                   "n": lambda: p * v / (R * t), "t": lambda: p * v / (n * R)}[key]()
    return values


# ---------- general stoichiometry ----------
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


# ---------- equilibria ----------


def _root(f, low: float, high: float) -> float:
    """Bisection for an increasing function, negative near low and positive near high."""
    for _ in range(200):
        mid = (low + high) / 2
        if mid in (low, high):
            break
        low, high = (mid, high) if f(mid) < 0 else (low, mid)
    return (low + high) / 2


def ice_table(equation: str, initial: dict[str, float],
              k: float) -> dict[str, tuple[float, float, float]]:
    """{species: (initial, change, equilibrium)}. Species marked (s) or (l) are left out of K."""
    _positive(K=k)
    balanced = balance_equation(equation)
    nu = {s: -n for n, s in balanced.reactants}
    nu.update({s: n for n, s in balanced.products})
    nu = {s: n for s, n in nu.items() if not re.search(r"\((s|l)\)$", s)}
    if not nu:
        raise ValueError("No species appear in K.")
    start = {s: 0.0 for s in nu}
    for name, value in initial.items():
        match = [s for s in nu if name in (s, re.sub(r"\((aq|g)\)$", "", s))]
        if not match or value < 0:
            raise ValueError(f"Bad initial concentration for '{name}'.")
        start[match[0]] = value
    low = max((-start[s] / n for s, n in nu.items() if n > 0), default=None)
    high = min((-start[s] / n for s, n in nu.items() if n < 0), default=None)

    def f(x):
        total = -math.log(k)
        for s, n in nu.items():
            c = start[s] + n * x
            if c <= 0:
                return -math.inf if n > 0 else math.inf
            total += n * math.log(c)
        return total

    if low is not None and high is not None and high <= low:
        raise ValueError("Nothing can react: one side needs a non-zero concentration.")
    if high is None:
        high = 1.0
        while f(high) < 0 and high < 1e12:
            high *= 2
    if low is None:
        low = -1.0
        while f(low) > 0 and low > -1e12:
            low *= 2
    x = _root(f, low, high)
    # An extreme K leaves x pressed against a limit, which is accepted as complete reaction.
    at_limit = min(x - low, high - x) <= 1e-9 * max(abs(low), abs(high), 1e-30)
    if abs(f(x)) > 1e-6 and not at_limit:
        raise ValueError("ICE table did not converge. Check K and the concentrations.")
    return {s: (start[s], n * x, max(0.0, start[s] + n * x)) for s, n in nu.items()}


def molar_solubility(ksp: float, cations: int, anions: int,
                     common_cation: float = 0.0, common_anion: float = 0.0) -> float:
    """mol/L of a salt C(cations)A(anions), with optional common ions. Ignores activities."""
    _positive(Ksp=ksp, cations=cations, anions=anions)
    if common_cation < 0 or common_anion < 0:
        raise ValueError("Concentrations cannot be negative.")

    def excess(s):
        return (common_cation + cations * s) ** cations * (common_anion + anions * s) ** anions - ksp

    if excess(0) >= 0:
        return 0.0
    high = 1.0
    while excess(high) < 0:
        high *= 2
    return _root(excess, 0.0, high)


def ksp_from_solubility(s: float, cations: int, anions: int) -> float:
    """Ksp from molar solubility (mol/L) of C(cations)A(anions)."""
    _positive(solubility=s, cations=cations, anions=anions)
    return (cations * s) ** cations * (anions * s) ** anions


# ---------- thermodynamics and electrochemistry ----------
def gibbs(t: float, dh: float | None = None, ds: float | None = None,
          dg_standard: float | None = None, k: float | None = None,
          q: float | None = None) -> dict[str, float]:
    """Give ΔH (kJ/mol) and ΔS (J/mol·K), or ΔG° (kJ/mol), or K. q adds ΔG."""
    _positive(T=t)
    sources = [dh is not None or ds is not None, dg_standard is not None, k is not None]
    if sum(sources) != 1 or (dh is None) != (ds is None):
        raise ValueError("Give one of: ΔH with ΔS, ΔG°, or K.")
    if dh is not None:
        dg_standard = dh - t * ds / 1000
    elif k is not None:
        _positive(K=k)
        dg_standard = -R_J * t * math.log(k) / 1000
    result = {"dG_standard": dg_standard, "K": math.exp(-dg_standard * 1000 / (R_J * t))}
    if q is not None:
        _positive(Q=q)
        result["dG"] = dg_standard + R_J * t * math.log(q) / 1000
    return result


def nernst(e_standard: float, n: float, q: float, t: float = 298.15) -> float:
    """Cell potential (V) at temperature t (K): E = E° - (RT/nF) ln Q."""
    _positive(electrons=n, Q=q, T=t)
    return e_standard - R_J * t / (n * FARADAY) * math.log(q)


def colligative(molality_: float, i: float = 1, kb: float = 0.512,
                kf: float = 1.86) -> dict[str, float]:
    """Boiling point rise and freezing point drop (°C); constants default to water."""
    _positive(molality=molality_, i=i, Kb=kb, Kf=kf)
    return {"boiling_rise": i * kb * molality_, "freezing_drop": i * kf * molality_}


def osmotic_pressure(molarity_: float, t: float, i: float = 1) -> float:
    """Osmotic pressure (atm): i·M·R·T."""
    _positive(molarity=molarity_, T=t, i=i)
    return i * molarity_ * R * t


def vapor_pressure(pure: float, mol_solvent: float, mol_solute: float, i: float = 1) -> float:
    """Raoult's law for a non-volatile solute."""
    _positive(pure_pressure=pure, solvent=mol_solvent, solute=mol_solute, i=i)
    return pure * mol_solvent / (mol_solvent + i * mol_solute)


def beer_lambert(a: float | None = None, epsilon: float | None = None,
                 path: float | None = None, c: float | None = None) -> dict[str, float]:
    """A = ε·l·c: leave exactly one value as None."""
    values = {"A": a, "epsilon": epsilon, "path": path, "c": c}
    missing = [key for key, v in values.items() if v is None]
    if len(missing) != 1:
        raise ValueError("Leave exactly one of A, ε, l, c blank.")
    _positive(**{key: v for key, v in values.items() if v is not None})
    key = missing[0]
    if key == "A":
        values[key] = epsilon * path * c
    else:
        values[key] = a / math.prod(v for name, v in values.items() if name not in ("A", key))
    return values


# ---------- kinetics ----------
def rate_law(experiments: list[tuple[list[float], float]]) -> tuple[list[float], float]:
    """Fit rate = k·Π[X]^order to [(concentrations, initial rate), ...]. Returns (orders, k)."""
    if not experiments or len({len(c) for c, _ in experiments}) != 1:
        raise ValueError("Every experiment needs the same number of concentrations.")
    for concs, rate in experiments:
        _positive(rate=rate, **{f"concentration_{i}": c for i, c in enumerate(concs)})
    x = [[1.0] + [math.log(c) for c in concs] for concs, _ in experiments]
    y = [math.log(rate) for _, rate in experiments]
    width = len(x[0])
    m = [[sum(r[i] * r[j] for r in x) for j in range(width)]
         + [sum(r[i] * v for r, v in zip(x, y))] for i in range(width)]
    for col in range(width):
        pivot = max(range(col, width), key=lambda i: abs(m[i][col]))
        if abs(m[pivot][col]) < 1e-9:
            raise ValueError("Not enough variation: change each concentration on its own.")
        m[col], m[pivot] = m[pivot], m[col]
        m[col] = [v / m[col][col] for v in m[col]]
        for i in range(width):
            if i != col:
                m[i] = [a - m[i][col] * b for a, b in zip(m[i], m[col])]
    orders = [m[i][-1] for i in range(1, width)]
    orders = [round(o * 2) / 2 if abs(o * 2 - round(o * 2)) < 0.3 else o for o in orders]
    ks = [v - sum(o * lc for o, lc in zip(orders, r[1:])) for r, v in zip(x, y)]
    return orders, math.exp(sum(ks) / len(ks))


def kinetics(order: int, k: float, a0: float, t: float | None = None) -> dict[str, float]:
    """Half-life for order 0, 1 or 2 in rate = k[A]^n, and [A] at time t."""
    _positive(k=k, initial_concentration=a0)
    if order not in (0, 1, 2):
        raise ValueError("Order must be 0, 1 or 2.")
    half = (a0 / (2 * k), math.log(2) / k, 1 / (k * a0))[order]
    result = {"half_life": half}
    if t is not None:
        if t < 0:
            raise ValueError("Time cannot be negative.")
        result["concentration"] = (max(0.0, a0 - k * t), a0 * math.exp(-k * t),
                                   a0 / (1 + k * a0 * t))[order]
    return result


def arrhenius(k1: float, t1: float, k2: float | None = None, t2: float | None = None,
              ea: float | None = None) -> dict[str, float]:
    """Two-point Arrhenius: leave one of k2, T2, Ea (kJ/mol) blank."""
    if [k2, t2, ea].count(None) != 1:
        raise ValueError("Leave exactly one of k2, T2, Ea blank.")
    _positive(k1=k1, T1=t1, **{n: v for n, v in (("k2", k2), ("T2", t2)) if v is not None})
    if ea is None:
        if t1 == t2:
            raise ValueError("T1 and T2 must differ.")
        ea = R_J * math.log(k2 / k1) / (1 / t1 - 1 / t2) / 1000
    elif k2 is None:
        k2 = k1 * math.exp(ea * 1000 / R_J * (1 / t1 - 1 / t2))
    else:
        inverse = 1 / t1 - R_J * math.log(k2 / k1) / (ea * 1000)
        _positive(inverse_temperature=inverse)
        t2 = 1 / inverse
    return {"k2": k2, "T2": t2, "Ea": ea, "A": k1 * math.exp(ea * 1000 / (R_J * t1))}


# ---------- bonds ----------
ELECTRONEGATIVITY = {
    "H": 2.20, "Li": 0.98, "Be": 1.57, "B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "F": 3.98,
    "Na": 0.93, "Mg": 1.31, "Al": 1.61, "Si": 1.90, "P": 2.19, "S": 2.58, "Cl": 3.16,
    "K": 0.82, "Ca": 1.00, "Fe": 1.83, "Ni": 1.91, "Cu": 1.90, "Zn": 1.65, "Ge": 2.01,
    "As": 2.18, "Se": 2.55, "Br": 2.96, "Rb": 0.82, "Sr": 0.95, "Ag": 1.93, "Sn": 1.96,
    "I": 2.66, "Xe": 2.60, "Cs": 0.79, "Ba": 0.89, "Pb": 2.33}


def bond_polarity(a: str, b: str) -> tuple[float, str, float]:
    """(ΔEN, class, percent ionic character by Pauling's estimate)."""
    try:
        delta = abs(ELECTRONEGATIVITY[a] - ELECTRONEGATIVITY[b])
    except KeyError as exc:
        raise ValueError(f"No electronegativity stored for {exc}.") from None
    kind = "nonpolar covalent" if delta < 0.4 else "polar covalent" if delta < 1.8 else "ionic"
    return delta, kind, 100 * (1 - math.exp(-delta ** 2 / 4))


def dipole_estimate(smiles: str) -> float:
    """Rough dipole (debye): Gasteiger charges on one 3D conformer.

    Lone pairs and other conformers are ignored, so use it for comparison only.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid SMILES: '{smiles}'")
    if any(a.GetFormalCharge() for a in mol.GetAtoms()) and Chem.GetFormalCharge(mol) != 0:
        raise ValueError("Dipole moment is only reported for neutral molecules.")
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=7) != 0:
        raise ValueError("Could not build a 3D structure.")
    AllChem.ComputeGasteigerCharges(mol)
    charges = [a.GetDoubleProp("_GasteigerCharge") for a in mol.GetAtoms()]
    if not all(math.isfinite(c) for c in charges):
        raise ValueError("No charge parameters for one of these elements.")
    xyz = mol.GetConformer().GetPositions()
    return 4.803 * math.hypot(*(sum(c * p[i] for c, p in zip(charges, xyz)) for i in range(3)))


# ---------- forms used by the calculator panel ----------
def salt_ions(formula: str) -> tuple[str, int, str, int]:
    """'CaF2' -> ('Ca^2+', 1, 'F-', 2) for common ionic salts."""
    counts, charge = parse_formula(formula)
    salt = _SALTS.get(frozenset(counts.items())) if charge == 0 else None
    if not salt or salt[0] == "H":
        raise ValueError(f"'{formula}' is not a salt made of the common ions I know.")
    (cation, m), (anion, n) = salt[2].items()
    return cation, m, anion, n


def rate_solve(target: str, m: float, n: float, rate: float | None = None,
               k: float | None = None, a: float | None = None,
               b: float | None = None) -> float:
    """rate = k[A]^m[B]^n solved for "rate", "k", "a" or "b"."""
    if not (math.isfinite(m) and math.isfinite(n)):
        raise ValueError("Orders must be finite numbers.")
    known = {"rate": rate, "k": k, "a": a, "b": b}
    known.pop(target)
    _positive(**known)
    if target == "rate":
        return k * a ** m * b ** n
    if target == "k":
        return rate / (a ** m * b ** n)
    order, rest = (m, k * b ** n) if target == "a" else (n, k * a ** m)
    if order == 0:
        raise ValueError(f"Order in [{target.upper()}] is 0, so the rate does not depend on it.")
    return (rate / rest) ** (1 / order)


def arrhenius_solve(target: str, k: float | None = None, a: float | None = None,
                    ea: float | None = None, t: float | None = None) -> float:
    """k = A·exp(-Ea/RT) solved for "k", "a", "ea" (kJ/mol) or "t" (K)."""
    known = {"k": k, "a": a, "ea": ea, "t": t}
    known.pop(target)
    _positive(**{name: v for name, v in known.items() if name != "ea"})
    if target == "k":
        return a * math.exp(-ea * 1000 / (R_J * t))
    if target == "a":
        return k * math.exp(ea * 1000 / (R_J * t))
    if target == "ea":
        return R_J * t * math.log(a / k) / 1000
    result = ea * 1000 / (R_J * math.log(a / k)) if a != k else -1
    _positive(temperature=result)
    return result


def arrhenius_fit(points: list[tuple[float, float]]) -> tuple[float, float, float]:
    """Least-squares line of ln k against 1/T from [(T, k)]. Returns (Ea kJ/mol, A, slope)."""
    if len({t for t, _ in points}) < 2:
        raise ValueError("Give at least two different temperatures.")
    for t, k in points:
        _positive(T=t, k=k)
    xs = [1 / t for t, _ in points]
    ys = [math.log(k) for _, k in points]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    return -slope * R_J / 1000, math.exp(my - slope * mx), slope


# ---------- general chemistry relations ----------
VDW = {"He": (0.0346, 0.0238), "H2": (0.2453, 0.02651), "N2": (1.370, 0.0387),
       "O2": (1.382, 0.03186), "CO2": (3.658, 0.04286), "CH4": (2.300, 0.04301),
       "NH3": (4.225, 0.03707), "H2O": (5.537, 0.03049), "Ar": (1.355, 0.0320)}  # L²·atm/mol², L/mol


def solve_power(values: dict[str, float | None], powers: dict[str, float],
                constant: float = 1.0) -> float:
    """Solve product(value ** power) == constant for the one value that is None."""
    target = next(name for name, v in values.items() if v is None)
    rest = 1.0
    for name, v in values.items():
        if name != target:
            if v < 0 and powers[name] != int(powers[name]):
                raise ValueError(f"{name} cannot be negative.")
            rest *= v ** powers[name]
    base, power = constant / rest, 1 / powers[target]
    if base < 0 and abs(power) != 1:
        raise ValueError("Check the signs: this has no real answer.")
    return base ** power


def integrated_rate(order: int, a0: float | None = None, at: float | None = None,
                    k: float | None = None, t: float | None = None) -> float:
    """Integrated rate law for order 0, 1 or 2: returns whichever argument is None."""
    _positive(**{n: v for n, v in (("initial", a0), ("final", at), ("k", k), ("time", t))
                 if v is not None})
    f = {0: lambda a: -a, 1: lambda a: -math.log(a), 2: lambda a: 1 / a}[order]  # f(At) = f(A0) + kt
    if k is None or t is None:
        gain = f(at) - f(a0)
        if gain <= 0:
            raise ValueError("[A] at time t must be less than [A]₀.")
        return gain / (t if k is None else k)
    sign = 1 if at is None else -1
    value = f(a0 if at is None else at) + sign * k * t
    result = (-value, math.exp(-value) if order == 1 else 0, 1 / value if value else 0)[order]
    if result <= 0:
        raise ValueError("The reactant is used up before that time.")
    return result


def van_der_waals(gas: str, n: float, t: float, p: float | None = None,
                  v: float | None = None) -> float:
    """Pressure (atm) if p is None, otherwise gas volume (L)."""
    a, b = VDW[gas]
    _positive(moles=n, T=t)

    def pressure(volume):
        return n * R * t / (volume - n * b) - a * n * n / volume ** 2

    if p is None:
        if v <= n * b:
            raise ValueError("Volume is smaller than the molecules themselves.")
        return pressure(v)
    _positive(P=p)
    volume = n * R * t / p + n * b
    for _ in range(100):
        h = volume * 1e-7
        step = (pressure(volume) - p) / ((pressure(volume + h) - pressure(volume)) / h)
        volume -= step
        if volume <= n * b:
            raise ValueError("No gas-phase volume found (the gas may condense here).")
        if abs(step) < 1e-10 * volume:
            return volume
    raise ValueError("No gas-phase volume found (the gas may condense here).")


def reaction_quotient(equation: str, conc: dict[str, float]) -> float:
    """Q from concentrations, leaving out (s) and (l) species."""
    balanced = balance_equation(equation)
    q = 1.0
    for sign, side in ((-1, balanced.reactants), (1, balanced.products)):
        for n, name in side:
            if re.search(r"\((s|l)\)$", name):
                continue
            key = re.sub(r"\((aq|g)\)$", "", name)
            value = conc.get(name, conc.get(key))
            if value is None:
                raise ValueError(f"Give a concentration for {key}.")
            _positive(**{key: value})
            q *= value ** (sign * n)
    return q


def weak_ph(k: float, conc: float) -> float:
    """-log of the ion a weak acid (Ka) or base (Kb) releases. Ignores water."""
    _positive(K=k, concentration=conc)
    return -math.log10((-k + math.sqrt(k * k + 4 * k * conc)) / 2)


def michaelis(v: float | None = None, vmax: float | None = None, km: float | None = None,
              s: float | None = None) -> float:
    """v = Vmax[S]/(Km + [S]): returns whichever argument is None."""
    _positive(**{n: x for n, x in (("v", v), ("Vmax", vmax), ("Km", km), ("S", s)) if x is not None})
    if v is not None and vmax is not None and v >= vmax:
        raise ValueError("v must be below Vmax.")
    if v is None:
        return vmax * s / (km + s)
    if vmax is None:
        return v * (km + s) / s
    return s * (vmax - v) / v if km is None else km * v / (vmax - v)


def lineweaver_burk(points: list[tuple[float, float]]) -> tuple[float, float, float, float]:
    """Fit 1/v against 1/[S]. Returns (Vmax, Km, slope, intercept)."""
    if len({s for s, _ in points}) < 2:
        raise ValueError("Give at least two different substrate concentrations.")
    for s, v in points:
        _positive(S=s, v=v)
    xs, ys = [1 / s for s, _ in points], [1 / v for _, v in points]
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    intercept = my - slope * mx
    if intercept <= 0:
        raise ValueError("The fitted line gives no positive Vmax. Check the data.")
    return 1 / intercept, slope / intercept, slope, intercept


# ---------- bond dipoles ----------
def vant_hoff_factor(ions: int, dissociation: float = 1.0) -> float:
    """i = 1 + alpha·(ions - 1), where alpha is the fraction dissociated (0 to 1)."""
    if ions < 1 or not 0 <= dissociation <= 1:
        raise ValueError("ions must be at least 1 and dissociation between 0 and 1.")
    return 1 + dissociation * (ions - 1)


def bond_dipole(a: str, b: str, length_pm: float) -> tuple[float, str | None]:
    """(estimated magnitude in debye, element at the negative end or None).

    Uses Pauling's ionic-character estimate as the partial charge, so it is approximate.
    """
    _positive(bond_length=length_pm)
    ionic = bond_polarity(a, b)[2] / 100
    if ELECTRONEGATIVITY[a] == ELECTRONEGATIVITY[b]:
        return 0.0, None
    negative = a if ELECTRONEGATIVITY[a] > ELECTRONEGATIVITY[b] else b
    return 4.803 * ionic * length_pm / 100, negative


def molecule_bond_polarities(smiles: str) -> list[tuple[str, str, float, str]]:
    """[(atom, atom, ΔEN, class)] for each bond, hydrogens included.

    Atoms are labelled element + RDKit index, and the more electronegative one comes second.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"Invalid SMILES: '{smiles}'")
    result = []
    for bond in Chem.AddHs(mol).GetBonds():
        ends = [bond.GetBeginAtom(), bond.GetEndAtom()]
        delta, kind, _ = bond_polarity(*(x.GetSymbol() for x in ends))
        ends.sort(key=lambda x: ELECTRONEGATIVITY[x.GetSymbol()])
        first, second = (f"{x.GetSymbol()}{x.GetIdx()}" for x in ends)
        result.append((first, second, delta, kind))
    return result


# ---------- small relations used by the panels ----------
def partial_pressures(moles: dict[str, float], total: float) -> dict[str, tuple[float, float]]:
    """{gas: (mole fraction, partial pressure)} by Dalton's law."""
    _positive(total_pressure=total, **moles)
    everything = sum(moles.values())
    return {gas: (n / everything, n / everything * total) for gas, n in moles.items()}


def dg_from_potential(n: float, e: float) -> float:
    """ΔG° (kJ/mol) = -nFE°."""
    _positive(electrons=n)
    return -n * FARADAY * e / 1000


def potential_from_dg(n: float, dg: float) -> float:
    """E° (V) from ΔG° (kJ/mol)."""
    _positive(electrons=n)
    return -dg * 1000 / (n * FARADAY)


def potential_from_k(n: float, k: float, t: float) -> float:
    """E° = (RT/nF) ln K."""
    _positive(electrons=n, K=k, T=t)
    return R_J * t / (n * FARADAY) * math.log(k)


def k_from_potential(n: float, e: float, t: float) -> float:
    _positive(electrons=n, T=t)
    return math.exp(e * n * FARADAY / (R_J * t))


def nernst_25(e_standard: float, n: float, q: float) -> float:
    """25 °C shortcut: E = E° - (0.05916/n) log10 Q."""
    _positive(electrons=n, Q=q)
    return e_standard - LOG_SLOPE / n * math.log10(q)


def concentration_cell(high: float, low: float, n: float, t: float) -> float:
    _positive(concentrated=high, dilute=low)
    return nernst(0, n, low / high, t)


def kp_from_kc(kc: float, dn: float, t: float) -> float:
    """Kp = Kc (RT)^Δn."""
    _positive(Kc=kc, T=t)
    return kc * (R * t) ** dn


def kc_from_kp(kp: float, dn: float, t: float) -> float:
    _positive(Kp=kp, T=t)
    return kp / (R * t) ** dn


def reaction_direction(q: float, k: float) -> str:
    """"equilibrium" (within 1 %), "forward" or "reverse"."""
    _positive(Q=q, K=k)
    if math.isclose(q, k, rel_tol=0.01):
        return "equilibrium"
    return "forward" if q < k else "reverse"


def enthalpy_change(du: float, dn: float, t: float) -> float:
    """ΔH = ΔU + Δn(gas)RT, energies in kJ."""
    _positive(T=t)
    return du + dn * R_J * t / 1000


def internal_energy_from_enthalpy(dh: float, dn: float, t: float) -> float:
    _positive(T=t)
    return dh - dn * R_J * t / 1000


def first_law(q: float, w: float) -> float:
    """ΔU = q + w, with w the work done on the system."""
    return q + w
