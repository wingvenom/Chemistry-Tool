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
from dataclasses import dataclass, field
from fractions import Fraction
from functools import reduce

from rdkit import Chem
from rdkit.Chem import AllChem

from engines.phpka import KW, ratio_for_ph, strong_ph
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


def percent_composition(formula: str) -> list[tuple[str, int, float, float]]:
    """(element, atoms, grams in one mole, mass %) for each element, in the order written."""
    counts, _ = parse_formula(formula)
    if not counts:
        raise ValueError("Type a formula.")
    total = sum(_TABLE.GetAtomicWeight(el) * n for el, n in counts.items())
    return [(el, n, n * _TABLE.GetAtomicWeight(el), 100 * n * _TABLE.GetAtomicWeight(el) / total) for el, n in counts.items()]


# ---------- optical rotation ----------
def enantiomeric_excess(measured: float, pure: float) -> tuple[float, float]:
    """(% ee, % of the major enantiomer). A negative ee means the mirror image of the reference is in excess."""
    if not pure:
        raise ValueError("The rotation of the pure enantiomer can't be zero.")
    ee = 100 * measured / pure
    if abs(ee) > 100 * (1 + 1e-9):
        raise ValueError("A mixture can't rotate light more than the pure enantiomer. Check the two values.")
    return ee, (100 + abs(ee)) / 2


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
    if steps > 100:
        raise ValueError("Use 100 tubes or fewer.")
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


def ice_quadratic(nu: dict[str, int], start: dict[str, float],
                  k: float) -> tuple[float, float, float, tuple[float, ...]] | None:
    """(a, b, c, roots) of a·x² + b·x + c = 0, or None if the problem is of higher degree.

    Comes from products(initial + νx) − K · reactants(initial + νx) = 0.
    """
    def expand(sign):
        poly = [1.0]
        for s, n in nu.items():
            for _ in range(n * sign if n * sign > 0 else 0):
                grown = [0.0] * (len(poly) + 1)
                for i, value in enumerate(poly):
                    grown[i] += value * start[s]
                    grown[i + 1] += value * n
                poly = grown
        return poly

    top, bottom = expand(1), expand(-1)
    size = max(len(top), len(bottom), 3)
    top, bottom = top + [0.0] * (size - len(top)), bottom + [0.0] * (size - len(bottom))
    poly = [t - k * b for t, b in zip(top, bottom)]
    tiny = 1e-12 * max(1.0, *(abs(v) for v in poly))
    if any(abs(v) > tiny for v in poly[3:]):
        return None
    c0, b1, a2 = poly[:3]
    if abs(a2) <= tiny:
        return (0.0, b1, c0, (-c0 / b1,)) if abs(b1) > tiny else None
    disc = b1 * b1 - 4 * a2 * c0
    if disc < 0:
        return None
    # the stable form of the formula, so a very small root is not lost to rounding
    q = -(b1 + math.copysign(math.sqrt(disc), b1)) / 2
    return a2, b1, c0, tuple(sorted({q / a2, c0 / q if q else 0.0}, key=abs))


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
    exact = ice_quadratic(nu, start, k)
    if exact:
        # take the root that keeps every concentration at zero or above
        x = next((min(max(r, low), high) for r in exact[3]
                  if all(start[s] + n * r >= -1e-9 * max(1.0, *start.values()) for s, n in nu.items())), None)
        if x is not None:
            return {s: (start[s], n * x, max(0.0, start[s] + n * x)) for s, n in nu.items()}
    x = _root(f, low, high)  # higher than quadratic: narrow in numerically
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


# ---------- worked solutions ----------
@dataclass(frozen=True)
class CalcResult:
    answer: str
    steps: tuple[str, ...]
    table: tuple[tuple[str, ...], ...] = ()  # first row is the header
    meta: dict = field(default_factory=dict)


def _n(x) -> str:
    return f"{x:.5g}" if isinstance(x, (int, float)) else str(x)


def spontaneity(dg: float) -> str:
    if abs(dg) < 1e-9:
        return "at equilibrium"
    return "spontaneous" if dg < 0 else "nonspontaneous"


# (calculator, form) -> the formula with {input} slots. An unknown keeps its symbol.
TEMPLATES = {
    ("Equation balancer", "Balance"): "{eq}: choose coefficients so every element and the charge match",
    ("Percent composition", "Percent composition"): "work out the mass of each element in one mole of {formula}, then its share of the molar mass",
    ("Solubility and pH", "Hydroxide"): "Ksp = {ksp} for {salt}, with [OH⁻] fixed by pH {ph}",
    ("Solubility and pH", "Salt of a weak acid"): "Ksp = {ksp} for {salt}, whose anion partly picks up H⁺ at pH {ph}",
    ("Complex ion solubility", "Complex ion"): "Ksp = {ksp} for {salt}, in {c} M {ligand}",
    ("Optical rotation", "Specific rotation"): "{sr} = {obs} ÷ ({l} dm × {c} g/mL)",
    ("Optical rotation", "Enantiomeric excess"): "% ee = 100 × {obs} ÷ {pure}",
    ("Extraction", "Extraction"): "K = {k}, {vw} L of water, {vs} L of solvent in {n} portion(s)",
    ("Net ionic equation", "Net ionic"): "{eq}: split soluble strong electrolytes, cancel spectators",
    ("Empirical formula", "From composition"): "{data} ({basis}): moles = amount ÷ atomic mass",
    ("Mole ratios", "Mole ratios"): "{amount} {amount_unit} {known} × coefficient ratio from {eq}",
    ("Limiting reagent and yield", "From a reaction"): "{eq} with {amounts} ({amounts_unit})",
    ("Limiting reagent and yield", "From two yields"): "% yield = {actual} ÷ {theory} × 100",
    ("Molar mass and moles", "Molar mass"): "M of {substance} = sum of atomic masses",
    ("Molarity and molality", "Molarity"): "{c} = {n} mol ÷ {v} L",
    ("Molarity and molality", "Molality"): "{c} = {n} mol ÷ {kg} kg",
    ("Dilution", "Dilution"): "{c1} × {v1} = {c2} × {v2}",
    ("Solution prep", "Weigh a solid"): "mass = {c} M × {v} L × {mm} g/mol ÷ {purity}",
    ("Buffer prep", "Weigh both forms"): "[base]/[acid] = 10^({ph} − {pka}); total = {c} M × {v} L",
    ("Serial dilution", "Serial dilution"): "Cₙ = {c} M ÷ {factor}ⁿ, n = 1 to {steps}; {v} L per tube",
    ("Ideal gas", "Ideal gas"): "{p} × {v} = {n} × 0.082057 × {t}",
    ("Combined gas law", "Combined"): "{p1} × {v1} ÷ {t1} = {p2} × {v2} ÷ {t2}",
    ("Partial pressure", "Dalton"): "P(i) = n(i) ÷ n total × {p} atm, moles: {moles}",
    ("Graham's law", "Effusion"): "{r1} ÷ {r2} = √({m2} ÷ {m1})",
    ("Gas density and molar mass", "Density"): "{M} = {d} × 0.082057 × {T} ÷ {p}",
    ("Real gas (van der Waals)", "van der Waals"): "({p} + a·{n}²/{v}²)({v} − {n}·b) = {n} × 0.082057 × {t}, {gas}",
    ("ICE table", "ICE"): "K = {k} for {eq}; initial {initial}",
    ("Solubility (Ksp)", "Find solubility"): "Ksp = {ksp} for {salt}; common {ion} = {common} M",
    ("Solubility (Ksp)", "Find Ksp"): "{salt} with solubility {s} {s_unit}",
    ("Kp and Kc", "Kp/Kc"): "{kp} = {kc} × (0.082057 × {t})^{dn}",
    ("Q vs K", "From concentrations"): "Q from {conc} for {eq}; K = {k}",
    ("Q vs K", "Enter Q"): "compare Q = {q} with K = {k}",
    ("van 't Hoff", "van 't Hoff"): "ln({k2} ÷ {k1}) = ({dh} kJ/mol ÷ R)(1/{t1} − 1/{t2})",
    ("Clausius-Clapeyron", "Two point"): "ln({p2} ÷ {p1}) = ({dh} kJ/mol ÷ R)(1/{t1} − 1/{t2})",
    ("Calorimetry", "q = mcΔT"): "{q} = {m} g × {c} × {dt} °C",
    ("Enthalpy of reaction", "Heats of formation"): "{quantity} of {eq}: products minus reactants",
    ("Enthalpy of reaction", "Bond energies"): "bonds broken ({broken}) minus bonds formed ({formed})",
    ("Enthalpy of reaction", "Hess's law"): "{eq}: add up the given reactions, reversed or multiplied as needed",
    ("Heating curve", "Heating curve"): "{m} g from {t1} K to {t2} K, one step for each phase and each change",
    ("Phase diagram", "Phase diagram"): "find {t1} K and {p1} atm on the diagram of {substance}",
    ("ΔH and ΔU", "ΔH = ΔU + ΔnRT"): "{dh} = {du} + {dn} × 0.0083145 × {t}",
    ("ΔH and ΔU", "First law"): "ΔU = {q} + {w}",
    ("Gibbs free energy", "ΔH and ΔS"): "ΔG° = {dh} kJ/mol − {t} K × {ds} J/(mol·K) ÷ 1000",
    ("Gibbs free energy", "Equilibrium constant"): "{dg} = −0.0083145 × {t} × ln({k})",
    ("Gibbs free energy", "Non-standard"): "ΔG = {dg} + 0.0083145 × {t} × ln({q})",
    ("Colligative properties", "Boiling point"): "ΔTb = {i} × {kc} × {m}",
    ("Colligative properties", "Freezing point"): "ΔTf = {i} × {kc} × {m}",
    ("Colligative properties", "Osmotic pressure"): "Π = {i} × {c} × 0.082057 × {t}",
    ("Colligative properties", "Vapor pressure"): "P = {a} ÷ ({a} + {b}) × {p0} atm",
    ("Nernst", "Nernst"): "E = {e0} − (8.3145 × {t}) ÷ ({n} × 96485) × ln({q})",
    ("Nernst", "25 °C shortcut"): "E = {e0} − (0.05916 ÷ {n}) × log({q})",
    ("ΔG° and E°", "ΔG = −nFE"): "{dg} kJ/mol = −{n} × 96485 × {e} V ÷ 1000",
    ("E° and K", "E and K"): "{e} = (8.3145 × {t}) ÷ ({n} × 96485) × ln({k})",
    ("Oxidation numbers", "Oxidation numbers"): "{formula}: atoms × oxidation number must add up to the charge",
    ("Redox reactions", "Redox"): "{eq}: compare each element's oxidation number on the two sides",
    ("Cell potential", "From the table"): "{a} with {b}: E°cell = E°(cathode) − E°(anode)",
    ("Electrolysis", "Mass"): "{m} g = {i} A × {t} s × {mm} g/mol ÷ ({n} × 96485)",
    ("Electrolysis", "Moles"): "{mol} mol = {i} A × {t} s ÷ ({n} × 96485)",
    ("Electrolysis", "Gas volume"): "{v} L = {i} A × {t} s × 0.082057 × {tk} ÷ ({n} × 96485 × {p})",
    ("Concentration cell", "Concentration cell"): "E = −(8.3145 × {t}) ÷ ({n} × 96485) × ln({low} ÷ {high})",
    ("Rate law", "Use the rate law"): "{rate} = {k} × {a}^{m} × {b}^{n}",
    ("Rate law", "Orders from experiments"): "fit ln(rate) = ln k + m·ln[A] + ... to {data}",
    ("Arrhenius", "Exponential"): "{k} = {a} × e^(−{ea} kJ/mol ÷ (R × {t}))",
    ("Arrhenius", "Linearized"): "ln({k}) = −({ea} kJ/mol ÷ R)(1/{t}) + ln({a})",
    ("Arrhenius", "Fit from data"): "fit ln k against 1/T for {data}",
    ("Arrhenius", "Two temperatures"): "ln({k2} ÷ {k1}) = ({ea} kJ/mol ÷ R)(1/{t1} − 1/{t2})",
    ("Half-life", "First order"): "t½ = ln 2 ÷ {k}; [A] = {a0} × e^(−{k} × {time})",
    ("Half-life", "Zero order"): "t½ = {a0} ÷ (2 × {k}); [A] = {a0} − {k} × {time}",
    ("Half-life", "Second order"): "t½ = 1 ÷ ({k} × {a0}); 1/[A] = 1/{a0} + {k} × {time}",
    ("Integrated rate law", "Zero order"): "{at} = {a0} − {k} × {t}",
    ("Integrated rate law", "First order"): "ln({at}) = ln({a0}) − {k} × {t}",
    ("Integrated rate law", "Second order"): "1/{at} = 1/{a0} + {k} × {t}",
    ("Enzyme kinetics", "Michaelis-Menten"): "{v} = {vmax} × {s} ÷ ({km} + {s})",
    ("Enzyme kinetics", "Lineweaver-Burk"): "fit 1/v against 1/[S] for {data}",
    ("Degrees of unsaturation", "DoU"): "DoU of {f} = (2C + 2 + N − H − X + charge) ÷ 2",
    ("Bond polarity", "Polarity"): "ΔEN = |EN({e1}) − EN({e2})|",
    ("Dipole (rough estimate)", "Dipole"): "Gasteiger charges on a 3D model of {s}, then μ = Σ q·r",
    ("Photon energy", "E = hν"): "{e} = 6.6261e-34 × {f}",
    ("Photon energy", "E = hc/λ"): "{e} = 6.6261e-34 × 2.9979e8 ÷ {w}",
    ("Photon energy", "c = λν"): "2.9979e8 = {w} × {f}",
    ("Retention factor", "Rf"): "{rf} = {spot} ÷ {front}",
    ("Beer-Lambert", "Beer-Lambert"): "{a} = {e} × {l} × {c}",
}
_DEFAULTS = {"i": "1", "purity": "1", "common": "0", "time": "t"}
_SYMBOLS = {"kc": "K(water)", "ea": "Ea", "dh": "ΔH", "du": "ΔU", "dg": "ΔG°", "a0": "[A]₀", "at": "[A]t"}


def _extra(calc: str, form: str, v: dict) -> tuple[list[str], tuple, dict]:
    """Working specific to one calculator: (steps, table, meta)."""
    steps, table, meta = [], (), {}
    eq = v.get("eq")
    if calc == "Equation balancer":
        done = balance_equation(eq)
        for label, side in (("Left", done.reactants), ("Right", done.products)):
            atoms: dict[str, int] = {}
            for coeff, species in side:
                for el, num in parse_formula(species)[0].items():
                    atoms[el] = atoms.get(el, 0) + coeff * num
            steps.append(f"{label} atoms: " + ", ".join(f"{el} {num}" for el, num in atoms.items()))
    elif calc == "Molar mass and moles" and v["type"] == "Formula":
        counts = parse_formula(v["substance"])[0]
        steps = [f"{el}: {num} × {_n(_TABLE.GetAtomicWeight(el))} g/mol" for el, num in counts.items()]
    elif calc == "Empirical formula":
        pairs = [p.split("=") for p in v["data"].split(",") if p.strip()]
        moles = {el.strip(): float(x) / _TABLE.GetAtomicWeight(el.strip()) for el, x in pairs}
        low = min(moles.values())
        steps = [f"{el}: {_n(m)} mol, ratio {_n(m / low)}" for el, m in moles.items()]
    elif form == "From a reaction" or calc == "Mole ratios":
        coeffs = balance_equation(eq)
        steps = [f"Balanced: {coeffs.text}"]
        if calc != "Mole ratios":
            for item in filter(str.strip, v["amounts"].split(",")):
                name, value = (x.strip() for x in item.split("="))
                n = float(value) / (molar_mass(formula=name) if v["amounts_unit"] == "g" else 1)
                c = next(c for c, s in coeffs.reactants if s == name)
                steps.append(f"{name}: {_n(n)} mol ÷ {c} = {_n(n / c)} (smallest limits)")
    elif calc == "ICE table":
        initial = {k.strip(): float(x) for k, x in
                   (p.split("=") for p in v["initial"].split(",") if p.strip())}
        rows = ice_table(eq, initial, v["k"])
        table = (("Species", "I (M)", "C (M)", "E (M)"),
                 *((s, _n(i), _n(c), _n(e)) for s, (i, c, e) in rows.items()))
        done = balance_equation(eq)
        nu = {name: -c for c, name in done.reactants} | {name: c for c, name in done.products}

        def expression(term):
            def side(sign):
                parts = [term(s) + (f"^{abs(nu[s])}" if abs(nu[s]) > 1 else "")
                         for s in rows if nu[s] * sign > 0]
                return " × ".join(parts) or "1"
            return f"({side(1)}) ÷ ({side(-1)})"

        first = next(iter(rows))
        x = rows[first][1] / nu[first]
        steps = [f"Balanced: {done.text}", "K = " + expression(lambda s: f"[{s}]"),
                 "In terms of x: K = " + expression(
                     lambda s: f"({_n(rows[s][0])} {'+' if nu[s] > 0 else '−'} {abs(nu[s])}x)"),
                 f"Solving {_n(v['k'])} = that expression gives x = {_n(x)} M",
                 "Check: " + expression(lambda s: _n(rows[s][2])) + f" = {_n(v['k'])}"]
    elif calc == "Serial dilution":
        table = (("Tube", "M", "Transfer (mL)", "Diluent (mL)"),
                 *((str(s.tube), _n(s.concentration), _n(s.transfer * 1000), _n(s.diluent * 1000))
                   for s in serial_dilution(v["c"], v["factor"], v["steps"], v["v"])))
    elif calc == "Solubility (Ksp)":
        cation, m, anion, n = salt_ions(v["salt"])
        steps = [f"{v['salt']}(s) ⇌ {m} {cation} + {n} {anion}", f"Ksp = [{cation}]^{m} × [{anion}]^{n}",
                 f"With molar solubility s: [{cation}] = {m}s, [{anion}] = {n}s (plus any common ion)"]
    elif calc == "Q vs K":
        if form == "Enter Q":
            q = v["q"]
        else:
            conc = {k.strip(): float(x) for k, x in (p.split("=") for p in v["conc"].split(",") if p.strip())}
            q = reaction_quotient(eq, conc)
        way = reaction_direction(q, v["k"])
        meta["tag"] = {"equilibrium": "at equilibrium", "forward": "shifts right",
                       "reverse": "shifts left"}[way]
        steps = [f"Q = {_n(q)}, K = {_n(v['k'])}: {meta['tag']}"]
    elif calc == "Gibbs free energy":
        if form == "ΔH and ΔS":
            dg = gibbs(v["t"], dh=v["dh"], ds=v["ds"])["dG_standard"]
        elif form == "Non-standard":
            dg = gibbs(v["t"], dg_standard=v["dg"], q=v["q"])["dG"]
        else:
            dg = v["dg"] if v["dg"] is not None else gibbs(v["t"], k=v["k"])["dG_standard"]
        meta["tag"] = spontaneity(dg)
    elif calc == "Nernst":
        e = (nernst_25(v["e0"], v["n"], v["q"]) if form != "Nernst"
             else nernst(v["e0"], v["n"], v["q"], v["t"]))
        meta["tag"] = spontaneity(-e)  # a positive cell potential is spontaneous
    elif calc in ("Oxidation numbers", "Redox reactions", "Cell potential"):
        from engines import redox  # here, because redox uses this module's balancing
        if calc == "Oxidation numbers":
            steps, table = redox.oxidation_lines(v["formula"])
        elif calc == "Redox reactions":
            found = redox.analyze(eq, redox.MEDIA[v["medium"]])
            steps = [*found.steps, *found.notes]
            meta["tag"] = found.kind or ("redox" if found.redox else "not redox")
        else:
            joined = redox.cell(redox.find(v["a"]), redox.find(v["b"]))
            steps = [*joined.steps, *joined.notes, f"E° values: {redox.SOURCE}"]
            meta["tag"] = joined.verdict
    elif calc == "Percent composition":
        rows = percent_composition(v["formula"])
        table = (("Element", "Atoms", "g in 1 mol", "Mass %"), *((el, str(n), f"{m:.3f}", f"{p:.2f}") for el, n, m, p in rows))
        total = sum(m for _, _, m, _ in rows)
        steps = [f"Molar mass = {' + '.join(f'{m:.3f}' for _, _, m, _ in rows)} = {total:.3f} g/mol",
                 *(line for el, n, m, p in rows for line in (f"{el}: {n} × {_n(m / n)} = {m:.3f} g",
                                                             f"% {el} = 100 × {m:.3f} ÷ {total:.3f} = {p:.2f} %"))]
    elif form == "Enantiomeric excess":
        ee, major = enantiomeric_excess(v["obs"], v["pure"])
        steps = [f"Major enantiomer = (100 + {_n(abs(ee))}) ÷ 2 = {_n(major)} %", f"Minor enantiomer = 100 − {_n(major)} = {_n(100 - major)} %",
                 "This assumes the rotation is in proportion to the ee, measured at the same temperature, wavelength and solvent."]
    elif calc in ("Salt solution", "Solubility and pH", "Complex ion solubility"):
        found = aqueous_result(calc, form, v)
        steps = list(found.steps)
        if found.verdict:
            meta["tag"] = found.verdict
    elif calc == "Extraction":
        from engines import lab_engine
        found = lab_engine.extraction(v["k"], v["vw"], v["vs"], v["n"])
        steps, table = list(found.steps), found.table
    elif calc in ("Enthalpy of reaction", "Heating curve", "Phase diagram"):
        steps, meta = _thermo(calc, form, v)
    return steps, table, meta


def aqueous_result(calc: str, form: str, v: dict):
    """The engines.aqueous result for values typed into the plain boxes."""
    from engines import aqueous  # here, because it uses this module
    if calc == "Salt solution":
        return aqueous.salt_ph(v["acid"], v["base"], v["c"])
    if calc == "Complex ion solubility":
        return aqueous.complex_solubility(v["salt"], v["ksp"], v["ligand"], v["c"], v["kf"], v["p"])
    if form == "Hydroxide":
        return aqueous.hydroxide_solubility(v["salt"], v["ksp"], v["ph"])
    return aqueous.weak_salt_solubility(v["salt"], v["ksp"], v["ph"], v["pkas"] or "")


def thermo_result(form: str, v: dict):
    """The engines.thermo result for a reaction typed into the plain boxes."""
    from engines import thermo  # here, because thermo uses this module's balancing
    if form == "Heats of formation":
        return thermo.formation(v["eq"], v["quantity"], _own_values(v["values"]))
    if form == "Bond energies":
        return thermo.bond_energy(thermo.read_bonds(v["broken"]), thermo.read_bonds(v["formed"]), _own_values(v["values"]))
    given = [part.rpartition(":") for part in v["given"].split(";") if part.strip()]
    return thermo.hess([(equation or dh, dh if equation else "") for equation, _, dh in given], v["eq"])


def _own_values(text: str | None) -> dict[str, str]:
    """ "CH4(g): -74.8; H2O(l): -285.8" as {name: value}."""
    parts = [part.rpartition(":") for part in (text or "").split(";") if part.strip()]
    if not all(name.strip() for name, *_ in parts):
        raise ValueError("Write your own values like: CH4(g): -74.8; H2O(l): -285.8")
    return {name.strip(): value.strip() for name, _, value in parts}


def _thermo(calc: str, form: str, v: dict) -> tuple[list[str], dict]:
    if calc == "Enthalpy of reaction":
        found = thermo_result(form, v)
        return [*found.steps, *found.notes], {"tag": found.verdict} if found.verdict else {}
    from engines import phases
    if calc == "Heating curve":
        curve = phases.heating(v["m"], round(v["t1"] - 273.15, 9), round(v["t2"] - 273.15, 9))
        return [*curve.steps, *curve.notes, phases.WATER_SOURCE], {}
    return [f"Lines from {phases.SUBSTANCES[v['substance']].source}"], {}


def explain(calc: str, form: str, values: dict, answer: str, given: tuple[str, ...] = ()) -> CalcResult:
    """Wrap an answer with its working: givens, formula with numbers, detail, result.

    `values` holds the inputs in base units, with None for the unknown or a blank optional.
    """
    slots = {k: _n(val) if val is not None else _DEFAULTS.get(k, _SYMBOLS.get(k, k))
             for k, val in values.items()}
    steps = [f"Given: {line}" for line in given]
    template = TEMPLATES.get((calc, form))
    if template:
        steps.append("Substitute: " + template.format_map(slots))
    target = values.get("_target")
    if target:
        steps.append(f"Solve for {_SYMBOLS.get(target, target)}")
    extra, table, meta = _extra(calc, form, values)
    steps += extra + [f"Result: {line}" for line in answer.split("\n") if line]
    if "tag" in meta:
        steps.append(f"Conclusion: {meta['tag']}")
    return CalcResult(answer, tuple(steps), table, meta)


# ---------- fraction formula cards ----------
GRAMS = {"g": (1, 0), "mg": (1e-3, 0), "kg": (1000, 0)}
DENSITY = {"g/L": (1, 0), "g/mL": (1000, 0), "g/cm³": (1000, 0), "kg/m³": (1, 0)}


def _u(name: str) -> dict:
    return {name: (1, 0)}


def _s(key, symbol, units="", signed=False, exact=False, default=""):
    """One box. units: a unit name or a unit map whose first entry is the base unit."""
    return {"key": key, "symbol": symbol, "units": _u(units) if isinstance(units, str) else units,
            "signed": signed, "exact": exact, "default": default}


def _power(slots, powers, constant=1.0, top="", under=""):
    """Product(value ** power) == constant, all powers +1 or -1. top/under show the constant."""
    return {"slots": slots, "powers": dict(zip((s["key"] for s in slots), powers)),
            "constant": constant, "top": top, "under": under}


# Layout tokens: slot keys become boxes, "[ a | b ]" is a fraction, anything else is printed.
def _custom(slots, **forms):
    """forms: target=(layout, function of the other values in base units)."""
    return {"slots": slots, "forms": forms}


_ln, _exp = math.log, math.exp
_T = _s("t", "T", TEMP)
_T12 = [_s("t1", "T1", TEMP), _s("t2", "T2", TEMP)]
_N = _s("n", "n (e⁻)", exact=True)


def _two_point(a, b, h, names):
    """ln(b/a) = (h/R)(1/t1 - 1/t2), h in kJ/mol."""
    return _custom([_s(a, names[0], names[3]), _s(b, names[1], names[3]), _s(h, names[2], ENERGY, True), *_T12], **{
        b: (f"{a} × e^( [ {h} × 1000 | R ] × ( [ 1 | t1 ] − [ 1 | t2 ] ) )",
            lambda v: v[a] * _exp(v[h] * 1000 / R_J * (1 / v["t1"] - 1 / v["t2"]))),
        h: (f"[ R × ln( [ {b} | {a} ] ) | ( [ 1 | t1 ] − [ 1 | t2 ] ) × 1000 ]",
            lambda v: R_J * _ln(v[b] / v[a]) / (1 / v["t1"] - 1 / v["t2"]) / 1000),
        "t2": (f"[ 1 | [ 1 | t1 ] − [ R × ln( [ {b} | {a} ] ) | {h} × 1000 ] ]",
               lambda v: 1 / (1 / v["t1"] - R_J * _ln(v[b] / v[a]) / (v[h] * 1000))),
        a: (f"{b} × e^( [ {h} × 1000 | R ] × ( [ 1 | t2 ] − [ 1 | t1 ] ) )",
            lambda v: v[b] * _exp(v[h] * 1000 / R_J * (1 / v["t2"] - 1 / v["t1"]))),
        "t1": (f"[ 1 | [ 1 | t2 ] + [ R × ln( [ {b} | {a} ] ) | {h} × 1000 ] ]",
               lambda v: 1 / (1 / v["t2"] + R_J * _ln(v[b] / v[a]) / (v[h] * 1000)))})


def _acid_base(ph, pk, top, bottom):
    return _custom([_s("ph", ph, signed=True), _s("pk", pk, signed=True), _s("a", top, CONC), _s("b", bottom, CONC)],
                   ph=("pk + log( [ a | b ] )", lambda v: v["pk"] + math.log10(v["a"] / v["b"])),
                   pk=("ph − log( [ a | b ] )", lambda v: v["ph"] - math.log10(v["a"] / v["b"])),
                   a=("b × 10^( ph − pk )", lambda v: v["b"] * 10 ** (v["ph"] - v["pk"])),
                   b=("[ a | 10^( ph − pk ) ]", lambda v: v["a"] / 10 ** (v["ph"] - v["pk"])))


def _colligative(symbol, constant_name, default):
    return _power([_s("dt", symbol, "°C"), _s("i", "i", exact=True, default="1"),
                   _s("k", constant_name, "°C·kg/mol", default=default), _s("m", "molality", "mol/kg")], [-1, 1, 1, 1])


_Q = [_s("e", "E", "V", True), _s("e0", "E°", "V", True), _N, _s("q", "Q"), _T]
# electrolysis: the charge I·t, in moles of electrons, is shared out n at a time. The time is taken as exact.
_CHARGE = [_s("i", "I", {"A": (1, 0), "mA": (1e-3, 0)}), _s("t", "time", TIME, exact=True)]
_PER_ION = _s("n", "e⁻ per ion", exact=True)
_RATE_UNIT = {"s⁻¹": (1, 0), "min⁻¹": (1 / 60, 0), "h⁻¹": (1 / 3600, 0)}

FORMULAS = {
    "solution_prep": _power([_s("mass", "mass", GRAMS), _s("c", "M", CONC), _s("v", "V", VOL),
                             _s("mm", "molar mass", "g/mol"),
                             _s("purity", "purity", {"fraction": (1, 0), "%": (0.01, 0)}, default="1")],
                            [-1, 1, 1, 1, -1]),
    "dilution": _power([_s("v1", "V1", VOL), _s("c1", "C1", CONC), _s("c2", "C2", CONC), _s("v2", "V2", VOL)],
                       [1, 1, -1, -1]),
    "beer_lambert": _power([_s("a", "A"), _s("e", "ε", "L/(mol·cm)"), _s("l", "l", {"cm": (1, 0), "mm": (0.1, 0)}),
                            _s("c", "c", CONC)], [-1, 1, 1, 1]),
    "molarity": _power([_s("c", "M", CONC), _s("n", "n", "mol"), _s("v", "V", VOL)], [1, -1, 1]),
    "molality": _power([_s("c", "molality", "mol/kg"), _s("n", "n", "mol"), _s("kg", "solvent", MASS)], [1, -1, 1]),
    "percent_yield": _power([_s("p", "% yield", "%"), _s("a", "actual", GRAMS), _s("th", "theoretical", GRAMS)],
                            [1, -1, 1], 100, top="100"),
    "ideal_gas": _power([_s("p", "P", PRES), _s("v", "V", VOL), _s("n", "n", "mol"), _T], [1, 1, -1, -1], R, top="R"),
    "combined_gas": _power([_s("p2", "P2", PRES), _s("p1", "P1", PRES), _s("v1", "V1", VOL), _s("t1", "T1", TEMP),
                            _s("v2", "V2", VOL), _s("t2", "T2", TEMP)], [-1, 1, 1, -1, -1, 1]),
    "density": _power([_s("mm", "molar mass", "g/mol"), _s("d", "density", DENSITY), _T, _s("p", "P", PRES)],
                      [1, -1, -1, 1], R, top="R"),
    "calorimetry": _power([_s("q", "q", "J", True), _s("m", "mass", "g"), _s("c", "c", "J/(g·°C)"),
                           _s("dt", "ΔT", "°C", True)], [1, -1, -1, -1]),
    "osmotic": _power([_s("pi", "Π", PRES), _s("i", "i", exact=True, default="1"), _s("c", "M", CONC), _T],
                      [-1, 1, 1, 1], 1 / R, top="R"),
    "boiling": _colligative("ΔTb", "Kb", "0.512"),
    "freezing": _colligative("ΔTf", "Kf", "1.86"),
    "dg_cell": _power([_s("dg", "ΔG° (kJ/mol)", "kJ/mol", True), _N, _s("e", "E°", "V", True)], [1, -1, -1],
                      -FARADAY / 1000, top="(−F)", under="1000"),
    "faraday_mass": {**_power([_s("m", "mass", GRAMS), *_CHARGE, _s("mm", "molar mass", "g/mol"), _PER_ION],
                              [-1, 1, 1, 1, -1], FARADAY, top="F"),
                     "presets": {name: {"mm": mm, "n": n} for name, mm, n in (
                         ("Cu²⁺", "63.546", 2), ("Ag⁺", "107.868", 1), ("Al³⁺", "26.982", 3), ("Ni²⁺", "58.693", 2),
                         ("Au³⁺", "196.967", 3))}},
    "faraday_moles": _power([_s("mol", "moles", {"mol": (1, 0), "mmol": (1e-3, 0)}), *_CHARGE, _PER_ION],
                            [-1, 1, 1, -1], FARADAY, top="F"),
    "faraday_gas": {**_power([_s("v", "V", VOL), *_CHARGE, _s("tk", "T", TEMP), _s("n", "e⁻ per molecule", exact=True),
                              _s("p", "P", PRES)], [-1, 1, 1, 1, -1, -1], FARADAY / R, top="F", under="R"),
                    "presets": {"H₂": {"n": 2}, "O₂": {"n": 4}, "Cl₂": {"n": 2}}},
    "planck": _power([_s("e", "E", "J"), _s("f", "ν", "Hz")], [1, -1], H, top="h"),
    "photon": _power([_s("e", "E", "J"), _s("w", "λ", LENGTH)], [1, 1], H * C_LIGHT, top="h × c"),
    "wave": _power([_s("w", "λ", LENGTH), _s("f", "ν", "Hz")], [1, 1], C_LIGHT, top="c"),
    "rotation": _power([_s("sr", "[α]", "°", True), _s("obs", "α", "°", True), _s("l", "l", {"dm": (1, 0), "cm": (0.1, 0)}),
                        _s("c", "c", {"g/mL": (1, 0), "g/100 mL": (0.01, 0), "g/L": (1e-3, 0), "mg/mL": (1e-3, 0)})], [1, -1, 1, 1]),
    "rf": _power([_s("rf", "Rf"), _s("spot", "spot", "cm"), _s("front", "solvent", "cm")], [1, -1, 1]),
    "half_first": _power([_s("th", "t½", TIME), _s("k", "k", _RATE_UNIT)], [1, 1], math.log(2), top="ln 2"),
    "half_zero": _power([_s("th", "t½", TIME), _s("k", "k (M/s)", "M/s"), _s("a0", "[A]₀", CONC)], [1, 1, -1], 0.5,
                        under="2"),
    "half_second": _power([_s("th", "t½", TIME), _s("k", "k", "M⁻¹·s⁻¹"), _s("a0", "[A]₀", CONC)], [1, 1, 1]),
    "graham": _custom(
        [_s("r1", "rate1"), _s("r2", "rate2"), _s("m1", "M1", "g/mol"), _s("m2", "M2", "g/mol")],
        r1=("r2 × √( [ m2 | m1 ] )", lambda v: v["r2"] * math.sqrt(v["m2"] / v["m1"])),
        r2=("r1 × √( [ m1 | m2 ] )", lambda v: v["r1"] * math.sqrt(v["m1"] / v["m2"])),
        m1=("m2 × ( [ r2 | r1 ] )²", lambda v: v["m2"] * (v["r2"] / v["r1"]) ** 2),
        m2=("m1 × ( [ r1 | r2 ] )²", lambda v: v["m1"] * (v["r1"] / v["r2"]) ** 2)),
    "gibbs_hs": _custom(
        [_s("dg", "ΔG°", ENERGY, True), _s("dh", "ΔH°", ENERGY, True), _T, _s("ds", "ΔS°", ENTROPY, True)],
        dg=("dh − [ t × ds | 1000 ]", lambda v: v["dh"] - v["t"] * v["ds"] / 1000),
        dh=("dg + [ t × ds | 1000 ]", lambda v: v["dg"] + v["t"] * v["ds"] / 1000),
        t=("[ ( dh − dg ) × 1000 | ds ]", lambda v: (v["dh"] - v["dg"]) * 1000 / v["ds"]),
        ds=("[ ( dh − dg ) × 1000 | t ]", lambda v: (v["dh"] - v["dg"]) * 1000 / v["t"])),
    "gibbs_k": _custom(
        [_s("dg", "ΔG°", ENERGY, True), _T, _s("k", "K")],
        dg=("[ −R × t × ln( k ) | 1000 ]", lambda v: -R_J * v["t"] * _ln(v["k"]) / 1000),
        k=("e^( [ − dg × 1000 | R × t ] )", lambda v: _exp(-v["dg"] * 1000 / (R_J * v["t"]))),
        t=("[ − dg × 1000 | R × ln( k ) ]", lambda v: -v["dg"] * 1000 / (R_J * _ln(v["k"])))),
    "gibbs_q": _custom(
        [_s("g", "ΔG", ENERGY, True), _s("dg", "ΔG°", ENERGY, True), _T, _s("q", "Q")],
        g=("dg + [ R × t × ln( q ) | 1000 ]", lambda v: v["dg"] + R_J * v["t"] * _ln(v["q"]) / 1000),
        dg=("g − [ R × t × ln( q ) | 1000 ]", lambda v: v["g"] - R_J * v["t"] * _ln(v["q"]) / 1000),
        q=("e^( [ ( g − dg ) × 1000 | R × t ] )", lambda v: _exp((v["g"] - v["dg"]) * 1000 / (R_J * v["t"]))),
        t=("[ ( g − dg ) × 1000 | R × ln( q ) ]", lambda v: (v["g"] - v["dg"]) * 1000 / (R_J * _ln(v["q"])))),
    "kp_kc": _custom(
        [_s("kp", "Kp"), _s("kc", "Kc"), _T, _s("dn", "Δn", signed=True, exact=True)],
        kp=("kc × ( R × t ) ^ dn", lambda v: v["kc"] * (R * v["t"]) ** v["dn"]),
        kc=("[ kp | ( R × t ) ^ dn ]", lambda v: v["kp"] / (R * v["t"]) ** v["dn"]),
        t=("[ ( [ kp | kc ] ) ^( [ 1 | dn ] ) | R ]", lambda v: (v["kp"] / v["kc"]) ** (1 / v["dn"]) / R),
        dn=("[ ln( [ kp | kc ] ) | ln( R × t ) ]", lambda v: _ln(v["kp"] / v["kc"]) / _ln(R * v["t"]))),
    "nernst": _custom(
        _Q, e=("e0 − [ R × t | n × F ] × ln( q )", lambda v: v["e0"] - R_J * v["t"] / (v["n"] * FARADAY) * _ln(v["q"])),
        e0=("e + [ R × t | n × F ] × ln( q )", lambda v: v["e"] + R_J * v["t"] / (v["n"] * FARADAY) * _ln(v["q"])),
        q=("e^( [ ( e0 − e ) × n × F | R × t ] )",
           lambda v: _exp((v["e0"] - v["e"]) * v["n"] * FARADAY / (R_J * v["t"]))),
        t=("[ ( e0 − e ) × n × F | R × ln( q ) ]",
           lambda v: (v["e0"] - v["e"]) * v["n"] * FARADAY / (R_J * _ln(v["q"]))),
        n=("[ R × t × ln( q ) | ( e0 − e ) × F ]",
           lambda v: R_J * v["t"] * _ln(v["q"]) / ((v["e0"] - v["e"]) * FARADAY))),
    "nernst_25": _custom(
        _Q[:4], e=("e0 − [ 0.05916 | n ] × log( q )", lambda v: v["e0"] - LOG_SLOPE / v["n"] * math.log10(v["q"])),
        e0=("e + [ 0.05916 | n ] × log( q )", lambda v: v["e"] + LOG_SLOPE / v["n"] * math.log10(v["q"])),
        q=("10^( [ ( e0 − e ) × n | 0.05916 ] )", lambda v: 10 ** ((v["e0"] - v["e"]) * v["n"] / LOG_SLOPE)),
        n=("[ 0.05916 × log( q ) | e0 − e ]", lambda v: LOG_SLOPE * math.log10(v["q"]) / (v["e0"] - v["e"]))),
    "e_and_k": _custom(
        [_s("e", "E°", "V", True), _N, _s("k", "K"), _T],
        e=("[ R × t | n × F ] × ln( k )", lambda v: R_J * v["t"] / (v["n"] * FARADAY) * _ln(v["k"])),
        k=("e^( [ n × F × e | R × t ] )", lambda v: _exp(v["n"] * FARADAY * v["e"] / (R_J * v["t"]))),
        t=("[ n × F × e | R × ln( k ) ]", lambda v: v["n"] * FARADAY * v["e"] / (R_J * _ln(v["k"]))),
        n=("[ R × t × ln( k ) | F × e ]", lambda v: R_J * v["t"] * _ln(v["k"]) / (FARADAY * v["e"]))),
    "conc_cell": _custom(
        [_s("e", "E", "V", True), _N, _s("hi", "high", CONC), _s("lo", "low", CONC), _T],
        e=("[ R × t | n × F ] × ln( [ hi | lo ] )",
           lambda v: R_J * v["t"] / (v["n"] * FARADAY) * _ln(v["hi"] / v["lo"])),
        lo=("[ hi | e^( [ e × n × F | R × t ] ) ]",
            lambda v: v["hi"] / _exp(v["e"] * v["n"] * FARADAY / (R_J * v["t"]))),
        hi=("lo × e^( [ e × n × F | R × t ] )",
            lambda v: v["lo"] * _exp(v["e"] * v["n"] * FARADAY / (R_J * v["t"]))),
        t=("[ e × n × F | R × ln( [ hi | lo ] ) ]",
           lambda v: v["e"] * v["n"] * FARADAY / (R_J * _ln(v["hi"] / v["lo"]))),
        n=("[ R × t × ln( [ hi | lo ] ) | e × F ]",
           lambda v: R_J * v["t"] * _ln(v["hi"] / v["lo"]) / (v["e"] * FARADAY))),
    "vapor": _custom(
        [_s("p", "P", PRES), _s("a", "solvent", "mol"), _s("b", "solute", "mol"), _s("p0", "P°", PRES)],
        p=("[ a | a + b ] × p0", lambda v: v["a"] / (v["a"] + v["b"]) * v["p0"]),
        p0=("p × [ a + b | a ]", lambda v: v["p"] * (v["a"] + v["b"]) / v["a"]),
        b=("a × ( [ p0 | p ] − 1 )", lambda v: v["a"] * (v["p0"] / v["p"] - 1)),
        a=("[ p × b | p0 − p ]", lambda v: v["p"] * v["b"] / (v["p0"] - v["p"]))),
    "vant_hoff": _two_point("k1", "k2", "dh", ("K1", "K2", "ΔH", "")),
    "clausius": _two_point("p1", "p2", "dh", ("P1", "P2", "ΔHvap", "atm")),
    "arrhenius_two": _two_point("k1", "k2", "ea", ("k1", "k2", "Ea", "")),
    "arrhenius": _custom(
        [_s("k", "k"), _s("a", "A"), _s("ea", "Ea", ENERGY, True), _T],
        k=("a × e^( − [ ea × 1000 | R × t ] )", lambda v: v["a"] * _exp(-v["ea"] * 1000 / (R_J * v["t"]))),
        a=("k × e^( [ ea × 1000 | R × t ] )", lambda v: v["k"] * _exp(v["ea"] * 1000 / (R_J * v["t"]))),
        ea=("[ R × t × ln( [ a | k ] ) | 1000 ]", lambda v: R_J * v["t"] * _ln(v["a"] / v["k"]) / 1000),
        t=("[ ea × 1000 | R × ln( [ a | k ] ) ]", lambda v: v["ea"] * 1000 / (R_J * _ln(v["a"] / v["k"])))),
    "arrhenius_line": dict(_custom(
        [_s("k", "k"), _s("a", "A"), _s("ea", "Ea", ENERGY, True), _T],
        k=("− [ ea × 1000 | R ] × [ 1 | t ] + ln( a )",
           lambda v: _exp(-v["ea"] * 1000 / (R_J * v["t"]) + _ln(v["a"]))),
        a=("ln( k ) + [ ea × 1000 | R ] × [ 1 | t ]",
           lambda v: _exp(_ln(v["k"]) + v["ea"] * 1000 / (R_J * v["t"]))),
        ea=("[ R × t × ( ln( a ) − ln( k ) ) | 1000 ]", lambda v: R_J * v["t"] * _ln(v["a"] / v["k"]) / 1000),
        t=("[ ea × 1000 | R × ( ln( a ) − ln( k ) ) ]", lambda v: v["ea"] * 1000 / (R_J * _ln(v["a"] / v["k"])))),
        wrap=("k", "a")),  # these are shown as ln( ) on the left
    "delta_h": _custom(
        [_s("dh", "ΔH", "kJ", True), _s("du", "ΔU", "kJ", True), _s("dn", "Δn", "mol", True, True), _T],
        dh=("du + [ dn × R × t | 1000 ]", lambda v: v["du"] + v["dn"] * R_J * v["t"] / 1000),
        du=("dh − [ dn × R × t | 1000 ]", lambda v: v["dh"] - v["dn"] * R_J * v["t"] / 1000),
        dn=("[ ( dh − du ) × 1000 | R × t ]", lambda v: (v["dh"] - v["du"]) * 1000 / (R_J * v["t"])),
        t=("[ ( dh − du ) × 1000 | R × dn ]", lambda v: (v["dh"] - v["du"]) * 1000 / (R_J * v["dn"]))),
    "first_law": _custom(
        [_s("du", "ΔU", "kJ", True), _s("q", "q", "kJ", True), _s("w", "w", "kJ", True)],
        du=("q + w", lambda v: v["q"] + v["w"]), q=("du − w", lambda v: v["du"] - v["w"]),
        w=("du − q", lambda v: v["du"] - v["q"])),
    "ph": _acid_base("pH", "pKa", "[A⁻]", "[HA]"),
    "poh": _acid_base("pOH", "pKb", "[BH⁺]", "[B]"),
    "rate": _custom(
        [_s("r", "rate", "M/s"), _s("k", "k"), _s("a", "[A]", CONC), _s("m", "m", signed=True, exact=True),
         _s("b", "[B]", CONC), _s("n", "n", signed=True, exact=True)],
        r=("k × a ^ m × b ^ n", lambda v: v["k"] * v["a"] ** v["m"] * v["b"] ** v["n"]),
        k=("[ r | a ^ m × b ^ n ]", lambda v: v["r"] / (v["a"] ** v["m"] * v["b"] ** v["n"])),
        a=("( [ r | k × b ^ n ] ) ^( [ 1 | m ] )", lambda v: (v["r"] / (v["k"] * v["b"] ** v["n"])) ** (1 / v["m"])),
        b=("( [ r | k × a ^ m ] ) ^( [ 1 | n ] )", lambda v: (v["r"] / (v["k"] * v["a"] ** v["m"])) ** (1 / v["n"])),
        m=("[ ln( [ r | k × b ^ n ] ) | ln( a ) ]",
           lambda v: _ln(v["r"] / (v["k"] * v["b"] ** v["n"])) / _ln(v["a"])),
        n=("[ ln( [ r | k × a ^ m ] ) | ln( b ) ]",
           lambda v: _ln(v["r"] / (v["k"] * v["a"] ** v["m"])) / _ln(v["b"]))),
    "zero_order": _custom(
        [_s("at", "[A]t", CONC), _s("a0", "[A]₀", CONC), _s("k", "k (M/s)", "M/s"), _s("t", "t", TIME)],
        at=("a0 − k × t", lambda v: v["a0"] - v["k"] * v["t"]),
        a0=("at + k × t", lambda v: v["at"] + v["k"] * v["t"]),
        k=("[ a0 − at | t ]", lambda v: (v["a0"] - v["at"]) / v["t"]),
        t=("[ a0 − at | k ]", lambda v: (v["a0"] - v["at"]) / v["k"])),
    "first_order": _custom(
        [_s("at", "[A]t", CONC), _s("a0", "[A]₀", CONC), _s("k", "k", _RATE_UNIT), _s("t", "t", TIME)],
        at=("a0 × e^( − k × t )", lambda v: v["a0"] * _exp(-v["k"] * v["t"])),
        a0=("at × e^( k × t )", lambda v: v["at"] * _exp(v["k"] * v["t"])),
        k=("[ ln( [ a0 | at ] ) | t ]", lambda v: _ln(v["a0"] / v["at"]) / v["t"]),
        t=("[ ln( [ a0 | at ] ) | k ]", lambda v: _ln(v["a0"] / v["at"]) / v["k"])),
    "second_order": _custom(
        [_s("at", "[A]t", CONC), _s("a0", "[A]₀", CONC), _s("k", "k", "M⁻¹·s⁻¹"), _s("t", "t", TIME)],
        at=("[ 1 | [ 1 | a0 ] + k × t ]", lambda v: 1 / (1 / v["a0"] + v["k"] * v["t"])),
        a0=("[ 1 | [ 1 | at ] − k × t ]", lambda v: 1 / (1 / v["at"] - v["k"] * v["t"])),
        k=("[ [ 1 | at ] − [ 1 | a0 ] | t ]", lambda v: (1 / v["at"] - 1 / v["a0"]) / v["t"]),
        t=("[ [ 1 | at ] − [ 1 | a0 ] | k ]", lambda v: (1 / v["at"] - 1 / v["a0"]) / v["k"])),
    "michaelis": _custom(
        [_s("v", "v", "M/s"), _s("vm", "Vmax", "M/s"), _s("s", "[S]", CONC), _s("km", "Km", CONC)],
        v=("[ vm × s | km + s ]", lambda x: x["vm"] * x["s"] / (x["km"] + x["s"])),
        vm=("[ v × ( km + s ) | s ]", lambda x: x["v"] * (x["km"] + x["s"]) / x["s"]),
        s=("[ v × km | vm − v ]", lambda x: x["v"] * x["km"] / (x["vm"] - x["v"])),
        km=("[ s × ( vm − v ) | v ]", lambda x: x["s"] * (x["vm"] - x["v"]) / x["v"])),
}


def _newton(f, guess: float, limit: float = math.inf) -> float:
    """Root of f near an ideal-gas guess, keeping 0 < x < limit."""
    x = guess if guess < limit else limit * 0.9
    for _ in range(100):
        h = x * 1e-7
        step = f(x) / ((f(x + h) - f(x)) / h)
        x -= step
        if not 0 < x < limit:
            break
        if abs(step) < 1e-11 * x:
            return x
    raise ValueError("No gas-phase solution (the gas may condense here).")


def _vdw_p(v: dict) -> float:
    if v["v"] <= v["n"] * v["b"]:
        raise ValueError("Volume is smaller than the molecules themselves.")
    return v["n"] * R * v["t"] / (v["v"] - v["n"] * v["b"]) - v["a"] * (v["n"] / v["v"]) ** 2


def _vdw_volume(v: dict) -> float:
    # Newton on x = V - nb, so the search can never go below the molecules' own volume
    own = v["n"] * v["b"]
    return own + _newton(lambda x: _vdw_p(dict(v, v=x + own)) - v["p"], v["n"] * R * v["t"] / v["p"])


def _vdw_moles(v: dict) -> float:
    return _newton(lambda n: _vdw_p(dict(v, n=n)) - v["p"], v["p"] * v["v"] / (R * v["t"]), v["v"] / v["b"])


FORMULAS["vdw"] = dict(_custom(
    [_s("p", "P", PRES), _s("v", "V", VOL), _s("n", "n", "mol"), _T,
     _s("a", "a", "L²·atm/mol²"), _s("b", "b", "L/mol")],
    p=("[ n × R × t | v − n × b ] − [ a × n ^ 2 | v ^ 2 ]", _vdw_p),
    v=("[ n × R × t | p + [ a × n ^ 2 | V² ] ] + n × b", _vdw_volume),
    n=("[ ( p + [ a × n² | v ^ 2 ] ) × ( v − n· × b ) | R × t ]", _vdw_moles),
    t=("[ ( p + [ a × n ^ 2 | v ^ 2 ] ) × ( v − n × b ) | n × R ]",
       lambda v: (v["p"] + v["a"] * (v["n"] / v["v"]) ** 2) * (v["v"] - v["n"] * v["b"]) / (v["n"] * R)),
    a=("( [ n × R × t | v − n × b ] − p ) × [ v ^ 2 | n ^ 2 ]",
       lambda v: (v["n"] * R * v["t"] / (v["v"] - v["n"] * v["b"]) - v["p"]) * (v["v"] / v["n"]) ** 2),
    b=("[ v | n ] − [ R × t | p + [ a × n ^ 2 | v ^ 2 ] ]",
       lambda v: v["v"] / v["n"] - R * v["t"] / (v["p"] + v["a"] * (v["n"] / v["v"]) ** 2))),
    presets={gas: {"a": a, "b": b} for gas, (a, b) in VDW.items()})


# ---------- acids and bases cards ----------
_WATER = "Water's own ions are counted too, which only matters below about 1e-6 M."
_N_H = _s("n", "H⁺ each", exact=True, default="1")
_N_OH = _s("n", "OH⁻ each", exact=True, default="1")
_PH, _PK = _s("ph", "pH", signed=True), _s("pk", "pKa", signed=True)


def _strong(kind: str, diluted: bool) -> dict:
    """pH of a strong acid or base, optionally after diluting v1 to v2."""
    def ion(v):  # n × concentration that gives this pH
        h = 10 ** (-v["ph"] if kind == "acid" else v["ph"] - 14)
        return h - KW / h

    def factor(v):
        if not diluted:
            return 1.0
        if v["v2"] < v["v1"]:
            raise ValueError("Final volume is smaller than the starting volume.")
        return v["v1"] / v["v2"]

    inside = "n × c × v1" if diluted else "n × c"
    inside = f"[ {inside} | v2 ]" if diluted else inside
    forms = {"ph": ((f"− log( {inside} )" if kind == "acid" else f"14 + log( {inside} )"),
                    lambda v: strong_ph(v["c"] * factor(v), kind, v["n"]))}
    bracket = "10^( − ph )" if kind == "acid" else "10^( ph − 14 )"
    slots = [_PH, _s("c", "c", CONC), _N_H if kind == "acid" else _N_OH]
    if diluted:
        slots += [_s("v1", "V1", VOL), _s("v2", "V2", VOL)]
        forms["c"] = (f"[ {bracket} × v2 | n × v1 ]", lambda v: ion(v) * v["v2"] / (v["n"] * v["v1"]))
        forms["n"] = (f"[ {bracket} × v2 | c × v1 ]", lambda v: ion(v) * v["v2"] / (v["c"] * v["v1"]))
        forms["v1"] = (f"[ {bracket} × v2 | n × c ]", lambda v: ion(v) * v["v2"] / (v["n"] * v["c"]))
        forms["v2"] = (f"[ n × c × v1 | {bracket} ]", lambda v: v["n"] * v["c"] * v["v1"] / ion(v))
    else:
        forms["c"] = (f"[ {bracket} | n ]", lambda v: ion(v) / v["n"])
        forms["n"] = (f"[ {bracket} | c ]", lambda v: ion(v) / v["c"])
    return dict(_custom(slots, **forms), notes=[_WATER])


def _weak(kind: str) -> dict:
    label = "Ka" if kind == "acid" else "Kb"
    x = "10^( − ph )" if kind == "acid" else "10^( ph − 14 )"

    def ion(v):
        return 10 ** (-v["ph"] if kind == "acid" else v["ph"] - 14)

    def ph(v):
        root = (-v["k"] + math.sqrt(v["k"] ** 2 + 4 * v["k"] * v["c"])) / 2
        return -math.log10(root) if kind == "acid" else 14 + math.log10(root)

    inside = "[ − k + √( k ^ 2 + 4 × k × c ) | 2 ]"
    return dict(_custom(
        [_PH, _s("k", label), _s("c", "c", CONC)],
        ph=((f"− log( {inside} )" if kind == "acid" else f"14 + log( {inside} )"), ph),
        k=(f"[ ( {x} ) ^ 2 | c − {x} ]", lambda v: ion(v) ** 2 / (v["c"] - ion(v))),
        c=(f"[ ( {x} ) ^ 2 | k ] + {x}", lambda v: ion(v) ** 2 / v["k"] + ion(v))),
        notes=["Ignores water's own ions, so avoid it for very dilute or very weak solutions."])


def _buffer_mass(form: str) -> dict:
    """Grams of the acid or the base form: total moles split by Henderson-Hasselbalch."""
    sign = 1 if form == "acid" else -1
    ratio = "10^( ph − pk )" if form == "acid" else "10^( pk − ph )"

    def split(v):
        return 1 + 10 ** (sign * (v["ph"] - v["pk"]))

    def ph_or_pk(v, want):
        gap = sign * math.log10(v["c"] * v["v"] * v["mm"] / v["mass"] - 1)
        return v["pk"] + gap if want == "ph" else v["ph"] - gap

    whole = "c × v × mm"
    top = f"mass × ( 1 + {ratio} )"
    inner = f"log( [ {whole} | mass ] − 1 )"
    return _custom(
        [_s("mass", f"{form} mass", GRAMS), _s("c", "total c", CONC), _s("v", "V", VOL),
         _s("mm", f"{form} molar mass", "g/mol"), _PH, _PK],
        mass=(f"[ {whole} | 1 + {ratio} ]", lambda v: v["c"] * v["v"] * v["mm"] / split(v)),
        c=(f"[ {top} | v × mm ]", lambda v: v["mass"] * split(v) / (v["v"] * v["mm"])),
        v=(f"[ {top} | c × mm ]", lambda v: v["mass"] * split(v) / (v["c"] * v["mm"])),
        mm=(f"[ {top} | c × v ]", lambda v: v["mass"] * split(v) / (v["c"] * v["v"])),
        ph=(f"pk {'+' if sign > 0 else '−'} {inner}", lambda v: ph_or_pk(v, "ph")),
        pk=(f"ph {'−' if sign > 0 else '+'} {inner}", lambda v: ph_or_pk(v, "pk")))


def _fraction(form: str) -> dict:
    """Fraction of a monoprotic acid present as A⁻ or as HA."""
    sign = 1 if form == "base" else -1
    power = "10^( pk − ph )" if form == "base" else "10^( ph − pk )"
    gap = "log( [ 1 | f ] − 1 )"
    return _custom(
        [_s("f", "fraction A⁻" if form == "base" else "fraction HA"), _PH, _PK],
        f=(f"[ 1 | 1 + {power} ]", lambda v: 1 / (1 + 10 ** (sign * (v["pk"] - v["ph"])))),
        ph=(f"pk {'−' if sign > 0 else '+'} {gap}", lambda v: v["pk"] - sign * math.log10(1 / v["f"] - 1)),
        pk=(f"ph {'+' if sign > 0 else '−'} {gap}", lambda v: v["ph"] + sign * math.log10(1 / v["f"] - 1)))


def _drift(added: str) -> dict:
    """Buffer pH after adding strong acid or base, while some of both forms remains."""
    sign = 1 if added == "base" else -1
    up, down = ("+", "−") if added == "base" else ("−", "+")

    def ratio(v):
        return 10 ** (v["ph"] - v["pk"])

    def logterm(v):
        return math.log10((v["a"] + sign * v["add"]) / (v["ha"] - sign * v["add"]))

    top, bottom = f"a {up} add", f"ha {down} add"
    r = "10^( ph − pk )"
    return dict(_custom(
        [_PH, _PK, _s("a", "mol A⁻", "mol"), _s("ha", "mol HA", "mol"), _s("add", f"mol {added} added", "mol")],
        ph=(f"pk + log( [ {top} | {bottom} ] )", lambda v: v["pk"] + logterm(v)),
        pk=(f"ph − log( [ {top} | {bottom} ] )", lambda v: v["ph"] - logterm(v)),
        add=((f"[ {r} × ha − a | 1 + {r} ]" if sign > 0 else f"[ a − {r} × ha | 1 + {r} ]"),
             lambda v: sign * (ratio(v) * v["ha"] - v["a"]) / (1 + ratio(v))),
        a=(f"{r} × ( {bottom} ) {down} add", lambda v: ratio(v) * (v["ha"] - sign * v["add"]) - sign * v["add"]),
        ha=(f"[ {top} | {r} ] {up} add", lambda v: (v["a"] + sign * v["add"]) / ratio(v) + sign * v["add"])),
        notes=["Only while some of both forms is left. If the buffer is used up, choose Any amount."])


def _capacity_parts(v):
    h, ka = 10 ** -v["ph"], 10 ** -v["pk"]
    return h + KW / h, ka * h / (ka + h) ** 2


_H, _KA = "10^( − ph )", "10^( − pk )"
_SHARE = f"[ {_KA} × {_H} | ( {_KA} + {_H} ) ^ 2 ]"
_ENDS = f"{_H} + [ Kw | {_H} ]"

FORMULAS.update({
    "strong_acid": _strong("acid", False), "strong_base": _strong("base", False),
    "diluted_acid": _strong("acid", True), "diluted_base": _strong("base", True),
    "weak_acid": _weak("acid"), "weak_base": _weak("base"),
    "buffer_acid": _buffer_mass("acid"), "buffer_base": _buffer_mass("base"),
    "alpha_base": _fraction("base"), "alpha_acid": _fraction("acid"),
    "drift_base": _drift("base"), "drift_acid": _drift("acid"),
    # pH and pKa each have two answers here, so only β and c can be solved for
    "capacity": _custom(
        [_s("beta", "β", "mol/(L·pH)"), _s("c", "total c", CONC), _PH, _PK],
        beta=(f"2.303 × // ( {_ENDS} // + c × {_SHARE} )",
              lambda v: math.log(10) * (_capacity_parts(v)[0] + v["c"] * _capacity_parts(v)[1])),
        c=(f"[ [ beta | 2.303 ] − ( {_ENDS} ) | {_SHARE} ]",
           lambda v: (v["beta"] / math.log(10) - _capacity_parts(v)[0]) / _capacity_parts(v)[1])),
})


def targets(formula: str) -> list[str]:
    """Slot keys that can be solved for."""
    spec = FORMULAS[formula]
    return [s["key"] for s in spec["slots"] if "powers" in spec or s["key"] in spec["forms"]]


def rearrange(formula: str, target: str) -> tuple[list[str], list[str]]:
    """(numerator keys, denominator keys) of `target = ...` for a product formula."""
    powers = FORMULAS[formula]["powers"]
    others = [k for k in powers if k != target]
    return ([k for k in others if powers[k] != powers[target]],
            [k for k in others if powers[k] == powers[target]])


def layout(formula: str, target: str) -> list[str]:
    """Tokens for the right-hand side of `target = ...`."""
    spec = FORMULAS[formula]
    if "forms" in spec:
        return spec["forms"][target][0].split()
    top, bottom = rearrange(formula, target)
    above, below = spec["top"], spec["under"]
    if spec["powers"][target] < 0:  # the constant moves to the other side of the bar
        above, below = below, above
    top = " × ".join(([above] if above else []) + top)
    bottom = " × ".join(([below] if below else []) + bottom)
    return f"[ {top or 1} | {bottom} ]".split() if bottom else top.split()


def sig_figs(text: str) -> int:
    """Significant figures as typed. Trailing zeros of a whole number do not count."""
    mantissa = text.strip().lower().lstrip("+-").split("e")[0]
    digits = mantissa.replace(".", "").lstrip("0")
    if "." not in mantissa:
        digits = digits.rstrip("0")
    return max(1, len(digits))


def round_sig(value: float, figures: int) -> str:
    text = f"{value:#.{figures}g}".rstrip(".")
    return text.replace(".e", "e")


@dataclass(frozen=True)
class FormulaResult:
    value: float | None = None        # in the unit asked for
    rounded: str = ""
    steps: tuple[str, ...] = ()
    bad: dict = field(default_factory=dict)   # slot key -> "missing" or why it is invalid
    error: str = ""
    work: tuple = ()  # formatted lines, see work_line


def solve_formula(formula: str, target: str, raw: dict[str, tuple[str, str]]) -> FormulaResult:
    """Solve a card for `target`. raw: {key: (typed text, unit)}; the target needs only its unit."""
    spec = FORMULAS[formula]
    slots = {s["key"]: s for s in spec["slots"]}
    values: dict[str, float | None] = {target: None}
    bad, converted, figures, used = {}, [], [], set(layout(formula, target))
    for key, slot in slots.items():
        if key == target or ("forms" in spec and key not in used):
            continue
        text, unit = raw.get(key, ("", ""))
        if not text.strip():
            bad[key] = "missing"
            continue
        try:
            number = float(text)
        except ValueError:
            bad[key] = "is not a number"
            continue
        units = slot["units"]
        scale, offset = units.get(unit, next(iter(units.values())))
        base = number * scale + offset
        if not math.isfinite(base) or (not slot["signed"] and base <= 0):
            bad[key] = "must be above zero"
        elif key == "purity" and base > 1:
            bad[key] = "cannot exceed 100 %"
        else:
            values[key] = base
            if not slot["exact"] and not (key == "purity" and base == 1):
                figures.append(sig_figs(text))
            if (scale, offset) != (1, 0):
                converted.append(f"{slot['symbol']}: {text.strip()} {unit} = {base:.6g} {next(iter(units))}")
    if bad:
        return FormulaResult(bad=bad)
    slot = slots[target]
    try:
        if "powers" in spec:
            base = solve_power(values, spec["powers"], spec["constant"])
        else:
            base = spec["forms"][target][1](values)
        if not math.isfinite(base):
            raise OverflowError
    except (OverflowError, ZeroDivisionError, ValueError, TypeError):
        return FormulaResult(error="No real answer for these numbers. Check signs and sizes.")
    if not slot["signed"] and base <= 0:
        return FormulaResult(error=f"{slot['symbol']} would not be above zero. Check the numbers.")
    known = dict(values, **{target: base})
    if formula == "dilution" and known["c2"] > known["c1"] * (1 + 1e-9):
        return FormulaResult(error="A dilution cannot raise the concentration (C2 > C1).")
    if target == "purity" and base > 1 + 1e-9:
        return FormulaResult(error="That gives a purity above 100 %. Check the numbers.")
    units = slot["units"]
    unit = raw.get(target, ("", ""))[1]
    unit = unit if unit in units else next(iter(units))
    scale, offset = units[unit]
    value = (base - offset) / scale

    def written(write):
        swaps = {"[": "(", "]": ")", "|": ") ÷ ("}
        text = " ".join(write(t) if t in slots else swaps.get(t, t)
                        for t in layout(formula, target) if t != "//")
        return text

    def number(key):
        x = f"{values[key]:.6g}"
        return f"({x})" if values[key] < 0 else x

    steps = [*converted, f"{slot['symbol']} = " + written(lambda k: slots[k]["symbol"]),
             f"{slot['symbol']} = " + written(number), f"{slot['symbol']} = {value:.6g} {unit}".rstrip()]
    rounded = f"{value:.5g}"
    if "powers" in spec and figures:  # the simple sig-fig rule only holds for × and ÷
        rounded = round_sig(value, min(figures))
        steps.append(f"To {min(figures)} significant figure(s): {rounded} {unit}".rstrip())
    # free energy (or a cell potential, with the opposite sign) also gets a conclusion
    energy = {"gibbs_hs": "dg", "gibbs_k": "dg", "gibbs_q": "g", "dg_cell": "dg"}.get(formula)
    if energy:
        steps.append(f"Conclusion: {spontaneity(known[energy])}")
    elif formula in ("nernst", "nernst_25", "e_and_k", "conc_cell"):
        steps.append(f"Conclusion: {spontaneity(-known['e'])}")
    def tokens(write):
        return [slot["symbol"], "=", *(write(t) if t in slots else t for t in layout(formula, target))]

    work = [work_line("head", "Convert units"), *(work_line("text", line) for line in converted)] if converted else []
    work += [work_line("head", "Formula"), work_line("eq", tokens(lambda k: slots[k]["symbol"])),
             work_line("head", "Substitute"), work_line("eq", tokens(number)),
             work_line("head", "Answer"), work_line("text", f"{slot['symbol']} = {value:.6g} {unit}".rstrip())]
    work += [work_line("text", line) for line in steps if line.startswith(("To ", "Conclusion"))]
    return FormulaResult(value, rounded, tuple(steps), work=tuple(work))


def example_words(formula: str, raw: dict[str, tuple[str, str]], target: str) -> tuple[str, str]:
    """(what is given, what comes out) for a card filled in with `raw`, worked out the way the card does it."""
    slots = {s["key"]: s for s in FORMULAS[formula]["slots"]}
    filled = {k: (s["default"], next(iter(s["units"]))) for k, s in slots.items()} | raw
    result = solve_formula(formula, target, filled)
    if result.error or result.bad:
        raise ValueError(result.error or f"The example leaves out {', '.join(result.bad)}.")
    given = [f"{slots[k]['symbol']} = {text} {unit}".rstrip() for k, (text, unit) in raw.items()]
    return "  ·  ".join(given), f"{slots[target]['symbol']} = {result.rounded} {next(iter(slots[target]['units']))}".rstrip()


_GAS_LAW = ("ideal_gas", "density", "osmotic", "kp_kc", "vdw", "faraday_gas")  # these use R in L·atm


def constants_used(formula: str) -> list[str]:
    """One descriptor per constant that appears in any arrangement of a card."""
    words = {w for target in targets(formula) for token in layout(formula, target)
             for w in token.replace("(", " ").replace(")", " ").replace("−", " ").split()}
    known = {
        "R": ("R = 0.082057 L·atm/(mol·K), gas constant" if formula in _GAS_LAW
              else "R = 8.3145 J/(mol·K), gas constant"),
        "F": "F = 96485 C/mol, Faraday constant",
        "h": "h = 6.6261e-34 J·s, Planck constant",
        "c": "c = 2.9979e8 m/s, speed of light",
        "0.05916": "0.05916 V = 2.303·R·T/F at 25 °C",
        "Kw": "Kw = 1.0e-14 at 25 °C, ion product of water",
        "14": "14 = pKw at 25 °C",
        "2.303": "2.303 = ln 10",
    }
    # calorimetry's c is a specific heat, which is a slot and never a printed token
    keys = {s["key"] for s in FORMULAS[formula]["slots"]}
    notes = [note for name, note in known.items() if name in words and name not in keys]
    notes += FORMULAS[formula].get("notes", [])
    if formula in ("boiling", "freezing"):
        notes.append("K is filled in for water: Kb = 0.512, Kf = 1.86 °C·kg/mol")
    return notes


# calculators that are not cards but still rely on a constant
FORM_CONSTANTS = {
    ("Real gas (van der Waals)", "van der Waals"): "R = 0.082057 L·atm/(mol·K), gas constant. a and b depend on the gas.",
    ("Strong acid or base", "pH"): "Kw = 1.0e-14 at 25 °C, ion product of water",
    ("Strong acid or base", "After dilution"): "Kw = 1.0e-14 at 25 °C, ion product of water",
    ("pH drift after adding acid or base", "Drift"): "Kw = 1.0e-14 at 25 °C, ion product of water",
    ("Buffer capacity", "Capacity"): "Kw = 1.0e-14 at 25 °C, ion product of water",
}


# ---------- ICE table as filled in on paper ----------
@dataclass(frozen=True)
class IceColumn:
    species: str
    coefficient: int
    sign: int        # -1 reactant, +1 product
    in_k: bool       # solids and liquids are left out

    @property
    def change(self) -> str:
        if not self.in_k:
            return "—"
        return ("−" if self.sign < 0 else "+") + (str(self.coefficient) if self.coefficient > 1 else "") + "x"


def ice_columns(reactants: str, products: str) -> list[IceColumn]:
    """One column per species of the balanced reaction."""
    done = balance_equation(f"{reactants} -> {products}")
    return [IceColumn(name, n, sign, not re.search(r"\((s|l)\)$", name))
            for sign, side in ((-1, done.reactants), (1, done.products)) for n, name in side]


@dataclass(frozen=True)
class IceResult:
    change: dict = field(default_factory=dict)
    equilibrium: dict = field(default_factory=dict)
    k: str = ""
    steps: tuple[str, ...] = ()
    work: tuple = ()    # formatted lines, see work_line
    bad: tuple = ()     # ("I", species), ("E", species) or ("K", "")
    error: str = ""


def ice_problem(reactants: str, products: str, initial: dict[str, str],
                equilibrium: dict[str, str], k: str = "") -> IceResult:
    """Give K to find equilibrium values, or one equilibrium value to find K. Blank initial = 0."""
    try:
        columns = [c for c in ice_columns(reactants, products) if c.in_k]
    except ValueError as exc:
        return IceResult(error=str(exc))
    bad = []

    def read(text, tag):
        if not text.strip():
            return None
        try:
            value = float(text)
            if math.isfinite(value) and value >= 0:
                return value
        except ValueError:
            pass
        bad.append(tag)
        return None

    start = {c.species: read(initial.get(c.species, ""), ("I", c.species)) or 0.0 for c in columns}
    ends = {c.species: read(equilibrium.get(c.species, ""), ("E", c.species)) for c in columns}
    known = {name: v for name, v in ends.items() if v is not None}
    constant = read(k, ("K", ""))
    if bad:
        return IceResult(bad=tuple(bad), error="Use numbers of zero or more in the red boxes.")
    if constant is not None and known:
        return IceResult(error="Give K, or one equilibrium value to find K, not both.")
    if constant is None and not known:
        return IceResult(bad=(("K", ""),), error="Enter K, or one equilibrium concentration to find K.")
    try:
        if constant is None:
            name, value = next(iter(known.items()))
            nu = {c.species: c.sign * c.coefficient for c in columns}
            x = (value - start[name]) / nu[name]
            final = {s: start[s] + nu[s] * x for s in start}
            if any(v <= 0 for v in final.values()):
                raise ValueError("That equilibrium value would make a concentration zero or negative.")
            if any(not math.isclose(final[s], v, rel_tol=0.01) for s, v in known.items()):
                raise ValueError("The equilibrium values do not agree with the reaction's ratios.")
            constant = math.prod(final[s] ** nu[s] for s in final)
        equation = f"{reactants} -> {products}"
        rows = ice_table(equation, start, constant)
        given = ", ".join(f"{s}={v:.12g}" for s, v in start.items())
        steps = _extra("ICE table", "ICE", {"eq": equation, "initial": given, "k": constant})[0]
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        return IceResult(error=str(exc))
    nu = {c.species: c.sign * c.coefficient for c in columns}
    first = next(iter(rows))
    return IceResult({s: f"{c:+.5g}" for s, (_, c, _) in rows.items()},
                     {s: f"{e:.5g}" for s, (_, _, e) in rows.items()}, f"{constant:.5g}", tuple(steps),
                     ice_work(nu, start, constant, rows[first][1] / nu[first], rows))


def work_line(kind: str, value) -> tuple:
    """("head", text), ("text", text) or ("eq", tokens). Tokens use "[ top | bottom ]" for fractions."""
    return kind, value.split() if kind == "eq" and isinstance(value, str) else value


def ice_work(nu: dict[str, int], start: dict, k: float, x: float, rows: dict) -> tuple:
    def expression(term):
        def side(sign):
            parts = [term(s) + {1: "", 2: "²", 3: "³"}.get(abs(n), f"^{abs(n)}")
                     for s, n in nu.items() if n * sign > 0]
            return " × ".join(parts).split() or ["1"]
        return ["[", *side(1), "|", *side(-1), "]"]

    def change(s):
        amount = "x" if abs(nu[s]) == 1 else f"{abs(nu[s])}x"
        return f"({_n(start[s])}{'+' if nu[s] > 0 else '−'}{amount})"

    work = [work_line("head", "Equilibrium expression"),
            work_line("eq", ["K", "=", *expression(lambda s: f"[{s}]")]),
            work_line("eq", [_n(k), "=", *expression(change)])]
    exact = ice_quadratic(nu, start, k)
    if exact and exact[0]:
        a, b, c, roots = exact
        sa, sb, sc = (f"({_n(v)})" for v in (a, b, c))
        work += [work_line("head", "Rearrange to a x² + b x + c = 0"),
                 work_line("text", f"{_n(a)}x² + {sb}x + {sc} = 0"),
                 work_line("head", "Quadratic formula"),
                 work_line("eq", "x = [ −b ± √( b² − 4ac ) | 2a ]"),
                 work_line("eq", ["x", "=", "[", f"−{sb}", "±", f"√( {sb}² − 4{sa}{sc} )", "|", f"2{sa}", "]"]),
                 work_line("text", "Roots: " + " or ".join(f"x = {_n(r)}" for r in roots)),
                 work_line("text", f"x = {_n(x)} is the one that keeps every concentration positive.")]
    elif exact:
        work += [work_line("head", "The x² terms cancel"),
                 work_line("text", f"({_n(exact[1])})x + ({_n(exact[2])}) = 0, so x = {_n(x)}")]
    else:
        work += [work_line("head", "Solve for x"),
                 work_line("text", f"This is higher than quadratic, so it is solved numerically: x = {_n(x)}")]
    return (*work, work_line("head", "Check"),
            work_line("eq", [*expression(lambda s: _n(rows[s][2])), "=", _n(k)]))


# ---------- solubility card ----------
def ksp_card(salt: str) -> str:
    """Register (once) the fraction card for one salt and return its FORMULAS key."""
    cation, m, anion, n = salt_ions(salt)
    key = f"ksp:{salt}"
    mm = molar_mass(formula=salt)
    one = lambda side: "" if side == 1 else f" ^ {side}"
    times = lambda count, s: s if count == 1 else f"{count} × {s}"
    left = lambda s: f"( cc + {times(m, s)} ){one(m)}"
    right = lambda s: f"( ca + {times(n, s)} ){one(n)}"

    def common(v, mine, other, count, other_count):
        result = (v["ksp"] / (v[other] + other_count * v["s"]) ** other_count) ** (1 / count) - count * v["s"]
        if result < -1e-9:
            raise ValueError("No common-ion concentration gives that.")
        return max(0.0, result)

    root = lambda side: "" if side == 1 else f" ^( [ 1 | {side} ] )"
    spec = _custom(
        [_s("s", "s", {"M": (1, 0), "g/L": (1 / mm, 0)}), _s("ksp", "Ksp"),
         _s("cc", f"[{cation}]₀", "M", True, True, "0"), _s("ca", f"[{anion}]₀", "M", True, True, "0")],
        s=(f"find 𝑠 so that // {left('𝑠')} × {right('𝑠')} // = ksp",
           lambda v: molar_solubility(v["ksp"], m, n, v["cc"], v["ca"])),
        ksp=(f"{left('s')} × {right('s')}",
             lambda v: (v["cc"] + m * v["s"]) ** m * (v["ca"] + n * v["s"]) ** n),
        cc=(f"( [ ksp | {right('s')} ] ){root(m)} − {m} × s", lambda v: common(v, "cc", "ca", m, n)),
        ca=(f"( [ ksp | {left('s')} ] ){root(n)} − {n} × s", lambda v: common(v, "ca", "cc", n, m)))
    spec["note"] = f"{salt}(s) ⇌ {m if m > 1 else ''} {cation} + {n if n > 1 else ''} {anion}".replace("  ", " ")
    FORMULAS[key] = spec
    return key
