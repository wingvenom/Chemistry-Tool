"""Bench maths: units, significant figures, uncertainty, reagents, fits, calibration, statistics.

No tkinter here. Every function raises ValueError with a sentence the panel can show as it is.
"""
from __future__ import annotations

import ast
import math
import re
from dataclasses import dataclass, field
from decimal import ROUND_HALF_UP, Decimal, DecimalException, localcontext

import numpy as np

from engines import calc_engine as ce

# ---------- units ----------
# quantity: {unit: (scale, offset)}, where base value = value * scale + offset
UNITS = {
    "Mass": {"g": (1, 0), "mg": (1e-3, 0), "µg": (1e-6, 0), "ng": (1e-9, 0), "kg": (1e3, 0),
             "lb": (453.59237, 0), "oz": (28.349523125, 0)},
    "Volume": {"mL": (1e-3, 0), "L": (1, 0), "µL": (1e-6, 0), "nL": (1e-9, 0), "cm³": (1e-3, 0),
               "m³": (1e3, 0), "US fl oz": (0.0295735295625, 0), "US gal": (3.785411784, 0)},
    "Amount": {"mol": (1, 0), "mmol": (1e-3, 0), "µmol": (1e-6, 0), "nmol": (1e-9, 0)},
    "Temperature": {"°C": (1, 273.15), "K": (1, 0), "°F": (5 / 9, 459.67 * 5 / 9)},
    "Pressure": {"atm": (101325, 0), "kPa": (1e3, 0), "Pa": (1, 0), "bar": (1e5, 0), "mbar": (100, 0),
                 "torr": (101325 / 760, 0), "mmHg": (133.322387415, 0), "psi": (6894.757293168, 0)},
    "Energy": {"kJ": (1e3, 0), "J": (1, 0), "kcal": (4184, 0), "cal": (4.184, 0), "kWh": (3.6e6, 0)},
    "Molecular energy": {"kJ/mol": (1, 0), "kcal/mol": (4.184, 0), "eV": (96.48533212331, 0),
                         "cm⁻¹": (0.01196265657, 0), "Hartree": (2625.4996394799, 0)},
    "Length": {"nm": (1e-9, 0), "m": (1, 0), "cm": (1e-2, 0), "mm": (1e-3, 0), "µm": (1e-6, 0),
               "Å": (1e-10, 0), "pm": (1e-12, 0), "in": (0.0254, 0)},
    "Time": {"min": (60, 0), "s": (1, 0), "ms": (1e-3, 0), "h": (3600, 0), "day": (86400, 0)},
}


def convert(quantity: str, value: float, unit: str) -> dict[str, float]:
    """The same amount in every unit of that quantity."""
    units = UNITS[quantity]
    scale, offset = units[unit]
    base = value * scale + offset
    if not math.isfinite(base):
        raise ValueError("That number is too large.")
    if quantity == "Temperature" and base < -1e-9:
        raise ValueError("That is below absolute zero.")
    return {name: value if name == unit else (base - o) / s for name, (s, o) in units.items()}


# molar units in mol/L; mass units in g/L. % w/v is g per 100 mL.
MOLAR = {"M": 1, "mM": 1e-3, "µM": 1e-6, "nM": 1e-9}
BY_MASS = {"mg/mL": 1, "g/L": 1, "µg/mL": 1e-3, "% w/v": 10, "ppm (mg/L)": 1e-3, "ppb (µg/L)": 1e-6}


def convert_concentration(value: float, unit: str, molar_mass: float | None = None) -> dict[str, float]:
    """Molar and mass concentrations. Crossing between the two kinds needs the molar mass."""
    if value < 0:
        raise ValueError("A concentration can't be negative.")
    if molar_mass is not None and molar_mass <= 0:
        raise ValueError("The molar mass must be above 0.")
    if unit in MOLAR:
        molar, mass = value * MOLAR[unit], None if molar_mass is None else value * MOLAR[unit] * molar_mass
    else:
        mass, molar = value * BY_MASS[unit], None if molar_mass is None else value * BY_MASS[unit] / molar_mass
    found = {}
    for table, amount in ((MOLAR, molar), (BY_MASS, mass)):
        if amount is not None:
            found.update({name: value if name == unit else amount / size for name, size in table.items()})
    return found


def molar_mass_of(text: str) -> float:
    """A molar mass typed as a number ("58.44") or as a formula ("NaCl")."""
    text = text.strip()
    try:
        value = float(text)
    except ValueError:
        return ce.molar_mass(formula=text)
    if not 0 < value < math.inf:
        raise ValueError("The molar mass must be above 0.")
    return value


# ---------- formulas typed by the user ----------
def _tree(text: str) -> ast.expr:
    """Parse arithmetic only. Nothing typed here is ever run as Python."""
    text = text.strip().replace("^", "**").replace("×", "*").replace("·", "*").replace("÷", "/").replace("−", "-")
    if not text:
        raise ValueError("Type a formula.")
    if len(text) > 400:
        raise ValueError("That formula is too long.")
    try:
        return ast.parse(text, mode="eval").body
    except (SyntaxError, ValueError, RecursionError, MemoryError):
        raise ValueError("Can't read that formula. Use + − * / ^ ( ) and write * for every multiplication.") from None


_FUNCTIONS = {  # name: (function, derivative)
    "sqrt": (math.sqrt, lambda x: 0.5 / math.sqrt(x)),
    "ln": (math.log, lambda x: 1 / x),
    "log": (math.log10, lambda x: 1 / (x * math.log(10))),
    "log10": (math.log10, lambda x: 1 / (x * math.log(10))),
    "exp": (math.exp, math.exp),
    "abs": (abs, lambda x: math.copysign(1, x)),
}
_CONSTANTS = {"pi": math.pi}


def variables(formula: str) -> list[str]:
    """The names used in a formula, in the order they appear."""
    names = []
    tree = _tree(formula)
    called = {id(n.func) for n in ast.walk(tree) if isinstance(n, ast.Call)}
    for node in sorted((n for n in ast.walk(tree) if isinstance(n, ast.Name) and id(n) not in called),
                       key=lambda n: (n.lineno, n.col_offset)):
        if node.id not in names and node.id not in _CONSTANTS:
            names.append(node.id)
    return names


@dataclass(frozen=True)
class Propagated:
    value: float
    uncertainty: float
    shares: dict[str, float]  # name: percent of the variance that comes from it


def propagate(formula: str, values: dict[str, tuple[float, float]]) -> Propagated:
    """First-order propagation for independent errors: u² = Σ (∂f/∂x · u(x))².

    The derivatives are exact (carried along with each value), not finite differences.
    """
    def run(node):  # returns (value, {name: derivative})
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value), {}
        if isinstance(node, ast.Name):
            if node.id in values:
                return float(values[node.id][0]), {node.id: 1.0}
            if node.id in _CONSTANTS:
                return _CONSTANTS[node.id], {}
            raise ValueError(f"Give a value for {node.id}.")
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            x, dx = run(node.operand)
            sign = -1 if isinstance(node.op, ast.USub) else 1
            return sign * x, {k: sign * d for k, d in dx.items()}
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and len(node.args) == 1 and not node.keywords:
            if node.func.id not in _FUNCTIONS:
                raise ValueError(f"{node.func.id}() isn't available. Use sqrt, ln, log, exp or abs.")
            f, slope = _FUNCTIONS[node.func.id]
            x, dx = run(node.args[0])
            k = slope(x) if dx else 0
            return f(x), {name: k * d for name, d in dx.items()}
        if isinstance(node, ast.BinOp):
            (x, dx), (y, dy) = run(node.left), run(node.right)
            if isinstance(node.op, ast.Add):
                value, kx, ky = x + y, 1, 1
            elif isinstance(node.op, ast.Sub):
                value, kx, ky = x - y, 1, -1
            elif isinstance(node.op, ast.Mult):
                value, kx, ky = x * y, y, x
            elif isinstance(node.op, ast.Div):
                value, kx, ky = x / y, 1 / y, -x / y ** 2
            elif isinstance(node.op, ast.Pow):
                value = x ** y
                if isinstance(value, complex):
                    raise ValueError("That takes a root of a negative number.")
                kx = y * x ** (y - 1) if dx else 0
                ky = value * math.log(x) if dy else 0
            else:
                raise ValueError("Use only + − * / ^ in the formula.")
            return value, {k: kx * dx.get(k, 0) + ky * dy.get(k, 0) for k in {**dx, **dy}}
        raise ValueError("Use only numbers, names, + − * / ^ and sqrt, ln, log, exp, abs.")

    if any(u < 0 for _, u in values.values()):
        raise ValueError("An uncertainty can't be negative.")
    try:
        value, slopes = run(_tree(formula))
        parts = {k: (d * values[k][1]) ** 2 for k, d in slopes.items()}
    except ZeroDivisionError:
        raise ValueError("That divides by zero.") from None
    except OverflowError:
        raise ValueError("That number is too large.") from None
    except ValueError as exc:
        if "math domain" in str(exc) or "expected a" in str(exc):
            raise ValueError("That takes a log or root of a number that is not allowed.") from None
        raise
    total = sum(parts.values())
    if not (math.isfinite(value) and math.isfinite(total)):
        raise ValueError("That number is too large.")
    return Propagated(value, math.sqrt(total),
                      {k: 100 * p / total if total else 0.0 for k, p in parts.items()})


def plus_minus(value: float, uncertainty: float) -> str:
    """"12.3 ± 0.4": the uncertainty to one figure (two if it starts with 1), the value to match."""
    if uncertainty <= 0 or not math.isfinite(uncertainty):
        return f"{value:.6g}"
    u = Decimal(repr(float(uncertainty)))
    figures = 2 if u.scaleb(-u.adjusted()) < Decimal("1.95") else 1
    place = u.adjusted() - figures + 1
    u = u.quantize(Decimal(1).scaleb(place), ROUND_HALF_UP)
    v = Decimal(repr(float(value)))
    if v.adjusted() - place > 24:  # an uncertainty far below the last digit a float carries
        return f"{value:.6g} ± {float(uncertainty):.2g}"
    v = v.quantize(Decimal(1).scaleb(place), ROUND_HALF_UP)
    top = max(v.adjusted() if v else place, u.adjusted())
    if place <= 0 and -4 <= top < 7:
        return f"{v:f} ± {u:f}"
    digits = max(0, top - place)
    return f"({v.scaleb(-top):.{digits}f} ± {u.scaleb(-top):.{digits}f}) × 10^{top}"


# ---------- significant figures ----------
def _last_place(text: str) -> int:
    """Power of ten of the last significant digit: "1.50" gives −2, "1500" gives 2."""
    number = Decimal(text)
    if not number:
        return number.as_tuple().exponent
    return number.adjusted() - ce.sig_figs(text) + 1


def show_place(value: Decimal, place: int) -> str:
    """Round to a power of ten and write it so the significant figures are plain to see."""
    rounded = value.quantize(Decimal(1).scaleb(place), ROUND_HALF_UP)
    if not rounded:
        return f"{rounded:f}" if place <= 0 else "0"
    top = rounded.adjusted()
    plain_ends_in_zero = place == 0 and str(rounded)[-1] == "0"
    if place > 0 or plain_ends_in_zero or top < -4 or top > 9:
        return f"{rounded.scaleb(-top):.{max(0, top - place)}f} × 10^{top}"
    return f"{rounded:f}"


def round_figures(text: str, figures: int) -> str:
    if figures != int(figures) or not 1 <= figures <= 15:
        raise ValueError("Choose 1 to 15 figures.")
    try:
        value = Decimal(text.strip())
    except DecimalException:
        raise ValueError("Type a plain number.") from None
    if not value.is_finite() or abs(value.adjusted()) > 300:
        raise ValueError("Type a plain number.")
    if not value:
        return "0"
    place = value.adjusted() - int(figures) + 1
    rounded = value.quantize(Decimal(1).scaleb(place), ROUND_HALF_UP)
    return show_place(value, place + (rounded.adjusted() > value.adjusted()))


@dataclass(frozen=True)
class SigFigResult:
    text: str
    unrounded: str
    figures: int | None  # None when every number was exact
    steps: tuple[str, ...]


def sig_fig_arithmetic(expression: str) -> SigFigResult:
    """Work out typed numbers with the + − rule (decimal places) and the × ÷ rule (figures).

    Nothing is rounded until the end. Mark an exact number, such as a count, with "!": 2!
    """
    marked = re.sub(r"(?<![\w.])((?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)!", r"exact(\1)", expression)
    tree = _tree(marked)
    source = marked.strip().replace("^", "**").replace("×", "*").replace("·", "*").replace("÷", "/").replace("−", "-")
    steps = []

    def figures(value, place):
        return max(1, value.adjusted() - place + 1) if value else 1

    def product(value, *parts):
        """The last place of a product: as many figures as the poorest part. None means exact."""
        known = [figures(v, p) for v, p in parts if p is not None]
        return None if not known else (value.adjusted() if value else 0) - min(known) + 1

    def run(node):  # returns (value, place of the last significant digit or None if exact)
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            text = ast.get_source_segment(source, node)
            if not re.fullmatch(r"[\d.eE+-]+", text):
                raise ValueError("Type plain numbers.")
            return Decimal(text), _last_place(text)
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
            value, place = run(node.operand)
            return (-value if isinstance(node.op, ast.USub) else value), place
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and len(node.args) == 1:
            value, place = run(node.args[0])
            name = node.func.id
            if name == "exact":
                return value, None
            if name == "sqrt":
                result = value.sqrt()
                return result, product(result, (value, place))
            if name in ("log", "log10", "ln"):
                result = value.ln() if name == "ln" else value.log10()
                if place is None:
                    return result, None
                steps.append(f"{name}: {figures(value, place)} figures in, so {figures(value, place)} decimal places out")
                return result, -figures(value, place)
            if name == "exp":
                result = value.exp()
                return result, None if place is None else result.adjusted() - max(1, -place) + 1
            raise ValueError("Use sqrt, ln, log or exp.")
        if isinstance(node, ast.BinOp):
            (x, px), (y, py) = run(node.left), run(node.right)
            if isinstance(node.op, (ast.Add, ast.Sub)):
                result = x + y if isinstance(node.op, ast.Add) else x - y
                places = [p for p in (px, py) if p is not None]
                place = max(places) if places else None
                if place is not None:
                    steps.append(f"{'+' if isinstance(node.op, ast.Add) else '−'}: good to the "
                                 f"{_place_name(place)}")
                return result, place
            if isinstance(node.op, (ast.Mult, ast.Div)):
                result = x * y if isinstance(node.op, ast.Mult) else x / y
                place = product(result, (x, px), (y, py))
                if place is not None:
                    least = min(figures(v, p) for v, p in ((x, px), (y, py)) if p is not None)
                    steps.append(f"{'×' if isinstance(node.op, ast.Mult) else '÷'}: {least} significant "
                                 f"figure{'s' if least > 1 else ''}")
                return result, place
            if isinstance(node.op, ast.Pow):
                if y != y.to_integral_value() or abs(y) > 50:
                    raise ValueError("Use a whole-number power up to 50, or sqrt().")
                result = x ** int(y)
                return result, product(result, (x, px))
        raise ValueError("Use only numbers, + − * / ^ and sqrt, ln, log, exp.")

    try:
        with localcontext() as context:
            context.prec = 40
            value, place = run(tree)
            if not value.is_finite() or abs(value.adjusted()) > 300:
                raise ValueError("That number is too large or too small.")
            plain = f"{float(value):.10g}"
            if place is None:
                return SigFigResult(plain, plain, None, tuple(steps))
            shown = show_place(value, place)
            return SigFigResult(shown, plain, figures(value, place), tuple(steps))
    except (DecimalException, ZeroDivisionError):
        raise ValueError("That can't be worked out (dividing by zero, or a log or root of a negative).") from None


def _place_name(place: int) -> str:
    names = {0: "ones", 1: "tens", 2: "hundreds", 3: "thousands", -1: "tenths", -2: "hundredths", -3: "thousandths"}
    return names.get(place, f"10^{place} place")


# ---------- solutions ----------
def concentrated_molarity(percent: float, density: float, molar_mass: float) -> float:
    """Molarity of a bottle labelled in % w/w, with density in g/mL."""
    if not 0 < percent <= 100:
        raise ValueError("The percentage must be above 0 and at most 100.")
    if density <= 0 or molar_mass <= 0:
        raise ValueError("Density and molar mass must be above 0.")
    return 10 * percent * density / molar_mass


def volume_from_stock(stock: float, target: float, volume: float) -> float:
    """C1·V1 = C2·V2 for V1, refusing to "dilute" upwards."""
    if stock <= 0 or target <= 0 or volume <= 0:
        raise ValueError("Concentrations and volumes must be above 0.")
    if target > stock:
        raise ValueError(f"The stock is only {stock:.4g} M, so it can't make {target:.4g} M.")
    return target * volume / stock


def numbers(text: str) -> list[float]:
    """Numbers separated by commas, semicolons, spaces or new lines."""
    found = []
    for part in re.split(r"[\s,;]+", text.strip()):
        if not part:
            continue
        try:
            value = float(part)
        except ValueError:
            raise ValueError(f"“{part}” is not a number.") from None
        if not math.isfinite(value):
            raise ValueError(f"“{part}” is not a number.")
        found.append(value)
    return found


# ---------- synthesis ----------
def atom_economy(equation: str, product: str) -> float:
    """Percent of the reactant mass that ends up in the product wanted."""
    balanced = ce.balance_equation(equation)
    made = {name: count for count, name in balanced.products}
    product = product.strip()
    if product not in made:
        raise ValueError("Type which product you want: " + ", ".join(made) + ".")
    used = sum(count * ce.molar_mass(formula=name) for count, name in balanced.reactants)
    return 100 * made[product] * ce.molar_mass(formula=product) / used


def e_factor(inputs: float, product: float) -> float:
    """Mass of waste per mass of product."""
    if inputs <= 0 or product <= 0:
        raise ValueError("Masses must be above 0.")
    if product > inputs:
        raise ValueError("The product can't weigh more than everything that went in.")
    return (inputs - product) / product


@dataclass(frozen=True)
class Reagent:
    name: str
    molar_mass: float
    amount: float
    unit: str  # mg, g, mmol, mol, mL, µL or equiv
    coefficient: float = 1
    density: float | None = None  # g/mL


@dataclass(frozen=True)
class ReagentRow:
    name: str
    mmol: float
    equiv: float  # against the limiting reagent, allowing for the coefficients
    mg: float
    ml: float | None
    limiting: bool


def reagent_table(reagents: list[Reagent]) -> list[ReagentRow]:
    """Fill in a reagent table. "equiv" amounts are molar equivalents of the first reagent."""
    if not reagents:
        raise ValueError("Add at least one reagent.")
    mmol = []
    for i, r in enumerate(reagents):
        if r.molar_mass <= 0 or r.amount <= 0 or r.coefficient <= 0 or (r.density is not None and r.density <= 0):
            raise ValueError(f"{r.name}: every number must be above 0.")
        if r.unit in ("mL", "µL"):
            if r.density is None:
                raise ValueError(f"{r.name}: a volume needs the density.")
            n = r.amount * (1 if r.unit == "mL" else 1e-3) * r.density * 1000 / r.molar_mass
        elif r.unit == "equiv":
            if not i:
                raise ValueError("Give the first reagent as a mass, volume or mmol. The others can be equivalents of it.")
            n = r.amount * mmol[0]
        else:
            n = r.amount * {"mg": 1 / r.molar_mass, "g": 1000 / r.molar_mass, "mmol": 1, "mol": 1000}[r.unit]
        mmol.append(n)
    extent = [n / r.coefficient for n, r in zip(mmol, reagents)]
    least = min(extent)
    return [ReagentRow(r.name, n, x / least, n * r.molar_mass,
                       n * r.molar_mass / 1000 / r.density if r.density else None, math.isclose(x, least, rel_tol=1e-9))
            for r, n, x in zip(reagents, mmol, extent)]


def theoretical_mg(rows: list[ReagentRow], reagents: list[Reagent], molar_mass: float, coefficient: float = 1) -> float:
    if molar_mass <= 0 or coefficient <= 0:
        raise ValueError("The product's molar mass and coefficient must be above 0.")
    return min(row.mmol / r.coefficient for row, r in zip(rows, reagents)) * coefficient * molar_mass


# ---------- Student's t (so scipy isn't needed) ----------
def _beta_fraction(a: float, b: float, x: float) -> float:
    """Continued fraction for the incomplete beta function (Lentz's method)."""
    tiny = 1e-300
    c, d = 1.0, 1 - (a + b) * x / (a + 1)
    d = 1 / (d if abs(d) > tiny else tiny)
    h = d
    for m in range(1, 500):
        for top in (m * (b - m) * x / ((a + 2 * m - 1) * (a + 2 * m)),
                    -(a + m) * (a + b + m) * x / ((a + 2 * m) * (a + 2 * m + 1))):
            d = 1 + top * d
            c = 1 + top / c
            d = 1 / (d if abs(d) > tiny else tiny)
            c = c if abs(c) > tiny else tiny
            h *= d * c
        if abs(d * c - 1) < 1e-14:
            break
    return h


def incomplete_beta(a: float, b: float, x: float) -> float:
    if x <= 0 or x >= 1:
        return float(x >= 1)
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x))
    if x < (a + 1) / (a + b + 2):
        return front * _beta_fraction(a, b, x) / a
    return 1 - front * _beta_fraction(b, a, 1 - x) / b


def t_two_sided(t: float, df: float) -> float:
    """Chance of a t at least this far from 0, either way."""
    return incomplete_beta(df / 2, 0.5, df / (df + t * t))


def t_critical(confidence: float, df: float) -> float:
    """Two-sided critical value: t_critical(0.95, 4) is 2.776."""
    if df <= 0 or not 0 < confidence < 1:
        raise ValueError("Not enough data points for that.")
    low, high, p = 0.0, 1.0, 1 - confidence
    while t_two_sided(high, df) > p:
        high *= 2
    for _ in range(200):
        mid = (low + high) / 2
        low, high = (mid, high) if t_two_sided(mid, df) > p else (low, mid)
    return (low + high) / 2


# ---------- statistics ----------
@dataclass(frozen=True)
class Summary:
    n: int
    mean: float
    sd: float
    rsd: float | None  # percent; None when the mean is 0
    sem: float
    half_width: float  # of the confidence interval


def summarize(values: list[float], confidence: float = 0.95) -> Summary:
    if len(values) < 2:
        raise ValueError("Give at least two values.")
    mean, sd = float(np.mean(values)), float(np.std(values, ddof=1))
    sem = sd / math.sqrt(len(values))
    return Summary(len(values), mean, sd, 100 * sd / abs(mean) if mean else None, sem,
                   t_critical(confidence, len(values) - 1) * sem)


# Dixon's r10, two-sided (Rorabacher, Anal. Chem. 1991, 63, 139)
Q_TABLE = {0.90: (0.941, 0.765, 0.642, 0.560, 0.507, 0.468, 0.437, 0.412),
           0.95: (0.970, 0.829, 0.710, 0.625, 0.568, 0.526, 0.493, 0.466),
           0.99: (0.994, 0.926, 0.821, 0.740, 0.680, 0.634, 0.598, 0.568)}


@dataclass(frozen=True)
class OutlierResult:
    suspect: float
    statistic: float
    critical: float

    @property
    def outlier(self) -> bool:
        return self.statistic > self.critical


def q_test(values: list[float], confidence: float = 0.95) -> OutlierResult:
    if not 3 <= len(values) <= 10:
        raise ValueError("The Q-test needs 3 to 10 values. Use Grubbs' test for more.")
    v = sorted(values)
    spread = v[-1] - v[0]
    if not spread:
        raise ValueError("All the values are the same.")
    low, high = (v[1] - v[0]) / spread, (v[-1] - v[-2]) / spread
    return OutlierResult(v[-1] if high >= low else v[0], max(low, high), Q_TABLE[confidence][len(v) - 3])


def grubbs_test(values: list[float], confidence: float = 0.95) -> OutlierResult:
    n = len(values)
    if n < 3:
        raise ValueError("Grubbs' test needs at least 3 values.")
    mean, sd = float(np.mean(values)), float(np.std(values, ddof=1))
    if sd <= 1e-14 * max(1.0, abs(mean)):
        raise ValueError("All the values are the same.")
    suspect = max(values, key=lambda x: abs(x - mean))
    t = t_critical(1 - (1 - confidence) / n, n - 2)
    return OutlierResult(suspect, abs(suspect - mean) / sd, (n - 1) / math.sqrt(n) * math.sqrt(t * t / (n - 2 + t * t)))


@dataclass(frozen=True)
class TTest:
    t: float
    df: float
    p: float
    difference: float


def _t_test(difference: float, error: float, df: float) -> TTest:
    if error <= 0:
        raise ValueError("The values don't vary, so there is no spread to test against.")
    t = difference / error
    return TTest(t, df, t_two_sided(t, df), difference)


def t_test_known(values: list[float], known: float) -> TTest:
    s = summarize(values)
    return _t_test(s.mean - known, s.sem, s.n - 1)


def t_test_paired(a: list[float], b: list[float]) -> TTest:
    if len(a) != len(b):
        raise ValueError("Paired data needs the same number of values in both sets.")
    return t_test_known([x - y for x, y in zip(a, b)], 0)


def t_test_welch(a: list[float], b: list[float]) -> TTest:
    """Two independent sets, without assuming equal spread."""
    x, y = summarize(a), summarize(b)
    va, vb = x.sem ** 2, y.sem ** 2
    if not va + vb:
        raise ValueError("The values don't vary, so there is no spread to test against.")
    df = (va + vb) ** 2 / (va ** 2 / (x.n - 1) + vb ** 2 / (y.n - 1))
    return _t_test(x.mean - y.mean, math.sqrt(va + vb), df)


# ---------- calibration ----------
@dataclass(frozen=True)
class Calibration:
    slope: float
    intercept: float
    se_slope: float
    se_intercept: float
    s_yx: float  # scatter of the points about the line
    r2: float
    n: int
    x_mean: float
    y_mean: float
    sxx: float
    x_low: float
    x_high: float
    residuals: tuple[float, ...] = field(repr=False, default=())

    def lod(self, blank_sd: float | None = None) -> float:
        return 3.3 * (self.s_yx if blank_sd is None else blank_sd) / abs(self.slope)

    def loq(self, blank_sd: float | None = None) -> float:
        return 10 * (self.s_yx if blank_sd is None else blank_sd) / abs(self.slope)


def _clean(x, y, least: int):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if x.shape != y.shape:
        raise ValueError("Every x needs a y.")
    good = np.isfinite(x) & np.isfinite(y)
    x, y = x[good], y[good]
    if len(x) < least:
        raise ValueError(f"That needs at least {least} points.")
    return x, y


def calibrate(x, y) -> Calibration:
    x, y = _clean(x, y, 3)
    n, x_mean, y_mean = len(x), x.mean(), y.mean()
    sxx = float(((x - x_mean) ** 2).sum())
    if sxx <= 1e-24 * max(1.0, float((x ** 2).sum())):
        raise ValueError("The standards all have the same concentration.")
    slope = float(((x - x_mean) * (y - y_mean)).sum() / sxx)
    intercept = float(y_mean - slope * x_mean)
    left = y - (slope * x + intercept)
    syy = float(((y - y_mean) ** 2).sum())
    if not syy or not slope:
        raise ValueError("The signal doesn't change with concentration.")
    s_yx = math.sqrt(float((left ** 2).sum()) / (n - 2))
    return Calibration(slope, intercept, s_yx / math.sqrt(sxx),
                       s_yx * math.sqrt(1 / n + x_mean ** 2 / sxx), s_yx, 1 - float((left ** 2).sum()) / syy, n,
                       float(x_mean), float(y_mean), sxx, float(x.min()), float(x.max()), tuple(map(float, left)))


@dataclass(frozen=True)
class Unknown:
    concentration: float  # with the dilution factor put back
    sd: float
    half_width: float  # confidence interval
    measured: float  # what the line gives, before the dilution factor
    in_range: bool


def read_unknown(line: Calibration, signals: list[float], dilution: float = 1, confidence: float = 0.95) -> Unknown:
    """Concentration from one or more replicate signals of the same sample."""
    if not signals:
        raise ValueError("Give at least one signal.")
    if dilution <= 0:
        raise ValueError("The dilution factor must be above 0.")
    y = float(np.mean(signals))
    x = (y - line.intercept) / line.slope
    sd = line.s_yx / abs(line.slope) * math.sqrt(
        1 / len(signals) + 1 / line.n + (y - line.y_mean) ** 2 / (line.slope ** 2 * line.sxx))
    slack = 1e-9 * (line.x_high - line.x_low)
    return Unknown(x * dilution, sd * dilution, t_critical(confidence, line.n - 2) * sd * dilution, x,
                   line.x_low - slack <= x <= line.x_high + slack)


# ---------- curve fits ----------
@dataclass(frozen=True)
class Fit:
    kind: str
    parameters: tuple[float, ...]
    r2: float
    equation: str

    def __call__(self, x):
        x, p = np.asarray(x, float), self.parameters
        with np.errstate(all="ignore"):
            return _MODELS[self.kind][0](x, p)


_MODELS = {  # kind: (curve, derivative for each parameter, how many parameters)
    "Linear": (lambda x, p: p[0] * x + p[1], None, 2),
    "Quadratic": (lambda x, p: p[0] * x ** 2 + p[1] * x + p[2], None, 3),
    "Exponential": (lambda x, p: p[0] * np.exp(p[1] * x),
                    lambda x, p: np.column_stack([np.exp(p[1] * x), p[0] * x * np.exp(p[1] * x)]), 2),
    "Power": (lambda x, p: p[0] * x ** p[1],
              lambda x, p: np.column_stack([x ** p[1], p[0] * x ** p[1] * np.log(x)]), 2),
}
FITS = tuple(_MODELS)


def _signed(value: float) -> str:
    return f"{'−' if value < 0 else '+'} {abs(value):.5g}"


def fit_curve(kind: str, x, y) -> Fit:
    """Least squares on y itself. R² is measured against the plotted points, not their logs."""
    curve, slopes, count = _MODELS[kind]
    x, y = _clean(x, y, count + 1)
    if len(set(x.tolist())) < count:
        raise ValueError("The x values don't vary enough for that fit.")
    if kind == "Power" and x.min() <= 0:
        raise ValueError("A power fit needs every x above 0.")
    if slopes is None:
        middle, width = x.mean(), x.std() or 1.0  # scaled, so large x values stay accurate
        scaled = np.polyfit((x - middle) / width, y, count - 1)
        p = np.poly1d(scaled)(np.poly1d([1 / width, -middle / width])).coeffs
        p = np.concatenate([np.zeros(count - len(p)), p])
    else:
        sign = 1 if y.mean() >= 0 else -1
        if (sign * y).min() <= 0:
            raise ValueError(f"{'An exponential' if kind == 'Exponential' else 'A power'} fit needs every y on the "
                             "same side of 0.")
        b, a = np.polyfit(x if kind == "Exponential" else np.log(x), np.log(sign * y), 1)
        p = _refine(curve, slopes, x, y, np.array([sign * math.exp(min(700, a)), b]))
    spread = float(((y - y.mean()) ** 2).sum())
    with np.errstate(all="ignore"):
        left = float(((y - curve(x, p)) ** 2).sum())
    if not math.isfinite(left):
        raise ValueError("That fit doesn't work for this data.")
    p = tuple(map(float, p))
    text = {"Linear": lambda: f"y = {p[0]:.5g}x {_signed(p[1])}",
            "Quadratic": lambda: f"y = {p[0]:.5g}x² {_signed(p[1])}x {_signed(p[2])}",
            "Exponential": lambda: f"y = {p[0]:.5g}·e^({p[1]:.5g}x)",
            "Power": lambda: f"y = {p[0]:.5g}·x^{p[1]:.5g}"}[kind]()
    return Fit(kind, p, 1 - left / spread if spread else math.nan, text)


def _refine(curve, slopes, x, y, p):
    """Levenberg–Marquardt from the log-line starting point."""
    damping = 1e-3
    with np.errstate(all="ignore"):
        cost = float(((y - curve(x, p)) ** 2).sum())
        for _ in range(200):
            j = slopes(x, p)
            normal = j.T @ j
            try:
                step = np.linalg.solve(normal + damping * np.diag(np.diag(normal)), j.T @ (y - curve(x, p)))
            except np.linalg.LinAlgError:
                break
            trial = float(((y - curve(x, p + step)) ** 2).sum())
            if math.isfinite(trial) and trial <= cost:
                done = cost - trial <= 1e-15 * cost
                p, cost, damping = p + step, trial, max(damping / 10, 1e-12)
                if done:
                    break
            else:
                damping *= 10
                if damping > 1e12:
                    break
    return p


# ---------- peaks and areas ----------
@dataclass(frozen=True)
class Peak:
    x: float
    y: float
    prominence: float
    width: float  # full width at half the prominence


def _lowest_before_higher(values: list[float]) -> list[float]:
    """For each value, the lowest one met going back until something higher. One pass, however long the data."""
    found, open_ = [], []
    for value in values:
        low = value
        while open_ and open_[-1][0] <= value:
            low = min(low, open_.pop()[1])
        open_.append((value, low))
        found.append(low)
    return found


def find_peaks(x, y, least: float = 0.05) -> list[Peak]:
    """Local maxima standing out by at least `least` of the whole height, left to right."""
    x, y = _clean(x, y, 3)
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    height = float(y.max() - y.min())
    if not height:
        return []
    values = y.tolist()
    left, right = _lowest_before_higher(values), _lowest_before_higher(values[::-1])[::-1]
    peaks, i, last = [], 1, len(y) - 1
    while i < last:
        end = i
        while end < last and y[end + 1] == y[i]:  # a flat top counts once
            end += 1
        if y[i] > y[i - 1] and end < last and y[end + 1] < y[i]:
            top = (i + end) // 2
            prominence = values[top] - max(left[top], right[top])
            if prominence >= least * height:
                level = float(y[top]) - prominence / 2

                def edge(step):
                    j = top
                    while 0 <= j + step < len(y) and y[j] > level:
                        j += step
                    if y[j] > level or j == top:
                        return float(x[j])
                    k = j - step
                    return float(x[k] + (x[j] - x[k]) * (y[k] - level) / (y[k] - y[j]))

                peaks.append(Peak(float(x[top]), float(y[top]), prominence, edge(1) - edge(-1)))
        i = end + 1
    return peaks


def area_under(x, y, low: float, high: float, baseline: bool = True) -> float:
    """Trapezium area between two x values, above a straight baseline joining the ends if asked."""
    x, y = _clean(x, y, 2)
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    low, high = max(min(low, high), float(x[0])), min(max(low, high), float(x[-1]))
    if low >= high:
        raise ValueError("That range has no data in it.")
    inside = (x > low) & (x < high)
    ends = np.interp([low, high], x, y)
    xs = np.concatenate([[low], x[inside], [high]])
    ys = np.concatenate([ends[:1], y[inside], ends[1:]])
    total = float(((ys[1:] + ys[:-1]) / 2 * np.diff(xs)).sum())
    return total - float(ends.sum()) / 2 * (high - low) if baseline else total


@dataclass(frozen=True)
class Integral:
    low: float
    high: float
    area: float
    base: tuple[float, float]  # height of the baseline at each limit


def integrate(x, y, low: float, high: float, baseline: str = "line") -> Integral:
    """Trapezium area between two limits. baseline: "line" joins the curve at the limits, "zero" is y = 0.

    Limits outside the data are moved to its ends. Area below the baseline counts as negative.
    """
    area = area_under(x, y, low, high, baseline == "line")
    x, y = _clean(x, y, 2)
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    low, high = max(min(low, high), float(x[0])), min(max(low, high), float(x[-1]))
    ends = tuple(map(float, np.interp([low, high], x, y))) if baseline == "line" else (0.0, 0.0)
    return Integral(low, high, area, ends)


def peak_limits(x, y, least: float = 0.05) -> list[tuple[float, float]]:
    """Where to start and stop each peak: the lowest point towards its neighbour, or where the tail runs out."""
    x, y = _clean(x, y, 3)
    order = np.argsort(x, kind="stable")
    x, y = x[order], y[order]
    peaks = find_peaks(x, y, least)
    tops = [int(np.flatnonzero(x == p.x)[np.argmax(y[x == p.x])]) for p in peaks]
    found = []
    for n, (peak, top) in enumerate(zip(peaks, tops)):
        first = tops[n - 1] if n else 0
        last = tops[n + 1] if n + 1 < len(tops) else len(x) - 1
        before, after = y[first:top + 1], y[top:last + 1]
        # nearest point to the peak that is as good as the lowest, so a long flat tail isn't swept in
        near = 0.002 * peak.prominence
        found.append([first + int(np.flatnonzero(before <= before.min() + near)[-1]),
                      top + int(np.flatnonzero(after <= after.min() + near)[0])])
    for n in range(len(found) - 1):
        if found[n + 1][0] - found[n][1] < 0.1 * (tops[n + 1] - tops[n]):  # touching peaks share the valley
            found[n][1] = found[n + 1][0] = tops[n] + int(np.argmin(y[tops[n]:tops[n + 1] + 1]))
    return [(float(x[a]), float(x[b])) for a, b in found if a < b]


@dataclass(frozen=True)
class Slope:
    low: float
    high: float  # the same as low for the slope at one point
    y_low: float
    y_high: float
    slope: float


def _one_y_each(x, y, least: int):
    """Sorted by x, with points that share an x averaged."""
    x, y = _clean(x, y, least)
    x, where = np.unique(x, return_inverse=True)
    if len(x) < least:
        raise ValueError(f"This needs at least {least} different x values.")
    return x, np.bincount(where, y) / np.bincount(where)


def _inside(x, *values):
    for value in values:
        if not x[0] <= value <= x[-1]:
            raise ValueError(f"{value:.6g} is outside the data, which runs from {x[0]:.6g} to {x[-1]:.6g}.")


def slope_at(x, y, at: float, points: int = 5) -> Slope:
    """dy/dx at one x, from a parabola fitted through the nearest `points` points.

    Three points follow every wiggle; more points smooth out noise but flatten sharp bends.
    """
    x, y = _one_y_each(x, y, 3)
    _inside(x, at)
    points = min(max(3, points), len(x))
    near = np.sort(np.argsort(np.abs(x - at), kind="stable")[:points])
    dx = x[near] - at
    size = float(np.abs(dx).max())
    middle = float(y[near].mean())  # taken off first, so a large offset costs no accuracy
    c = np.polyfit(dx / size, y[near] - middle, 2)
    here = float(np.interp(at, x, y))
    return Slope(float(at), float(at), here, here, float(c[1]) / size)


def slope_between(x, y, a: float, b: float) -> Slope:
    """Rise over run between two x values on the curve."""
    x, y = _one_y_each(x, y, 2)
    a, b = min(a, b), max(a, b)
    _inside(x, a, b)
    if a == b:
        raise ValueError("Those are the same point. Pick two different x values.")
    ya, yb = map(float, np.interp([a, b], x, y))
    return Slope(float(a), float(b), ya, yb, (yb - ya) / (b - a))


def doubles_back(x) -> bool:
    """True for a scan that goes out and returns over the same x, such as a cyclic voltammogram."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 10 or x.max() == x.min():
        return False
    steps = np.diff(x)
    steps = steps[steps != 0]
    turns = int((np.sign(steps[1:]) != np.sign(steps[:-1])).sum())
    back = min(steps[steps > 0].sum(), -steps[steps < 0].sum())
    return 0 < turns <= len(x) / 5 and back > 0.2 * (x.max() - x.min())


# ---------- extraction ----------
@dataclass(frozen=True)
class Extraction:
    answer: str
    left: float      # fraction left after all the portions
    left_one: float  # fraction left after one extraction with all the solvent
    steps: tuple[str, ...]
    table: tuple[tuple[str, ...], ...]


def extraction(k: float, water: float, solvent: float, portions: float, amount: float | None = None) -> Extraction:
    """Split `solvent` litres into equal portions and extract `water` litres with each. k = C(solvent) / C(water)."""
    for value, name in ((k, "K"), (water, "The volume of water"), (solvent, "The volume of solvent")):
        if not (math.isfinite(value) and value > 0):
            raise ValueError(f"{name} must be above zero.")
    if portions != portions or not 1 <= portions <= 50 or portions != int(portions):
        raise ValueError("The number of portions must be a whole number from 1 to 50.")
    if amount is not None and not (math.isfinite(amount) and amount > 0):
        raise ValueError("The starting amount must be above zero.")
    n, each = int(portions), solvent / int(portions)
    one, once = water / (water + k * solvent), water / (water + k * each)
    left = once ** n

    def ml(x):
        return f"{1000 * x:.4g} mL"

    def percent(x):
        return f"{100 * x:.3g} %" + (f" ({amount * x:.4g} g)" if amount is not None else "")

    steps = [f"Left, all at once = {1000 * water:.4g} ÷ ({1000 * water:.4g} + {k:.4g} × {1000 * solvent:.4g}) = {one:.4g}"]
    if n > 1:
        steps += [f"Left by each {ml(each)} = {1000 * water:.4g} ÷ ({1000 * water:.4g} + {k:.4g} × {1000 * each:.4g}) = {once:.4g}",
                  f"Left after {n} = ({once:.4g})^{n} = {left:.4g}"]
        steps.append(f"Several small extractions beat one large one. However many portions you use, {solvent * 1000:.4g} mL can't leave less than "
                     f"{100 * math.exp(-k * solvent / water):.3g} %.")
    answer = [f"One extraction with {ml(solvent)}: {percent(one)} left"]
    if n > 1:
        answer.append(f"{n} extractions with {ml(each)}: {percent(left)} left")
    answer.append(f"Extracted: {percent(1 - left)}")
    rows = [(str(i), f"{100 * once ** i:.3g}", f"{100 * (1 - once ** i):.3g}") for i in range(1, n + 1)]
    return Extraction("\n".join(answer), left, one, tuple(steps), (("After", "% left", "% extracted"), *rows))
