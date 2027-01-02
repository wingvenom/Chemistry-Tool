"""Equilibria: ICE tables, solubility (Ksp), Q against K, Kp and Kc.

Concentrations are in mol/L. Bad input raises ValueError with a message fit to show the user.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field

from engines.common import R, _n, _positive, work_line
from engines.stoich import balance_equation


# ---------- ICE table ----------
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


# ---------- solubility ----------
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


# ---------- Q, K and weak acids ----------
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


def reaction_direction(q: float, k: float) -> str:
    """"equilibrium" (within 1 %), "forward" or "reverse"."""
    _positive(Q=q, K=k)
    if math.isclose(q, k, rel_tol=0.01):
        return "equilibrium"
    return "forward" if q < k else "reverse"


def kp_from_kc(kc: float, dn: float, t: float) -> float:
    """Kp = Kc (RT)^Δn."""
    _positive(Kc=kc, T=t)
    return kc * (R * t) ** dn


def kc_from_kp(kp: float, dn: float, t: float) -> float:
    _positive(Kp=kp, T=t)
    return kp / (R * t) ** dn


def weak_ph(k: float, conc: float) -> float:
    """-log of the ion a weak acid (Ka) or base (Kb) releases. Ignores water."""
    _positive(K=k, concentration=conc)
    return -math.log10((-k + math.sqrt(k * k + 4 * k * conc)) / 2)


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


def ice_steps(eq: str, initial_text: str, k: float) -> tuple[list[str], tuple]:
    """(steps, table) of the working. initial_text is "H2=1, I2=1", in mol/L."""
    initial = {k.strip(): float(x) for k, x in
               (p.split("=") for p in initial_text.split(",") if p.strip())}
    rows = ice_table(eq, initial, k)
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
             f"Solving {_n(k)} = that expression gives x = {_n(x)} M",
             "Check: " + expression(lambda s: _n(rows[s][2])) + f" = {_n(k)}"]
    return steps, table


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
        steps = ice_steps(equation, given, constant)[0]
    except (ValueError, OverflowError, ZeroDivisionError) as exc:
        return IceResult(error=str(exc))
    nu = {c.species: c.sign * c.coefficient for c in columns}
    first = next(iter(rows))
    return IceResult({s: f"{c:+.5g}" for s, (_, c, _) in rows.items()},
                     {s: f"{e:.5g}" for s, (_, _, e) in rows.items()}, f"{constant:.5g}", tuple(steps),
                     ice_work(nu, start, constant, rows[first][1] / nu[first], rows))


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
