"""Kinetics: rate laws, half-lives, integrated rate laws, Arrhenius and enzyme kinetics."""
from __future__ import annotations

import math

from engines.common import R_J, _positive


# ---------- rate laws ----------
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


# ---------- Arrhenius ----------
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


# ---------- enzymes ----------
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
