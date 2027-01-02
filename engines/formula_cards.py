"""The fraction formula cards: what each one holds, how it rearranges, and how it is solved and written out.

FORMULAS is the registry. ksp_card() adds one card per salt to it while the app runs.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

from engines.common import (C_LIGHT, CONC, DENSITY, ENERGY, ENTROPY, FARADAY, GRAMS, H, LENGTH, LOG_SLOPE, MASS, PRES, R,
                            R_J, TEMP, TIME, VOL, work_line)
from engines.energetics import spontaneity
from engines.equilibria import molar_solubility
from engines.gases import VDW
from engines.phpka import KW, strong_ph
from engines.stoich import molar_mass, salt_ions


# ---------- building blocks ----------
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

# ---------- the cards ----------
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


# ---------- van der Waals card ----------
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


# ---------- solving and writing out ----------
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


# ---------- constants under a card ----------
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
