"""Calculator panel that takes the place of the 3D side. Maths lives in engines/calc_engine.py."""
import tkinter as tk
from tkinter import ttk

from engines import atoms
from engines import calc_engine as ce
from engines import nuclear
from engines import phases
from engines import redox
from engines.calc_engine import CONC, ENERGY, ENTROPY, LENGTH, MASS, PRES, TEMP, TIME, VOL
from ui.panels.widgets import Debounce, FractionEq, Segmented, hug
from ui.theme import (CARD, EDGE, ERROR, ERROR_BG, INK, MUTED, NOTE, PURPLE, UI_FONT, WHITE, apply_theme, font,
                      hairline)
from ui.widgets.flow import Choices, fit, tile


def F(key, label, kind="num", units=None, optional=False, choices=None, dropdown=False):
    """dropdown: show the units as a dropdown even on a panel that turns short lists into buttons."""
    return dict(key=key, label=label, kind=kind, units=units, optional=optional, choices=choices, dropdown=dropdown)


def Form(name, equation, fields, solve, example, targets=None):
    return dict(name=name, equation=equation, fields=fields, solve=solve,
                example=example, targets=targets)


def g(x):
    return f"{x:.5g}"


def pairs(text):
    out = {}
    for part in filter(str.strip, text.split(",")):
        name, sep, value = part.partition("=")
        if not sep:
            raise ValueError("Write amounts like: H2=4, O2=16")
        out[name.strip()] = float(value)
    return out


def rows(text):
    out = []
    for part in filter(str.strip, text.split(";")):
        left, sep, right = part.partition(":")
        if not sep:
            raise ValueError("Write each experiment as inputs:result, separated by ;")
        out.append(([float(x) for x in left.split(",")], float(right)))
    return out


def amounts(v):
    return {"grams" if v["amounts_unit"] == "g" else "moles": pairs(v["amounts"])}


# ---------- solvers ----------
def empirical(v):
    r = ce.empirical_formula(pairs(v["data"]), percent=v["basis"] == "mass %",
                             molar_mass_hint=v["mm"])
    extra = f"\nMolecular formula: {r.molecular_formula}" if r.molecular_formula else ""
    return f"Empirical formula: {r.formula} ({g(r.mass)} g/mol){extra}"


def net_ionic(v):
    r = ce.net_ionic_equation(v["eq"])
    return f"Balanced: {r.balanced}\nComplete ionic: {r.complete_ionic}\nNet ionic: {r.net_ionic}"


def stoich(v):
    result = ce.stoichiometry(v["eq"], v["known"].strip(), v["amount"], v["amount_unit"])
    return "\n".join(f"{s}: {g(a.moles)} mol = {g(a.grams)} g" for s, a in result.items())


def yields(v):
    r = ce.limiting_reagent(v["eq"], **amounts(v))
    lines = [r.balanced, "Limiting reagent: " + ", ".join(r.limiting)]
    lines += [f"Theoretical yield {s}: {g(a.grams)} g ({g(a.moles)} mol)" for s, a in r.products.items()]
    lines += [f"Left over {s}: {g(a.grams)} g" for s, a in r.leftover.items()]
    if v["actual"] is not None:
        name = v["product"].strip() or (next(iter(r.products)) if len(r.products) == 1 else "")
        if name not in r.products:
            raise ValueError("Type which product the actual yield is for.")
        theory = r.products[name]
        theory = theory.grams if v["actual_unit"] == "g" else theory.moles
        lines.insert(0, f"Percent yield of {name}: {g(ce.percent_yield(v['actual'], theory))} %")
    return "\n".join(lines)


def mass(v):
    text = v["substance"].strip()
    mm = ce.molar_mass(**{"formula" if v["type"] == "Formula" else "smiles": text})
    out = f"Molar mass: {g(mm)} g/mol"
    if v["amount"] is not None:
        if v["amount_unit"] == "g":
            out += f"\n{g(v['amount'])} g = {g(ce.grams_to_moles(v['amount'], mm))} mol"
        else:
            out += f"\n{g(v['amount'])} mol = {g(ce.moles_to_grams(v['amount'], mm))} g"
    return out


def concentration(unit_name, size):
    def solve(v):
        target = v["_target"]
        value = ce.solve_power({"c": v["c"], "n": v["n"], size: v[size]}, {"c": 1, size: 1, "n": -1})
        per = "L" if size == "v" else "kg"
        if target == "c":
            return f"{unit_name} = {g(value)} mol per {per}"
        if target == "n":
            return f"n = {g(value)} mol"
        return f"{'Volume' if size == 'v' else 'Solvent mass'} = {g(value)} {per}"
    return solve


def dilution(v):
    r = ce.solve_dilution(v["c1"], v["v1"], v["c2"], v["v2"])
    t = v["_target"]
    if t.startswith("c"):
        return f"{t.upper()} = {g(r[t])} M"
    return f"{t.upper()} = {g(r[t])} L = {g(r[t] * 1000)} mL"


def prep(v):
    return f"Weigh {g(ce.mass_for_solution(v['c'], v['v'], v['mm'], v['purity'] or 1))} g"


def buffer(v):
    b = ce.buffer_prep(v["ph"], v["pka"], v["c"], v["v"], v["mma"], v["mmb"])
    return (f"[base]/[acid] = {g(b.base_to_acid)}\nAcid: {g(b.acid.grams)} g ({g(b.acid.moles)} mol)\n"
            f"Base: {g(b.base.grams)} g ({g(b.base.moles)} mol)\n{b.warning}")


def serial(v):
    steps = ce.serial_dilution(v["c"], v["factor"], v["steps"], v["v"])
    return "\n".join(f"Tube {s.tube}: {g(s.concentration)} M = {g(s.transfer * 1000)} mL transfer + "
                     f"{g(s.diluent * 1000)} mL diluent" for s in steps)


def beer(v):
    r = ce.beer_lambert(v["a"], v["e"], v["l"], v["c"])
    key, name, unit = {"a": ("A", "A", ""), "e": ("epsilon", "ε", "L/(mol·cm)"),
                       "l": ("path", "l", "cm"), "c": ("c", "c", "M")}[v["_target"]]
    return f"{name} = {g(r[key])} {unit}"


def ice(v):
    table = ce.ice_table(v["eq"], pairs(v["initial"]), v["k"])
    return "\n".join(f"{s}:  I {g(i)} M   C {g(c)} M   E {g(e)} M" for s, (i, c, e) in table.items())


def solubility(v):
    cation, m, anion, n = ce.salt_ions(v["salt"])
    common = v["common"] or 0
    s = ce.molar_solubility(v["ksp"], m, n, common if v["ion"] == "cation" else 0,
                            common if v["ion"] == "anion" else 0)
    mm = ce.molar_mass(formula=v["salt"])
    return (f"Ions: {m} {cation} + {n} {anion}\nMolar solubility: {g(s)} M\n"
            f"Solubility: {g(ce.moles_to_grams(s, mm))} g/L")


def ksp(v):
    cation, m, anion, n = ce.salt_ions(v["salt"])
    s = v["s"]
    if v["s_unit"] == "g/L":
        s = ce.grams_to_moles(s, ce.molar_mass(formula=v["salt"]))
    return f"Ions: {m} {cation} + {n} {anion}\nKsp = {g(ce.ksp_from_solubility(s, m, n))}"


def gibbs_hs(v):
    r = ce.gibbs(v["t"], dh=v["dh"], ds=v["ds"])
    return f"ΔG° = {g(r['dG_standard'])} kJ/mol\nK = {g(r['K'])}"


def gibbs_k(v):
    if v["_target"] == "dg":
        return f"ΔG° = {g(ce.gibbs(v['t'], k=v['k'])['dG_standard'])} kJ/mol"
    return f"K = {g(ce.gibbs(v['t'], dg_standard=v['dg'])['K'])}"


def gibbs_q(v):
    return f"ΔG = {g(ce.gibbs(v['t'], dg_standard=v['dg'], q=v['q'])['dG'])} kJ/mol"


def boil_freeze(key, word):
    def solve(v):
        args = {"kb" if key == "boiling_rise" else "kf": v["kc"]} if v["kc"] else {}
        return f"{word} by {g(ce.colligative(v['m'], v['i'] or 1, **args)[key])} °C"
    return solve


def gas(v):
    r = ce.ideal_gas(v["p"], v["v"], v["n"], v["t"])
    t = v["_target"]
    return f"{t.upper() if t != 'n' else 'n'} = {g(r[t])} " + {"p": "atm", "v": "L", "n": "mol", "t": "K"}[t]


def rate(v):
    t = v["_target"]
    result = ce.rate_solve(t, v["m"], v["n"], v["rate"], v["k"], v["a"], v["b"])
    order = v["m"] + v["n"]
    unit = {"rate": "M/s", "a": "M", "b": "M", "k": f"M^{g(1 - order)}·s^-1"}[t]
    return f"{ {'rate': 'rate', 'k': 'k', 'a': '[A]', 'b': '[B]'}[t]} = {g(result)} {unit}\nOverall order: {g(order)}"


def orders(v):
    found, k = ce.rate_law(rows(v["data"]))
    return (f"Orders: {', '.join(map(g, found))}   Overall: {g(sum(found))}\n"
            f"k = {g(k)} M^{g(1 - sum(found))}·s^-1")


def arr_exp(v):
    t = v["_target"]
    result = ce.arrhenius_solve(t, v["k"], v["a"], v["ea"], v["t"])
    name, unit = {"k": ("k", "(units of A)"), "a": ("A", "(units of k)"),
                  "ea": ("Ea", "kJ/mol"), "t": ("T", "K")}[t]
    return f"{name} = {g(result)} {unit}"


def arr_line(v):
    ea, a, slope = ce.arrhenius_fit([(x[0], k) for x, k in rows(v["data"])])
    return f"slope = -Ea/R = {g(slope)} K\nEa = {g(ea)} kJ/mol\nA = {g(a)} (units of k)"


def arr_two(v):
    t = v["_target"]
    if t in ("k2", "t2", "ea"):
        r = ce.arrhenius(v["k1"], v["t1"], v["k2"], v["t2"], v["ea"])
        value = r[{"k2": "k2", "t2": "T2", "ea": "Ea"}[t]]
    else:  # the same equation with the two points swapped
        r = ce.arrhenius(v["k2"], v["t2"], v["k1"], v["t1"], v["ea"])
        value = r["k2" if t == "k1" else "T2"]
    name, unit = {"k1": ("k1", "(units of k2)"), "k2": ("k2", "(units of k1)"), "t1": ("T1", "K"),
                  "t2": ("T2", "K"), "ea": ("Ea", "kJ/mol")}[t]
    return f"{name} = {g(value)} {unit}"


def half(order):
    def solve(v):
        r = ce.kinetics(order, v["k"], v["a0"], v["time"])
        out = f"Half-life = {g(r['half_life'])} s"
        return out + (f"\n[A] at time t = {g(r['concentration'])} M" if "concentration" in r else "")
    return solve


def polarity(v):
    delta, kind, ionic = ce.bond_polarity(v["e1"].strip(), v["e2"].strip())
    return f"ΔEN = {delta:.2f}: {kind}\nAbout {ionic:.0f} % ionic character"


EQ = F("eq", "Equation", "eq")
AMOUNTS = F("amounts", "Reactant amounts", "text", ["g", "mol"])
SALT = F("salt", "Salt formula", "text")
T = F("t", "Temperature", units=TEMP)
def order_fields(k_unit):
    return [F("k", f"k, {k_unit}"), F("a0", "Initial [A]", units=CONC),
            F("time", "Time (optional)", units=TIME, optional=True)]
H2O = {"eq": ("H2 + O2", "H2O")}


def P(name, equation, spec, example, constant=1.0):
    """Form for a product-of-powers equation. spec rows: (key, label, units, power, output unit)."""
    def solve(v):
        t = v["_target"]
        value = ce.solve_power({k: v[k] for k, *_ in spec}, {r[0]: r[3] for r in spec}, constant)
        label, unit = next((r[1], r[4]) for r in spec if r[0] == t)
        return f"{label.split(',')[0]} = {g(value)} {unit}"
    return Form(name, equation, [F(r[0], r[1], units=r[2]) for r in spec], solve, example,
                [r[0] for r in spec])


def integrated(order, equation, k_unit):
    def solve(v):
        t = v["_target"]
        value = ce.integrated_rate(order, v["a0"], v["at"], v["k"], v["t"])
        name, unit = {"at": ("[A]t", "M"), "a0": ("[A]₀", "M"), "k": ("k", k_unit), "t": ("t", "s")}[t]
        return f"{name} = {g(value)} {unit}"
    return Form(["Zero order", "First order", "Second order"][order], equation,
                [F("a0", "[A]₀", units=CONC), F("at", "[A] at time t", units=CONC),
                 F("k", f"k, {k_unit}"), F("t", "Time", units=TIME)], solve,
                {"a0": "1", "k": "0.05", "t": "10"}, ["at", "a0", "k", "t"])


def partial(v):
    result = ce.partial_pressures(pairs(v["moles"]), v["p"])
    return "\n".join(f"P({gas}) = {g(p)} atm  (X = {g(x)})" for gas, (x, p) in result.items())


def vdw(v):
    value = ce.van_der_waals(v["gas"], v["n"], v["t"], v["p"], v["v"])
    return f"P = {g(value)} atm" if v["_target"] == "p" else f"V = {g(value)} L"


def two_point(first, second, energy, names):
    """van 't Hoff and Clausius-Clapeyron share the two-temperature Arrhenius maths."""
    def solve(v):
        t = v["_target"]
        r = ce.arrhenius(v[first], v["t1"], v[second], v["t2"], v[energy])
        key, name, unit = {second: ("k2", names[0], names[1]), "t2": ("T2", "T2", "K"),
                           energy: ("Ea", names[2], "kJ/mol")}[t]
        return f"{name} = {g(r[key])} {unit}"
    return solve


def dg_cell(v):
    if v["_target"] == "dg":
        return f"ΔG° = {g(ce.dg_from_potential(v['n'], v['e']))} kJ/mol"
    return f"E° = {g(ce.potential_from_dg(v['n'], v['dg']))} V"


def e_and_k(v):
    if v["_target"] == "e":
        return f"E° = {g(ce.potential_from_k(v['n'], v['k'], v['t']))} V"
    return f"K = {g(ce.k_from_potential(v['n'], v['e'], v['t']))} (no units)"


def kp_kc(v):
    if v["_target"] == "kp":
        return f"Kp = {g(ce.kp_from_kc(v['kc'], v['dn'], v['t']))}"
    return f"Kc = {g(ce.kc_from_kp(v['kp'], v['dn'], v['t']))}"


def verdict(q, k):
    words = {"equilibrium": "is at equilibrium", "forward": "shifts right (toward products)",
             "reverse": "shifts left (toward reactants)"}
    return f"Q = {g(q)}\nReaction {words[ce.reaction_direction(q, k)]}"


def q_vs_k(v):
    return verdict(ce.reaction_quotient(v["eq"], pairs(v["conc"])), v["k"])


def delta_h(v):
    if v["_target"] == "dh":
        return f"ΔH = {g(ce.enthalpy_change(v['du'], v['dn'], v['t']))} kJ"
    return f"ΔU = {g(ce.internal_energy_from_enthalpy(v['dh'], v['dn'], v['t']))} kJ"


def menten(v):
    t = v["_target"]
    value = ce.michaelis(v["v"], v["vmax"], v["km"], v["s"])
    name, unit = {"v": ("v", "M/s"), "vmax": ("Vmax", "M/s"), "km": ("Km", "M"), "s": ("[S]", "M")}[t]
    return f"{name} = {g(value)} {unit}"


def lineweaver(v):
    vmax, km, slope, cut = ce.lineweaver_burk([(x[0], y) for x, y in rows(v["data"])])
    return f"Vmax = {g(vmax)} M/s\nKm = {g(km)} M\nslope = {g(slope)} s\nintercept = {g(cut)} s/M"


def conc_cell(v):
    e = ce.concentration_cell(v["high"], v["low"], v["n"], v["t"])
    return f"E cell = {g(e)} V\nThe dilute half-cell is the anode."


def oxidation(v):
    return "\n".join(row.text for row in redox.oxidation_numbers(v["formula"]))


def redox_reaction(v):
    r = redox.analyze(v["eq"], redox.MEDIA[v["medium"]])
    if not r.redox:
        return f"Not a redox reaction: no element changes its oxidation number\nBalanced: {r.balanced}"
    lines = [f"Balanced: {r.balanced}", "Oxidized: " + "; ".join(c.text for c in r.oxidized),
             "Reduced: " + "; ".join(c.text for c in r.reduced),
             "Oxidizing agent: " + ", ".join(r.oxidizing_agents), "Reducing agent: " + ", ".join(r.reducing_agents),
             f"Electrons transferred: {r.electrons}"]
    if r.oxidation and r.reduction:
        lines += [f"Oxidation half: {r.oxidation.text}", f"Reduction half: {r.reduction.text}"]
    if r.e_cell:
        lines.append(f"E°cell = {r.e_cell[0]} − ({r.e_cell[1]}) = {r.e_cell[2]} V")
    return "\n".join(lines)


def table_cell(v):
    c = redox.cell(redox.find(v["a"]), redox.find(v["b"]))
    return cell_text(c)


def cell_text(c):
    return (f"E°cell = {c.e_cell} V\nOverall: {c.overall}\nCathode: {c.cathode.couple}\nAnode: {c.anode.couple}\n"
            f"Electrons transferred: n = {c.n}\nElectron flow: {c.flow}")


def reaction_heat(form):
    def solve(v):
        found = ce.thermo_result(form, v)
        if getattr(found, "missing", ()):
            raise ValueError("Still needed: " + "; ".join(found.missing))
        return found.answer
    return solve


def in_water(calc, form):
    return lambda v: ce.aqueous_result(calc, form, v).answer


def in_atoms(calc, form):
    return lambda v: ce.atom_result(calc, form, v)[0]


def composition(v):
    rows = ce.percent_composition(v["formula"])
    sample = v["sample"]
    return "\n".join(f"{el}: {p:.2f} %" + (f" = {g(sample * p / 100)} g" if sample is not None else "") for el, _, _, p in rows)


def excess(v):
    ee, major = ce.enantiomeric_excess(v["obs"], v["pure"])
    which = "racemic, or no excess" if not ee else "the same enantiomer as the reference" if ee > 0 else "the reference's mirror image"
    return f"{g(abs(ee))} % ee\nRatio {g(major)}:{g(100 - major)}\nIn excess: {which}" if ee else f"0 % ee\nRatio 50:50\n{which.capitalize()}"


def heating_curve(v):
    return phases.heating(v["m"], round(v["t1"] - 273.15, 9), round(v["t2"] - 273.15, 9)).answer


def phase_diagram(v):
    here = (v["t1"], v["p1"])
    lines = [phases.phase_at(v["substance"], *here).text]
    if v["t2"] is not None:
        there = (v["t2"], v["p2"] if v["p2"] is not None else v["p1"])
        lines += [phases.phase_at(v["substance"], *there).text,
                  phases.journey(v["substance"], here, there, lambda t, p: f"{g(t)} K, {g(p)} atm")[0]]
    return "\n".join(lines)


TT = F("t", "Temperature", units=TEMP)
OWN = F("values", "Your own values (optional)", "text", optional=True)
HALVES = [p.text for p in redox.POTENTIALS]
CURRENT = ("i", "Current", {"A": (1, 0), "mA": (1e-3, 0)}, 1, "A")
DURATION = ("t", "Time", TIME, 1, "s")


CALCULATORS = {
    "Equations": {
        "Equation balancer": [Form("Balance", "atoms and charge are conserved", [EQ],
                                   lambda v: ce.balance_equation(v["eq"]).text, H2O)],
        "Empirical formula": [Form("From composition", "moles = mass ÷ atomic mass → simplest ratio", [
            F("data", "Elements", "text"), F("basis", "Values are", "choice", choices=["mass %", "grams"]),
            F("mm", "Molar mass, g/mol (optional)", optional=True)], empirical,
            {"data": "C=40, H=6.7, O=53.3", "mm": "180.16"})],
        "Percent composition": [Form("Percent composition", "mass % = 100 × atoms × atomic mass ÷ molar mass", [
            F("formula", "Formula", "text"), F("sample", "Sample mass, g (optional)", optional=True)], composition,
            {"formula": "H2O"})],
        "Net ionic equation": [Form("Net ionic", "cancel the spectator ions", [EQ], net_ionic,
                                    {"eq": ("AgNO3 + NaCl", "AgCl + NaNO3")})],
    },
    "Stoichiometry": {
        "Mole ratios": [Form("Mole ratios", "n(B) = n(A) × coefficient B ÷ coefficient A",
                             [EQ, F("known", "Known substance", "text"),
                              F("amount", "Its amount", units=["g", "mol"])], stoich,
                             {**H2O, "known": "O2", "amount": "32"})],
        "Limiting reagent and yield": [
            Form("From a reaction", "% yield = actual ÷ theoretical × 100",
                 [EQ, AMOUNTS, F("actual", "Actual yield (optional)", units=["g", "mol"], optional=True),
                  F("product", "Product (if several)", "text", optional=True)], yields,
                 {**H2O, "amounts": "H2=4, O2=16", "actual": "15"}),
            Form("From two yields", "% yield = actual ÷ theoretical × 100",
                 [F("actual", "Actual yield, g"), F("theory", "Theoretical yield, g")],
                 lambda v: f"Percent yield: {g(ce.percent_yield(v['actual'], v['theory']))} %",
                 {"actual": "15.0", "theory": "18.0"})],
        "Molar mass and moles": [Form("Molar mass", "n = mass ÷ M", [
            F("type", "Input type", "choice", choices=["Formula", "SMILES"]),
            F("substance", "Substance", "text"),
            F("amount", "Amount (optional)", units=["g", "mol"], optional=True)], mass,
            {"substance": "H2O", "amount": "36"})],
    },
    "Solutions": {
        "Molarity and molality": [
            Form("Molarity", "M = n ÷ V", [F("c", "Molarity", units=CONC), F("n", "Moles of solute, mol"),
                 F("v", "Solution volume", units=VOL)], concentration("M", "v"),
                 {"n": "0.500", "v": "2.00"}, ["c", "n", "v"]),
            Form("Molality", "m = n ÷ kg of solvent", [F("c", "Molality, mol/kg"),
                 F("n", "Moles of solute, mol"), F("kg", "Solvent mass", units=MASS)],
                 concentration("m", "kg"), {"n": "0.500", "kg": "1.00"}, ["c", "n", "kg"])],
        "Dilution": [Form("Dilution", "C1·V1 = C2·V2", [F("c1", "C1", units=CONC), F("v1", "V1", units=VOL),
                     F("c2", "C2", units=CONC), F("v2", "V2", units=VOL)], dilution,
                     {"c1": "12.0", "c2": "1.00", "v2": "0.500"}, ["v1", "c1", "c2", "v2"])],
        "Solution prep": [Form("Weigh a solid", "mass = M × V × molar mass ÷ purity", [
            F("c", "Molarity", units=CONC), F("v", "Volume", units=VOL), F("mm", "Molar mass, g/mol"),
            F("purity", "Purity, 0–1 (optional)", optional=True)], prep,
            {"c": "0.500", "v": "0.250", "mm": "58.44"})],
        "Buffer prep": [Form("Weigh both forms", "pH = pKa + log([A⁻]/[HA])", [
            F("ph", "Target pH"), F("pka", "pKa"), F("c", "Total concentration", units=CONC),
            F("v", "Volume", units=VOL), F("mma", "Acid molar mass, g/mol"),
            F("mmb", "Base molar mass, g/mol")], buffer,
            {"ph": "5", "pka": "4.76", "c": "0.1", "v": "1", "mma": "60.05", "mmb": "82.03"})],
        "Serial dilution": [Form("Serial dilution", "Cₙ = C₀ ÷ factorⁿ", [
            F("c", "Stock concentration", units=CONC), F("factor", "Dilution factor"),
            F("steps", "Number of tubes"), F("v", "Volume per tube", units=VOL)], serial,
            {"c": "1", "factor": "10", "steps": "3", "v": ("10", "mL")})],
    },
    "Gases": {
        "Ideal gas": [Form("Ideal gas", "P·V = n·R·T", [F("p", "Pressure", units=PRES),
            F("v", "Volume", units=VOL), F("n", "Moles, mol"), T], gas,
            {"p": "1.00", "n": "1.00", "t": "273.15"}, ["v", "p", "n", "t"])],
        "Combined gas law": [P("Combined", "P1·V1 ÷ T1 = P2·V2 ÷ T2", [
            ("p2", "P2", PRES, -1, "atm"), ("p1", "P1", PRES, 1, "atm"), ("v1", "V1", VOL, 1, "L"),
            ("t1", "T1", TEMP, -1, "K"), ("v2", "V2", VOL, -1, "L"), ("t2", "T2", TEMP, 1, "K")],
            {"p1": "1.00", "v1": "2.00", "t1": "298", "v2": "1.00", "t2": "348"})],
        "Partial pressure": [Form("Dalton", "P(i) = X(i)·P total", [F("moles", "Moles (N2=3, ...)", "text"),
            F("p", "Total pressure", units=PRES)], partial, {"moles": "N2=3, O2=1", "p": "2"})],
        "Graham's law": [P("Effusion", "rate1 ÷ rate2 = √(M2 ÷ M1)", [
            ("r1", "rate1", None, 1, "(units of rate2)"), ("r2", "rate2", None, -1, "(units of rate1)"),
            ("m1", "M1, g/mol", None, 0.5, "g/mol"), ("m2", "M2, g/mol", None, -0.5, "g/mol")],
            {"r2": "1", "m1": "2.016", "m2": "32"})],
        "Gas density and molar mass": [P("Density", "M = d·R·T ÷ P", [
            ("M", "M, g/mol", None, 1, "g/mol"), ("d", "Density, g/L", None, -1, "g/L"),
            ("T", "T", TEMP, -1, "K"), ("p", "P", PRES, 1, "atm")],
            {"d": "1.964", "T": "273.15", "p": "1.00"}, ce.R)],
        "Real gas (van der Waals)": [Form("van der Waals", "(P + a·n²/V²)(V − n·b) = n·R·T", [
            F("gas", "Gas", "choice", choices=list(ce.VDW)), F("p", "Pressure", units=PRES),
            F("v", "Volume", units=VOL), F("n", "Moles, mol"), TT], vdw,
            {"gas": "CO2", "v": "1", "n": "1", "t": "300"}, ["p", "v"])],
    },
    "Equilibria": {
        "ICE table": [Form("ICE", "K = [products]ⁿ ÷ [reactants]ᵐ", [EQ,
            F("initial", "Initial, M", "text"), F("k", "K (no units)")], ice,
            {"eq": ("H2(g) + I2(g)", "HI(g)"), "initial": "H2=1, I2=1", "k": "49"})],
        "Solubility (Ksp)": [
            Form("Find solubility", "Ksp = [cation]ᵐ[anion]ⁿ", [SALT, F("ksp", "Ksp (no units)"),
                 F("ion", "Common ion", "choice", choices=["none", "cation", "anion"]),
                 F("common", "Common ion, M (optional)", optional=True)], solubility,
                 {"salt": "CaF2", "ksp": "3.9e-11"}),
            Form("Find Ksp", "Ksp = [cation]ᵐ[anion]ⁿ", [SALT,
                 F("s", "Solubility", units=["M", "g/L"])], ksp, {"salt": "CaF2", "s": "2.1e-4"})],
        "Solubility and pH": [
            Form("Hydroxide", "s = Ksp ÷ [OH⁻]ⁿ", [F("salt", "Hydroxide", "text"), F("ksp", "Ksp (no units)"),
                 F("ph", "pH it is held at")], in_water("Solubility and pH", "Hydroxide"),
                 {"salt": "Mg(OH)2", "ksp": "5.6e-12", "ph": "9"}),
            Form("Salt of a weak acid", "Ksp = [cation]ᵐ(fraction not holding H⁺ × [anion])ⁿ", [SALT, F("ksp", "Ksp (no units)"),
                 F("ph", "pH it is held at"), F("pkas", "pKa values (optional)", "text", optional=True)],
                 in_water("Solubility and pH", "Salt of a weak acid"), {"salt": "CaF2", "ksp": "3.9e-11", "ph": "2"})],
        "Complex ion solubility": [Form("Complex ion", "K = Ksp·Kf", [SALT, F("ksp", "Ksp (no units)"),
            F("ligand", "Ligand", "text"), F("c", "Ligand added", units=CONC), F("kf", "Kf (optional)", optional=True),
            F("p", "Ligands per ion (optional)", optional=True)], in_water("Complex ion solubility", "Complex ion"),
            {"salt": "AgCl", "ksp": "1.8e-10", "ligand": "NH3", "c": "1.0", "kf": "1.7e7", "p": "2"})],
        "Kp and Kc": [Form("Kp/Kc", "Kp = Kc·(RT)^Δn", [F("kp", "Kp"), F("kc", "Kc"),
            F("dn", "Δn (moles of gas)"), TT], kp_kc, {"kc": "0.5", "dn": "-2", "t": "500"}, ["kp", "kc"])],
        "Q vs K": [Form("From concentrations", "compare Q with K", [EQ, F("conc", "Concentrations, M", "text"),
            F("k", "K")], q_vs_k, {"eq": ("H2(g) + I2(g)", "HI(g)"), "conc": "H2=1, I2=1, HI=2", "k": "49"}),
            Form("Enter Q", "compare Q with K", [F("q", "Q (no units)"), F("k", "K (no units)")],
                 lambda v: verdict(v["q"], v["k"]), {"q": "4", "k": "49"})],
        "van 't Hoff": [Form("van 't Hoff", "ln(K2/K1) = (ΔH/R)(1/T1 − 1/T2)", [F("k1", "K1"),
            F("t1", "T1", units=TEMP), F("k2", "K2"), F("t2", "T2", units=TEMP), F("dh", "ΔH", units=ENERGY)],
            two_point("k1", "k2", "dh", ("K2", "", "ΔH")),
            {"k1": "10", "t1": "300", "t2": "350", "dh": "-40"}, ["k2", "dh", "t2"])],
    },
    "Thermodynamics": {
        "Gibbs free energy": [
            Form("ΔH and ΔS", "ΔG° = ΔH° − TΔS°", [T, F("dh", "ΔH°", units=ENERGY),
                 F("ds", "ΔS°", units=ENTROPY)], gibbs_hs,
                 {"t": "298", "dh": "-92.2", "ds": "-198.7"}),
            Form("Equilibrium constant", "ΔG° = −RT ln K", [T, F("dg", "ΔG°", units=ENERGY),
                 F("k", "K (no units)")], gibbs_k, {"t": "298", "k": "1000"}, ["dg", "k"]),
            Form("Non-standard", "ΔG = ΔG° + RT ln Q", [T, F("dg", "ΔG°", units=ENERGY),
                 F("q", "Q (no units)")], gibbs_q, {"t": "298", "dg": "-33", "q": "10"})],
        "Colligative properties": [
            Form("Boiling point", "ΔTb = i·Kb·m", [F("m", "Molality, mol/kg"),
                 F("i", "van 't Hoff i (optional, 1)", optional=True),
                 F("kc", "Kb (optional, water 0.512)", optional=True)],
                 boil_freeze("boiling_rise", "Boiling point rises"), {"m": "1.00", "i": "2"}),
            Form("Freezing point", "ΔTf = i·Kf·m", [F("m", "Molality, mol/kg"),
                 F("i", "van 't Hoff i (optional, 1)", optional=True),
                 F("kc", "Kf (optional, water 1.86)", optional=True)],
                 boil_freeze("freezing_drop", "Freezing point drops"), {"m": "1.00", "i": "2"}),
            Form("Osmotic pressure", "Π = i·M·R·T", [F("c", "Molarity", units=CONC), T,
                 F("i", "van 't Hoff i (optional, 1)", optional=True)],
                 lambda v: f"Π = {g(ce.osmotic_pressure(v['c'], v['t'], v['i'] or 1))} atm",
                 {"c": "0.100", "t": "298", "i": "2"}),
            Form("Vapor pressure", "P = X(solvent)·P°", [F("p0", "Pure solvent P°", units=PRES),
                 F("a", "Solvent, mol"), F("b", "Solute, mol")],
                 lambda v: f"P = {g(ce.vapor_pressure(v['p0'], v['a'], v['b']))} atm",
                 {"p0": ("23.8", "mmHg"), "a": "55.5", "b": "1"})],
        "Clausius-Clapeyron": [Form("Two point", "ln(P2/P1) = (ΔHvap/R)(1/T1 − 1/T2)", [
            F("p1", "P1", units=PRES), F("t1", "T1", units=TEMP), F("p2", "P2", units=PRES),
            F("t2", "T2", units=TEMP), F("dh", "ΔHvap", units=ENERGY)],
            two_point("p1", "p2", "dh", ("P2", "atm", "ΔHvap")),
            {"p1": "1", "t1": "373.15", "t2": "363.15", "dh": "40.7"}, ["p2", "dh", "t2"])],
        "Calorimetry": [P("q = mcΔT", "q = m·c·ΔT", [
            ("q", "q, J", None, 1, "J"), ("m", "Mass, g", None, -1, "g"),
            ("c", "c, J/(g·°C)", None, -1, "J/(g·°C)"), ("dt", "ΔT = Tf − Ti, °C", None, -1, "°C")],
            {"m": "100.0", "c": "4.184", "dt": "5.000"})],
        "Enthalpy of reaction": [
            Form("Heats of formation", "ΔH° = Σ n·ΔH°f(products) − Σ n·ΔH°f(reactants)", [
                 EQ, F("quantity", "Find", "choice", choices=["ΔH°", "ΔS°", "ΔG°"]), OWN], reaction_heat("Heats of formation"),
                 {"eq": ("CH4(g) + 2 O2(g)", "CO2(g) + 2 H2O(l)")}),
            Form("Bond energies", "ΔH ≈ Σ(bonds broken) − Σ(bonds formed)", [
                 F("broken", "Bonds broken", "text"), F("formed", "Bonds formed", "text"), OWN], reaction_heat("Bond energies"),
                 {"broken": "4 C-H + 2 O=O", "formed": "2 C=O + 4 O-H"}),
            Form("Hess's law", "ΔH(target) = Σ multiplier × ΔH(reaction)", [
                 F("given", "Reactions and their ΔH, kJ", "text"), EQ], reaction_heat("Hess's law"),
                 {"given": "C + O2 -> CO2: -393.5; H2 + 1/2 O2 -> H2O(l): -285.8; CH4 + 2 O2 -> CO2 + 2 H2O(l): -890.3",
                  "eq": ("C + 2 H2", "CH4")})],
        "Heating curve": [Form("Heating curve", "q = m·c·ΔT on the slopes      q = m·ΔH on the flat parts", [
            F("m", "Mass of water, g"), F("t1", "From", units=TEMP), F("t2", "To", units=TEMP)], heating_curve,
            {"m": "10.0", "t1": ("-10", "°C"), "t2": ("110", "°C")})],
        "Phase diagram": [Form("Phase diagram", "temperature and pressure decide the phase", [
            F("substance", "Substance", "choice", choices=list(phases.SUBSTANCES)), F("t1", "Temperature A", units=TEMP),
            F("p1", "Pressure A", units=PRES), F("t2", "Temperature B (optional)", units=TEMP, optional=True),
            F("p2", "Pressure B (optional)", units=PRES, optional=True)], phase_diagram,
            {"substance": "Water", "t1": ("-10", "°C"), "p1": "1", "t2": ("110", "°C"), "p2": "1"})],
        "ΔH and ΔU": [
            Form("ΔH = ΔU + ΔnRT", "ΔH = ΔU + Δn(gas)·R·T", [F("dh", "ΔH, kJ"), F("du", "ΔU, kJ"),
                 F("dn", "Δn gas, mol"), TT], delta_h, {"du": "-100", "dn": "1", "t": "298"}, ["dh", "du"]),
            Form("First law", "ΔU = q + w", [F("q", "q (heat in), kJ"), F("w", "w (work on system), kJ")],
                 lambda v: f"ΔU = {g(ce.first_law(v['q'], v['w']))} kJ", {"q": "50", "w": "-20"})],
    },
    "Electrochemistry": {
        "Oxidation numbers": [Form("Oxidation numbers", "Σ atoms × oxidation number = charge", [
            F("formula", "Formula or ion", "text")], oxidation, {"formula": "Cr2O7^2-"})],
        "Redox reactions": [Form("Redox", "electrons lost = electrons gained", [
            EQ, F("medium", "Balance", "choice", choices=list(redox.MEDIA))], redox_reaction,
            {"eq": ("MnO4^- + Fe^2+", "Mn^2+ + Fe^3+"), "medium": "In acid"})],
        "Cell potential": [Form("From the table", "E°cell = E°(cathode) − E°(anode)", [
            F("a", "Half-reaction 1", "choice", choices=HALVES), F("b", "Half-reaction 2", "choice", choices=HALVES)],
            table_cell, {"a": "Cu^2+ + 2 e- -> Cu", "b": "Zn^2+ + 2 e- -> Zn"})],
        "Nernst": [Form("Nernst", "E = E° − (RT/nF) ln Q", [F("e0", "E°, V"), F("n", "Electrons n"),
            F("q", "Q (no units)"), T], lambda v: f"E = {g(ce.nernst(v['e0'], v['n'], v['q'], v['t']))} V",
            {"e0": "1.10", "n": "2", "q": "10", "t": "298.15"}),
            Form("25 °C shortcut", "E = E° − (0.05916/n)·log Q",
            [F("e0", "E°, V"), F("n", "Electrons n"), F("q", "Q")],
            lambda v: f"E = {g(ce.nernst_25(v['e0'], v['n'], v['q']))} V",
            {"e0": "1.10", "n": "2", "q": "10"})],
        "ΔG° and E°": [Form("ΔG = −nFE", "ΔG° = −n·F·E°", [F("dg", "ΔG°, kJ/mol"), F("n", "Electrons n"),
            F("e", "E°, V")], dg_cell, {"n": "2", "e": "1.10"}, ["dg", "e"])],
        "E° and K": [Form("E and K", "E° = (RT/nF)·ln K", [F("e", "E°, V"), F("n", "Electrons n"),
            F("k", "K"), TT], e_and_k, {"n": "2", "k": "1e10", "t": "298.15"}, ["e", "k"])],
        "Concentration cell": [Form("Concentration cell", "E = (RT/nF)·ln(high ÷ low)", [
            F("high", "Concentrated side", units=CONC), F("low", "Dilute side", units=CONC),
            F("n", "Electrons n"), TT], conc_cell, {"high": "1", "low": "0.01", "n": "2", "t": "298.15"})],
        "Electrolysis": [
            P("Mass", "m = I·t·M ÷ (n·F)", [("m", "Mass", ce.GRAMS, -1, "g"), CURRENT, DURATION,
              ("mm", "Molar mass, g/mol", None, 1, "g/mol"), ("n", "Electrons per ion", None, -1, "")],
              {"i": "2.00", "t": "3600", "mm": "63.546", "n": "2"}, ce.FARADAY),
            P("Moles", "mol = I·t ÷ (n·F)", [("mol", "Moles, mol", None, -1, "mol"), CURRENT, DURATION,
              ("n", "Electrons per ion", None, -1, "")], {"i": "2.00", "t": "3600", "n": "2"}, ce.FARADAY),
            P("Gas volume", "V = I·t·R·T ÷ (n·F·P)", [("v", "Gas volume", VOL, -1, "L"), CURRENT, DURATION,
              ("tk", "Temperature", TEMP, 1, "K"), ("n", "Electrons per molecule", None, -1, ""),
              ("p", "Pressure", PRES, -1, "atm")],
              {"i": "2.00", "t": "3600", "tk": "298.15", "n": "2", "p": "1.00"}, ce.FARADAY / ce.R)],
    },
    "Kinetics": {
        "Rate law": [
            Form("Use the rate law", "rate = k[A]ᵐ[B]ⁿ", [F("rate", "Rate, M/s"), F("k", "k (units depend on order)"),
                 F("a", "[A]", units=CONC), F("b", "[B]", units=CONC), F("m", "Order m (of A)"),
                 F("n", "Order n (of B)")], rate,
                 {"k": "2", "a": "0.1", "b": "0.2", "m": "2", "n": "1"}, ["rate", "k", "a", "b"]),
            Form("Orders from experiments", "data: [A],[B]:rate ; next experiment",
                 [F("data", "Experiments (M, M/s)", "text")], orders,
                 {"data": "0.1,0.1:0.002; 0.2,0.1:0.008; 0.1,0.2:0.004"})],
        "Arrhenius": [
            Form("Exponential", "k = A·e^(−Ea/RT)", [F("k", "k (same units as A)"), F("a", "A (same units as k)"),
                 F("ea", "Ea", units=ENERGY), T], arr_exp,
                 {"a": "1e13", "ea": "75", "t": "300"}, ["k", "a", "ea", "t"]),
            Form("Linearized", "ln k = −(Ea/R)(1/T) + ln A", [F("k", "k"), F("a", "A"),
                 F("ea", "Ea", units=ENERGY), T], arr_exp, {"a": "1e13", "ea": "75", "t": "300"},
                 ["k", "a", "ea", "t"]),
            Form("Fit from data", "ln k = −(Ea/R)(1/T) + ln A", [F("data", "T (K):k ; ...", "text")],
                 arr_line, {"data": "300:0.001; 310:0.002; 320:0.0039"}),
            Form("Two temperatures", "ln(k2/k1) = (Ea/R)(1/T1 − 1/T2)", [F("k1", "k1 (same units as k2)"),
                 F("t1", "T1", units=TEMP), F("k2", "k2 (same units as k1)"), F("t2", "T2", units=TEMP),
                 F("ea", "Ea", units=ENERGY)], arr_two,
                 {"k1": "0.001", "t1": "300", "k2": "0.002", "t2": "310"},
                 ["ea", "k2", "t2", "k1", "t1"])],
        "Half-life": [
            Form("First order", "t½ = ln 2 ÷ k      [A] = [A]₀·e^(−kt)", order_fields("s⁻¹"), half(1),
                 {"k": "0.0500", "a0": "1.00", "time": "30"}),
            Form("Zero order", "t½ = [A]₀ ÷ 2k      [A] = [A]₀ − kt", order_fields("M/s"), half(0),
                 {"k": "0.0500", "a0": "1.00"}),
            Form("Second order", "t½ = 1 ÷ k[A]₀      1/[A] = 1/[A]₀ + kt", order_fields("M⁻¹·s⁻¹"), half(2),
                 {"k": "0.0500", "a0": "1.00"})],
        "Integrated rate law": [integrated(1, "ln[A]t = ln[A]₀ − kt", "s⁻¹"),
                                    integrated(0, "[A]t = [A]₀ − kt", "M/s"),
                                    integrated(2, "1/[A]t = 1/[A]₀ + kt", "M⁻¹·s⁻¹")],
        "Enzyme kinetics": [
            Form("Michaelis-Menten", "v = Vmax[S] ÷ (Km + [S])", [F("v", "v, M/s"), F("vmax", "Vmax, M/s"),
                 F("km", "Km", units=CONC), F("s", "[S]", units=CONC)], menten,
                 {"vmax": "10", "km": "2", "s": "2"}, ["v", "vmax", "km", "s"]),
            Form("Lineweaver-Burk", "1/v = (Km/Vmax)(1/[S]) + 1/Vmax", [F("data", "[S]:v ; ...", "text")],
                 lineweaver, {"data": "1:3.33; 2:5; 4:6.67"})],
    },
    "Bonds": {
        "Degrees of unsaturation": [Form("DoU", "(2C + 2 + N − H − X) ÷ 2",
            [F("f", "Molecular formula", "text")],
            lambda v: f"Degrees of unsaturation: {g(ce.degree_of_unsaturation(v['f']))}", {"f": "C6H6"})],
        "Bond polarity": [Form("Polarity", "ΔEN = |EN(1) − EN(2)|",
            [F("e1", "Element 1", "text"), F("e2", "Element 2", "text")], polarity,
            {"e1": "H", "e2": "Cl"})],
        "Dipole (rough estimate)": [Form("Dipole", "μ = Σ charge × position", [F("s", "SMILES", "text")],
            lambda v: f"About {ce.dipole_estimate(v['s'].strip()):.1f} D (comparison only)", {"s": "O"})],
    },
    "Atoms and nuclei": {
        "Nuclear decay": [
            Form("Decay equation", "parent → daughter + what is given off", [
                 F("nuclide", "Nuclide", "text"), F("mode", "Decay", "choice", choices=list(nuclear.DECAYS))],
                 in_atoms("Nuclear decay", "Decay equation"), {"nuclide": "U-238", "mode": "Alpha (α)"}),
            Form("Decay over time", "N = N₀ × (1/2)^(t/t½)", [
                 F("nuclide", "Nuclide", "text", optional=True), F("half", "Half-life (optional)", units=nuclear.DECAY_TIME, optional=True),
                 F("start", "Starting amount"), F("left", "Amount left"), F("time", "Time passed", units=nuclear.DECAY_TIME)],
                 in_atoms("Nuclear decay", "Decay over time"),
                 {"nuclide": "C-14", "start": "100", "time": ("11400", "years")}, ["left", "time", "start", "half"])],
        "Nuclear binding energy": [Form("Mass defect", "E = Δm × c²", [F("nuclide", "Nuclide", "text")],
                                        in_atoms("Nuclear binding energy", "Mass defect"), {"nuclide": "He-4"})],
        "Hydrogen spectrum": [Form("Energy levels", "E = −13.6 eV ÷ n²", [
            F("start", "Electron starts at n"), F("end", "Electron ends at n")],
            in_atoms("Hydrogen spectrum", "Energy levels"), {"start": "3", "end": "2"})],
    },
    "Light": {
        "Photon energy": [
            P("E = hν", "E = h·ν", [("e", "E, J", None, 1, "J"), ("f", "ν, Hz", None, -1, "Hz")],
              {"f": "5.00e14"}, ce.H),
            P("E = hc/λ", "E = h·c ÷ λ", [("e", "E, J", None, 1, "J"), ("w", "λ", LENGTH, 1, "m")],
              {"w": "532"}, ce.H * ce.C_LIGHT),
            P("c = λν", "c = λ·ν", [("w", "λ", LENGTH, 1, "m"), ("f", "ν, Hz", None, 1, "Hz")],
              {"f": "5.00e14"}, ce.C_LIGHT)],
        "Photoelectric effect": [Form("Photoelectric effect", "KE(max) = hν − φ", [
            F("light", "Wavelength or frequency", units=list(atoms.LIGHT_UNITS)), F("work", "Work function φ", units=atoms.WORK_UNITS)],
            in_atoms("Photoelectric effect", "Photoelectric effect"), {"light": "400", "work": "2.28"})],
        "Optical rotation": [
            P("Specific rotation", "[α] = α ÷ (l·c)", [("sr", "[α], °", None, 1, "°"), ("obs", "Observed α, °", None, -1, "°"),
              ("l", "Path length", {"dm": (1, 0), "cm": (0.1, 0)}, 1, "dm"),
              ("c", "Concentration", {"g/mL": (1, 0), "g/100 mL": (0.01, 0), "g/L": (1e-3, 0), "mg/mL": (1e-3, 0)}, 1, "g/mL")],
              {"obs": "0.676", "l": "1.00", "c": "0.100"}),
            Form("Enantiomeric excess", "% ee = 100 × [α] of the sample ÷ [α] of the pure one", [
                 F("obs", "[α] of the sample, °"), F("pure", "[α] of the pure enantiomer, °")], excess,
                 {"obs": "6.76", "pure": "13.52"})],
        "Beer-Lambert": [Form("Beer-Lambert", "A = ε·l·c", [F("a", "Absorbance A"),
            F("e", "ε, L/(mol·cm)"), F("l", "Path length, cm"), F("c", "Concentration", units=CONC)],
            beer, {"a": "0.500", "e": "125", "l": "1.00"}, ["c", "a", "e", "l"])],
    },
}


def parse(form, raw, target=None):
    """Text inputs to base-unit values. Returns (values, {bad key: why})."""
    values, bad = {"_target": target}, {}
    for f in form["fields"]:
        key = f["key"]
        if key == target:
            values[key] = None
            continue
        text, unit = raw.get(key, ("", ""))
        missing = not all(s.strip() for s in text) if f["kind"] == "eq" else not text.strip()
        if f["kind"] == "eq":
            values[key] = f"{text[0]} -> {text[1]}"
        elif f["kind"] == "num" and not missing:
            try:
                scale, offset = f["units"][unit] if isinstance(f["units"], dict) else (1, 0)
                values[key] = float(text) * scale + offset
            except ValueError:
                bad[key] = "is not a number"
        else:
            values[key] = None if f["kind"] == "num" else text
        if missing and not f["optional"]:
            bad[key] = "is missing"
        values[key + "_unit"] = unit
    return values, bad


def run(form, raw, target=None):
    """raw: {key: (text, unit)}. Returns (answer or None, {bad key: why})."""
    values, bad = parse(form, raw, target)
    return (None, bad) if bad else (form["solve"](values), bad)


def givens(form, raw, values):
    """One line per input, showing any unit conversion."""
    lines = []
    for f in form["fields"]:
        text, unit = raw.get(f["key"], ("", ""))
        if f["key"] == values["_target"] or not any(text):
            continue
        shown = " → ".join(text) if f["kind"] == "eq" else f"{text} {unit}".strip()
        if isinstance(f["units"], dict) and unit != next(iter(f["units"])):
            shown += f" = {g(values[f['key']])} {next(iter(f['units']))}"
        lines.append(f"{f['label']}: {shown}")
    return tuple(lines)


def solve_with_work(calc, form, raw, target=None):
    """Returns (ce.CalcResult or None, {bad key: why})."""
    values, bad = parse(form, raw, target)
    if bad:
        return None, bad
    answer = form["solve"](values)
    return ce.explain(calc, form["name"], values, answer, givens(form, raw, values)), bad


def example_raw(form):
    raw = {}
    for f in form["fields"]:
        value = form["example"].get(f["key"])
        unit = next(iter(f["units"]), "") if f["units"] else ""
        if f["kind"] == "choice":
            value = value or f["choices"][0]
        if f["kind"] == "num" and isinstance(value, tuple):
            value, unit = value
        raw[f["key"]] = (value or ("", "") if f["kind"] == "eq" else value or "", unit)
    return raw


def example_text(form):
    raw = example_raw(form)
    target = form["targets"][0] if form["targets"] else None
    given = []
    for f in form["fields"]:
        text, unit = raw[f["key"]]
        if f["key"] != target and any(text):
            shown = " → ".join(text) if f["kind"] == "eq" else f"{text} {unit}".strip()
            given.append(f"{f['label']}: {shown}")
    answer, _ = run(form, raw, target)
    return "Example   " + "  ·  ".join(given) + "\nGives   " + "  |  ".join(filter(None, answer.split("\n")))


# a form's name for a box -> the card's, where they differ
CARD_KEYS = {"kc": "k", "high": "hi", "low": "lo", "actual": "a", "theory": "th", "M": "mm", "T": "t", "rate": "r",
             "vmax": "vm"}
# cards whose boxes don't match the plain form, or need something more
CARD_EXAMPLES = {"vdw": {"v": "1.00", "n": "1.00", "t": "300", "a": "3.658", "b": "0.04286"},
                 "ph": {"pk": "4.76", "a": "0.200", "b": "0.100"}, "poh": {"pk": "4.76", "a": "0.200", "b": "0.100"}}


def card_example(formula, form):
    """The form's example as ({slot key: (text, unit)}, slot key to solve for)."""
    slots = {s["key"]: s for s in ce.FORMULAS[formula]["slots"]}

    def named(key):
        return key if key in slots else CARD_KEYS.get(key, key)

    raw = {}
    for key, value in CARD_EXAMPLES.get(formula, form["example"]).items():
        if named(key) in slots:
            text, unit = value if isinstance(value, tuple) else (value, next(iter(slots[named(key)]["units"])))
            raw[named(key)] = (text, unit)
    can = ce.targets(formula)
    free = [named(t) for t in form["targets"] or can if named(t) in can and named(t) not in raw]
    return raw, free[0]


BG, OK, BAD, BAD_BG = WHITE, EDGE, ERROR, ERROR_BG


# (calculator, form) -> fraction card. Anything not listed keeps its list of boxes.
CARDS = {("Solution prep", "Weigh a solid"): "solution_prep", ("Dilution", "Dilution"): "dilution",
         ("Beer-Lambert", "Beer-Lambert"): "beer_lambert", ("Molarity and molality", "Molarity"): "molarity",
         ("Molarity and molality", "Molality"): "molality",
         ("Limiting reagent and yield", "From two yields"): "percent_yield",
         ("Ideal gas", "Ideal gas"): "ideal_gas", ("Combined gas law", "Combined"): "combined_gas",
         ("Graham's law", "Effusion"): "graham", ("Gas density and molar mass", "Density"): "density",
         ("Kp and Kc", "Kp/Kc"): "kp_kc", ("van 't Hoff", "van 't Hoff"): "vant_hoff",
         ("Clausius-Clapeyron", "Two point"): "clausius", ("Calorimetry", "q = mcΔT"): "calorimetry",
         ("ΔH and ΔU", "ΔH = ΔU + ΔnRT"): "delta_h", ("ΔH and ΔU", "First law"): "first_law",
         ("Gibbs free energy", "ΔH and ΔS"): "gibbs_hs",
         ("Gibbs free energy", "Equilibrium constant"): "gibbs_k",
         ("Gibbs free energy", "Non-standard"): "gibbs_q",
         ("Colligative properties", "Boiling point"): "boiling",
         ("Colligative properties", "Freezing point"): "freezing",
         ("Colligative properties", "Osmotic pressure"): "osmotic",
         ("Colligative properties", "Vapor pressure"): "vapor",
         ("Nernst", "Nernst"): "nernst", ("Nernst", "25 °C shortcut"): "nernst_25",
         ("ΔG° and E°", "ΔG = −nFE"): "dg_cell", ("E° and K", "E and K"): "e_and_k",
         ("Concentration cell", "Concentration cell"): "conc_cell",
         ("Electrolysis", "Mass"): "faraday_mass", ("Electrolysis", "Moles"): "faraday_moles",
         ("Electrolysis", "Gas volume"): "faraday_gas",
         ("Rate law", "Use the rate law"): "rate", ("Real gas (van der Waals)", "van der Waals"): "vdw",
         ("Arrhenius", "Exponential"): "arrhenius", ("Arrhenius", "Linearized"): "arrhenius_line",
         ("Arrhenius", "Two temperatures"): "arrhenius_two",
         ("Half-life", "First order"): "half_first", ("Half-life", "Zero order"): "half_zero",
         ("Half-life", "Second order"): "half_second",
         ("Integrated rate law", "Zero order"): "zero_order",
         ("Integrated rate law", "First order"): "first_order",
         ("Integrated rate law", "Second order"): "second_order",
         ("Enzyme kinetics", "Michaelis-Menten"): "michaelis",
         ("Photon energy", "E = hν"): "planck", ("Photon energy", "E = hc/λ"): "photon",
         ("Photon energy", "c = λν"): "wave",
         ("Optical rotation", "Specific rotation"): "rotation",
         ("Henderson-Hasselbalch", "pH (acid buffer)"): "ph",
         ("Henderson-Hasselbalch", "pOH (base buffer)"): "poh",
         ("Solubility (Ksp)", "Find solubility"): "ksp", ("Solubility (Ksp)", "Find Ksp"): "ksp"}


# calculators with their own widget: (calculator, form) -> kind
TABLES = {("ICE table", "ICE"): "ice", ("Cell potential", "From the table"): "cell",
          ("Enthalpy of reaction", "Heats of formation"): "FormationCard",
          ("Enthalpy of reaction", "Bond energies"): "BondCard", ("Enthalpy of reaction", "Hess's law"): "HessCard",
          ("Heating curve", "Heating curve"): "HeatingCard", ("Phase diagram", "Phase diagram"): "PhaseCard",
          ("Salt solution", "pH"): "SaltCard",
          ("Nuclear decay", "Decay equation"): "DecayCard", ("Nuclear decay", "Decay over time"): "DecayTimeCard",
          ("Nuclear binding energy", "Mass defect"): "BindingCard", ("Hydrogen spectrum", "Energy levels"): "HydrogenCard",
          ("Photoelectric effect", "Photoelectric effect"): "PhotoelectricCard"}


def work_lines(steps):
    """Group plain step lines under headings and stack any "a ÷ b"."""
    headings = {"Given": "Given", "Substitute": "Substitute", "Result": "Answer", "Conclusion": "Conclusion"}
    lines, current = [], None
    for step in steps:
        tag, sep, rest = step.partition(": ")
        heading = headings.get(tag) if sep else None
        text = rest if heading else step
        heading = heading or "Working"
        if heading != current:
            current = heading
            lines.append(("head", heading))
        parts = text.split(" = ")
        if len(text) < 70 and any(" ÷ " in p for p in parts) and all(p.count(" ÷ ") < 2 for p in parts):
            tokens = []
            for i, part in enumerate(parts):
                top, divided, bottom = part.partition(" ÷ ")
                tokens += ["="] if i else []
                tokens += ["[", top, "|", bottom, "]"] if divided else [part]
            lines.append(("eq", tokens))
        else:
            lines.append(("text", text))
    return lines


class ChemCalculatorsPanel(tk.Frame):
    title, catalog, cards = "Chemistry calculators", CALCULATORS, CARDS
    chooser = Choices  # how short lists of choices are shown
    pills = None  # the calculator buttons, made on first use
    unit_buttons = 0  # show this many units or fewer as buttons instead of a dropdown
    widgets = {}  # (calculator, form) -> a card class taking (parent, panel), for panels that bring their own

    def __init__(self, parent, open_acid_base=None):
        """open_acid_base: optional callback that shows the pH and titration panel."""
        super().__init__(parent, bg=BG, width=100, height=100)
        apply_theme(self)
        self.grid_propagate(False)
        self.columnconfigure(0, weight=1)
        self.rowconfigure(1, weight=1)
        heading = tk.Frame(self, bg=BG)
        heading.grid(row=0, column=0, columnspan=2, sticky="ew")
        tk.Label(heading, text=self.title, bg=BG, fg=INK, anchor="w", padx=14,
                 pady=8, font=font(13, "bold")).pack(fill=tk.X)
        hairline(heading).pack(fill=tk.X)
        # everything below the title scrolls, so nothing is cut off in a short window
        view = tk.Canvas(self, bg=BG, highlightthickness=0, width=50, height=50)
        bar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=view.yview)
        view.config(yscrollcommand=bar.set)
        view.grid(row=1, column=0, sticky="nsew")
        bar.grid(row=1, column=1, sticky="ns")
        body = tk.Frame(view, bg=BG, padx=14, pady=8)
        window = view.create_window(0, 0, window=body, anchor="nw")
        body.columnconfigure(0, weight=1)
        body.bind("<Configure>", lambda _e: view.config(scrollregion=view.bbox("all")))

        view.bind("<Configure>", lambda e: view.itemconfig(window, width=e.width))
        wheel = lambda e: view.yview_scroll(-1 if e.num == 4 or e.delta > 0 else 1, "units")
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.bind("<Enter>", lambda _e, s=seq: self.bind_all(s, wheel), add="+")
            self.bind("<Leave>", lambda _e, s=seq: self.unbind_all(s), add="+")

        top = tk.Frame(body, bg=BG)
        top.grid(sticky="ew")

        def box(parent, values, command, **grid):
            combo = ttk.Combobox(parent, values=values, state="readonly", font=UI_FONT, width=14)
            combo.grid(sticky="ew", padx=1, pady=3, **grid)
            combo.bind("<<ComboboxSelected>>", lambda _e: command())
            return combo

        self.category, self.tabs = tk.StringVar(), {}
        names = tk.Frame(top, bg=BG)
        names.grid(row=0, column=0, columnspan=3, sticky="ew")
        for i, name in enumerate(self.catalog):
            tab = ttk.Radiobutton(names, text=name, value=name, variable=self.category, takefocus=False,
                                  command=self.show_category, style="Tab.Toolbutton")
            tab.grid(row=i, sticky="ew")
            self.tabs[name] = tab
        tile(names, 3)
        top.columnconfigure((0, 1, 2), weight=1, uniform="tab")
        self.choice = box(top, [], self.show_calculator, row=len(self.tabs), column=0, columnspan=3)
        self.link = None
        if open_acid_base:
            self.link = ttk.Button(top, text="pH, buffers and titration →", command=open_acid_base,
                                   takefocus=False)
            self.link.grid(row=len(self.tabs) + 1, column=0, columnspan=3, sticky="e")
        self.equation = FractionEq(body, bg=CARD, fg=PURPLE)
        self.equation.grid(sticky="ew", pady=6)
        self.constant = hug(tk.Label(body, bg=BG, fg=MUTED))
        self.constant.grid(sticky="ew")
        picks = tk.Frame(body, bg=BG)
        picks.grid(sticky="ew")
        picks.columnconfigure(1, weight=1)
        self.form_label = tk.Label(picks, text="Equation", bg=BG, fg=MUTED)
        self.form_label.grid(row=0, column=0)
        self.form_box = self.chooser(picks, command=self.show_form)
        self.form_box.grid(row=0, column=1, sticky="ew", padx=4)
        self.target_label = tk.Label(picks, text="Solve for", bg=BG, fg=MUTED)
        self.target_label.grid(row=1, column=0)
        self.target_box = box(picks, [], self.show_fields, row=1, column=1)
        self.example = hug(tk.Label(body, bg=NOTE, fg=MUTED, justify=tk.LEFT, anchor="w", padx=12, pady=8))
        self.example.grid(sticky="ew", pady=6)
        self.example_button = ttk.Button(body, text="Load example", command=self.load_example, takefocus=False)
        self.example_button.grid(sticky="e", pady=(0, 6))
        self.form = tk.Frame(body, bg=BG)
        self.form.grid(sticky="ew")
        self.form.columnconfigure(1, weight=1)
        summary = tk.Frame(body, bg=CARD, highlightthickness=1, highlightbackground=EDGE)
        summary.grid(sticky="ew", pady=(8, 4))
        summary.columnconfigure(0, weight=1)
        self.answer = hug(tk.Label(summary, bg=CARD, fg=PURPLE, font=font(12, "bold"),
                                   justify=tk.LEFT, anchor="w", padx=12, pady=8))
        self.answer.grid(row=0, column=0, sticky="ew")
        ttk.Button(summary, text="Copy", command=self.copy_answer, style="Small.TButton",
                   takefocus=False).grid(row=0, column=1, sticky="ne", padx=8, pady=8)
        self.table = ttk.Treeview(body, show="headings", height=3)
        self.table.grid(sticky="ew", pady=4)
        work = tk.Frame(body, bg=BG)
        work.grid(sticky="ew")
        work.columnconfigure(0, weight=1)
        self.output = tk.Text(work, height=8, width=20, wrap=tk.WORD, font=UI_FONT, bg=CARD,
                              relief=tk.FLAT, padx=12, pady=8, highlightthickness=1,
                              highlightbackground=EDGE, highlightcolor=EDGE, state=tk.DISABLED)
        self.output.grid(row=0, column=0, sticky="ew")
        scroll = ttk.Scrollbar(work, orient=tk.VERTICAL, command=self.output.yview)
        scroll.grid(row=0, column=1, sticky="ns")
        self.output.config(yscrollcommand=scroll.set)
        self.output.bind("<Button-1>", lambda _e: self.output.focus_set())  # so text can be copied
        self.body, self.card, self.hidden = body, None, []
        self.live = Debounce(self, lambda: self.calculate(strict=False))
        self.touched = set()
        self.plain = work  # plain text box, used for errors
        from ui.widgets.fraction_card import Work
        self.work = Work(body)
        self.work.grid(sticky="ew")
        self.category.set(next(iter(self.catalog)))
        self.show_category()

    def show_category(self):
        if self.pills is None:  # every calculator of the group as a button, in place of the dropdown
            self.pills = Choices(self.choice.master, command=self.pick)
            self.pills.grid(row=len(self.tabs), column=0, columnspan=3, sticky="ew", pady=(4, 2))
            self.choice.grid_remove()
        self.pills.set_values(self.catalog[self.category.get()])
        if self.link:
            wanted = self.category.get() == "Equilibria"
            self.link.grid() if wanted else self.link.grid_remove()
        names = list(self.catalog[self.category.get()])
        self.choice.config(values=names, height=len(names))
        self.choice.current(0)
        self.show_calculator()

    def show_card(self):
        """Swap the plain inputs for a fraction card when this calculator has one."""
        if self.card:
            self.card.destroy()
            self.card = None
        for widget in self.hidden:
            widget.grid()
        self.hidden = []
        formula = self.cards.get((self.choice.get(), self.current["name"]))
        kind = TABLES.get((self.choice.get(), self.current["name"]))
        own = self.widgets.get((self.choice.get(), self.current["name"]))
        if not formula and not kind and not own:
            return
        from ui.widgets.fraction_card import FractionCard, SolubilityCard
        from ui.widgets.ice_table import IceTable
        self.hidden = self.body.grid_slaves()[:]
        top = min(self.hidden, key=lambda w: int(w.grid_info()["row"]))
        self.hidden.remove(top)  # the category tabs and dropdown stay
        if len(self.forms) > 1 and formula != "ksp":  # so does the equation selector, without "solve for"
            self.hidden.remove(self.form_box.master)
            self.target_label.grid_remove()
            self.target_box.grid_remove()
        for widget in (self.example, self.example_button):  # every card has an example
            self.hidden.remove(widget)
        for widget in self.hidden:
            widget.grid_remove()
        if own:
            self.card = own(self.body, self)
        elif kind == "ice":
            self.card = IceTable(self.body)
        elif kind == "cell":
            from ui.widgets.cell_card import CellCard
            self.card = CellCard(self.body, cell_text, work_lines, self.open_nernst)
        elif kind == "SaltCard":
            from ui.widgets.salt_card import SaltCard
            self.card = SaltCard(self.body, work_lines)
        elif kind in ("DecayCard", "DecayTimeCard", "BindingCard", "HydrogenCard", "PhotoelectricCard"):
            from ui.widgets import atom_cards
            self.card = getattr(atom_cards, kind)(self.body, work_lines)
        elif kind in ("HeatingCard", "PhaseCard"):
            from ui.widgets import phase_cards
            self.card = getattr(phase_cards, kind)(self.body, work_lines)
        elif kind:
            from ui.widgets import thermo_cards
            self.card = getattr(thermo_cards, kind)(self.body, work_lines)
        elif formula == "ksp":
            self.card = SolubilityCard(self.body)
            self.card.set_target("ksp" if self.current["name"] == "Find Ksp" else "s")
        else:
            self.card = FractionCard(self.body, formula)
        self.card.grid(row=20, sticky="ew", pady=6)
        self.example.config(text=self.card_words())

    def card_words(self):
        """The example as this card shows it: its own names for the boxes, and its own rounding."""
        if hasattr(self.card, "example_words"):
            given, found = self.card.example_words()
        elif hasattr(self.card, "slots"):
            given, found = ce.example_words(self.card.formula, *card_example(self.card.formula, self.current))
            salt = getattr(self.card, "example_salt", "")
            given = f"Salt: {salt}  ·  {given}" if salt else given
        else:
            start = getattr(self.card, "example_start", "")
            text = example_text(self.current).replace(" (optional)", "")
            return text.replace("Example   ", f"Example   {start}  ·  ", 1) if start else text
        return f"Example   {given}\nGives   {found}"

    def open_nernst(self, e0, n):
        """Carry a standard cell over to the Nernst calculator, at the table's 25 °C."""
        self.choice.set("Nernst")
        self.show_calculator()
        for key, value in (("e0", e0), ("n", str(n)), ("t", "298.15")):
            self.card.text[key].set(value)

    def pick(self):
        self.choice.set(self.pills.get())
        self.show_calculator()

    def show_calculator(self):
        self.pills.set(self.choice.get())
        self.forms = self.catalog[self.category.get()][self.choice.get()]
        self.form_box.set_values([f["name"] for f in self.forms])
        self.form_box.current(0)
        for widget in (self.form_label, self.form_box):
            widget.grid() if len(self.forms) > 1 else widget.grid_remove()
        self.show_form()

    def show_form(self):
        for widget in self.hidden:
            widget.grid()
        self.hidden = []
        self.current = self.forms[self.form_box.current()]
        targets = self.current["targets"]
        for widget in (self.target_label, self.target_box):
            widget.grid() if targets else widget.grid_remove()
        if targets:
            names = {f["key"]: f["label"] for f in self.current["fields"]}
            self.target_box.config(values=[names[t] for t in targets])
            self.target_box.current(0)
        self.equation.set(self.current["equation"])
        note = ce.FORM_CONSTANTS.get((self.choice.get(), self.current["name"]), "")
        self.constant.config(text=note)
        self.constant.grid() if note else self.constant.grid_remove()
        self.example.config(text=example_text(self.current))
        self.show_fields()
        self.show_card()

    def target(self):
        targets = self.current["targets"]
        return targets[self.target_box.current()] if targets else None

    def entry(self, parent, **grid):
        e = tk.Entry(parent, font=UI_FONT, width=10, relief=tk.FLAT, bd=4, fg=INK, highlightthickness=1,
                     highlightbackground=OK, highlightcolor=PURPLE)
        e.grid(sticky="ew", **grid)
        e.var = tk.StringVar(e)
        e.config(textvariable=e.var)
        e.var.trace_add("write", self.live)
        e.bind("<Return>", lambda _e: self.calculate())
        # a box you have visited and left empty is marked as missing
        e.bind("<FocusOut>", lambda _e: (self.touched.add(str(e)), self.live()), add="+")
        return e

    def show_fields(self):
        self.live.cancel()
        self.touched = set()
        for child in self.form.winfo_children():
            child.destroy()
        self.inputs, row = {}, 0
        for f in self.current["fields"]:
            if f["key"] == self.target():
                continue
            if f["kind"] == "eq":
                sides = tk.Frame(self.form, bg=BG)
                sides.grid(row=row, column=0, columnspan=3, sticky="ew")
                sides.columnconfigure((0, 2), weight=1, uniform="side")
                for col, name in ((0, "Reactants"), (2, "Products")):
                    tk.Label(sides, text=name, bg=BG, fg=MUTED, anchor="w").grid(row=0, column=col, sticky="w")
                tk.Label(sides, text="→", bg=BG, fg=PURPLE, font=font(18)).grid(row=1, column=1, padx=6)
                self.inputs[f["key"]] = ([self.entry(sides, row=1, column=c) for c in (0, 2)], None)
                row += 1
                continue
            tk.Label(self.form, text=f["label"], bg=BG, fg=INK, anchor="w").grid(row=row, column=0, sticky="w")
            unit = None
            if f["kind"] == "choice" and len(f["choices"]) <= 4:
                widget = self.chooser(self.form, f["choices"])
                widget.choice.trace_add("write", self.live)
                widget.grid(row=row, column=1, columnspan=2, sticky="ew", padx=(8, 0), pady=3)
            elif f["kind"] == "choice":
                widget = ttk.Combobox(self.form, values=f["choices"], state="readonly", font=UI_FONT)
                widget.current(0)
                widget.bind("<<ComboboxSelected>>", self.live)
                widget.grid(row=row, column=1, columnspan=2, sticky="ew", padx=(8, 0), pady=3)
            else:
                widget = self.entry(self.form, row=row, column=1, padx=(8, 0), pady=3)
                if f["units"] and not f["dropdown"] and len(f["units"]) <= self.unit_buttons:
                    unit = self.chooser(self.form, list(f["units"]))
                    unit.choice.trace_add("write", self.live)
                    unit.config(width=sum(c.winfo_reqwidth() + 4 for c in unit.winfo_children()))
                    unit.grid(row=row, column=2, padx=(6, 0))
                elif f["units"]:
                    unit = fit(ttk.Combobox(self.form, values=list(f["units"]), state="readonly"))
                    unit.current(0)
                    unit.bind("<<ComboboxSelected>>", self.live)
                    unit.grid(row=row, column=2, padx=(4, 0))
            self.inputs[f["key"]] = ([widget], unit)
            row += 1
        self.show("")

    def calculate(self, strict=True):
        """Runs as you type (strict=False). Enter marks every missing box."""
        self.live.cancel()
        raw = {}
        for key, (widgets, unit) in self.inputs.items():
            texts = [w.get() for w in widgets]
            raw[key] = (texts if len(texts) == 2 else texts[0], unit.get() if unit else "")
            for w in widgets:
                if isinstance(w, tk.Entry) and not isinstance(w, ttk.Entry):
                    w.config(bg=BG, highlightbackground=OK)
        try:
            result, bad = solve_with_work(self.choice.get(), self.current, raw, self.target())
        except (ValueError, ZeroDivisionError, OverflowError) as exc:
            self.show(f"⚠ {exc}", BAD if strict else INK)
            return
        except Exception:  # half-typed text must never break the panel
            self.show("⚠ Check the inputs.", BAD if strict else INK)
            return
        marked = []
        for key, why in bad.items():
            widgets = self.inputs[key][0]
            for w in widgets:
                empty = not w.get().strip()
                if (len(widgets) == 1 or empty) and (strict or not empty or str(w) in self.touched):
                    w.config(bg=BAD_BG, highlightbackground=BAD)
                    marked.append(key)
        if bad:
            names = {f["key"]: f["label"] for f in self.current["fields"]}
            wrong = [f"⚠ {names[k]} {why}." for k, why in bad.items() if strict or k in marked]
            waiting = "Fill in: " + ", ".join(names[k] for k in bad)
            self.show("\n".join(wrong) or waiting, BAD if wrong else INK)
        else:
            tag = result.meta.get("tag")
            self.show("\n".join(result.steps), answer=result.answer + (f"\n({tag})" if tag else ""),
                      table=result.table)

    def show(self, text, colour=INK, answer="", table=()):
        self.answer.config(text=answer)
        self.answer.master.grid() if answer else self.answer.master.grid_remove()
        self.table.delete(*self.table.get_children())
        if table:
            self.table.config(columns=table[0], height=len(table) - 1)
            for name in table[0]:
                self.table.heading(name, text=name)
                self.table.column(name, width=80, anchor="center")
            self.table.tag_configure("odd", background=CARD)
            for n, row in enumerate(table[1:]):
                self.table.insert("", tk.END, values=row, tags=("odd",) if n % 2 else ())
            self.table.grid()
        else:
            self.table.grid_remove()
        self.output.config(state=tk.NORMAL, fg=colour)
        self.output.delete("1.0", tk.END)
        self.output.insert("1.0", text)
        self.output.config(state=tk.DISABLED)
        if answer:
            self.work.set(work_lines(text.split("\n")))
            self.work.grid()
            self.plain.grid_remove()
        else:
            self.work.grid_remove()
            self.plain.grid()

    def copy_answer(self):
        self.clipboard_clear()
        self.clipboard_append(self.answer.cget("text"))

    def load_example(self):
        """Fill the boxes with the worked example shown above them."""
        for key, (text, unit) in example_raw(self.current).items():
            if key not in self.inputs:
                continue
            widgets, unit_box = self.inputs[key]
            for widget, value in zip(widgets, text if isinstance(text, tuple) else (text,)):
                if isinstance(widget, (ttk.Combobox, Segmented)):
                    widget.set(value)
                else:
                    widget.delete(0, tk.END)
                    widget.insert(0, value)
                    widget.config(bg=BG, highlightbackground=OK)
            if unit_box:
                unit_box.set(unit)
        if self.card:
            self.live.cancel()  # the plain boxes are hidden, so their answer must stay hidden too
        if hasattr(self.card, "slots"):
            self.card.load_example(*card_example(self.card.formula, self.current))
        elif self.card:
            self.card.load_example(example_raw(self.current))
