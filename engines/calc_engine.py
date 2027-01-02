"""Chemistry calculators: one place to import them from, and the working shown under each answer.

Pure Python + RDKit; no GUI imports. The maths is in focused modules, and its names are re-exported here:

  common.py         constants, unit tables, shared helpers
  stoich.py         molar mass, percent composition, balancing, net ionic equations, yields
  solutions.py      concentration, dilution, colligative properties, Beer-Lambert, optical rotation
  gases.py          ideal and van der Waals gases, partial pressures
  equilibria.py     ICE tables, solubility, Q and K
  energetics.py     Gibbs free energy, enthalpy and internal energy
  electrochem.py    Nernst, E° with ΔG° and K, concentration cells
  rates.py          rate laws, Arrhenius, enzyme kinetics
  bonds.py          bond polarity and dipoles
  formula_cards.py  the fraction cards and how they are solved

What stays here is TEMPLATES, FORM_CONSTANTS and explain(), which join every calculator to its working.

Units: grams, moles, litres, mol/L; gas law in atm, L, mol, K.
Bad input raises ValueError with a message fit to show the user.
Values are plain floats, so a wrong unit cannot be detected: convert before calling.

degree_of_unsaturation is re-exported from engines.mol_props. Spectroscopy code should
import it from there (or here) and not repeat the formula.
"""
from __future__ import annotations

from dataclasses import dataclass, field

from engines.bonds import ELECTRONEGATIVITY, bond_dipole, bond_polarity, dipole_estimate, molecule_bond_polarities
from engines.common import (C_LIGHT, CONC, DENSITY, ENERGY, ENTROPY, FARADAY, GRAMS, H, LENGTH, LOG_SLOPE, MASS, PRES, R,
                            R_J, TEMP, TIME, VOL, _TABLE, _n, work_line)
from engines.electrochem import (concentration_cell, dg_from_potential, k_from_potential, nernst, nernst_25,
                                 potential_from_dg, potential_from_k)
from engines.energetics import enthalpy_change, first_law, gibbs, internal_energy_from_enthalpy, spontaneity
from engines.equilibria import (IceColumn, IceResult, ice_columns, ice_problem, ice_quadratic, ice_steps, ice_table, ice_work,
                                kc_from_kp, kp_from_kc, ksp_from_solubility, molar_solubility, reaction_direction,
                                reaction_quotient, weak_ph)
from engines.formula_cards import (FORMULAS, FormulaResult, constants_used, example_words, ksp_card, layout, rearrange,
                                   round_sig, sig_figs, solve_formula, solve_power, targets)
from engines.gases import VDW, ideal_gas, partial_pressures, van_der_waals
from engines.mol_props import SYMBOLS, degree_of_unsaturation, parse_formula
from engines.phpka import KW, ratio_for_ph, strong_ph
from engines.rates import (arrhenius, arrhenius_fit, arrhenius_solve, integrated_rate, kinetics, lineweaver_burk, michaelis,
                           rate_law, rate_solve)
from engines.solutions import (Buffer, DilutionStep, beer_lambert, buffer_prep, colligative, enantiomeric_excess,
                               mass_for_solution, molality, molarity, osmotic_pressure, serial_dilution, solve_dilution,
                               vant_hoff_factor, vapor_pressure)
from engines.stoich import (Amount, BalancedEquation, EmpiricalResult, NetIonicResult, StoichResult, _hill, _nullspace,
                            _split_equation, balance_equation, empirical_formula, grams_to_moles, limiting_reagent,
                            molar_mass, moles_to_grams, net_ionic_equation, percent_composition, percent_yield, salt_ions,
                            stoichiometry, theoretical_yield)

__all__ = ["degree_of_unsaturation", "molar_mass", "balance_equation", "empirical_formula",
           "net_ionic_equation", "grams_to_moles", "moles_to_grams", "limiting_reagent",
           "theoretical_yield", "percent_yield", "molarity", "molality", "solve_dilution",
           "mass_for_solution", "buffer_prep", "serial_dilution", "ideal_gas",
           "stoichiometry", "ice_table", "molar_solubility", "ksp_from_solubility", "gibbs",
           "nernst", "colligative", "osmotic_pressure", "vapor_pressure", "beer_lambert",
           "rate_law", "kinetics", "arrhenius", "bond_polarity", "dipole_estimate",
           "vant_hoff_factor", "bond_dipole", "molecule_bond_polarities"]


# ---------- worked solutions ----------
@dataclass(frozen=True)
class CalcResult:
    answer: str
    steps: tuple[str, ...]
    table: tuple[tuple[str, ...], ...] = ()  # first row is the header
    meta: dict = field(default_factory=dict)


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
    ("Nuclear decay", "Decay equation"): "{nuclide} by {mode}: mass numbers and charges must add up to the same on both sides",
    ("Nuclear decay", "Decay over time"): "{left} = {start} × (1/2)^({time} ÷ {half})",
    ("Nuclear binding energy", "Mass defect"): "mass defect of {nuclide} = mass of its separate parts − mass of the atom",
    ("Hydrogen spectrum", "Energy levels"): "ΔE = −13.598 eV × (1 ÷ {end}² − 1 ÷ {start}²)",
    ("Photoelectric effect", "Photoelectric effect"): "KE(max) = photon energy of {light} {light_unit} light − {work} eV",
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
        steps, table = ice_steps(eq, v["initial"], v["k"])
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
        from engines import redox  # here, so the other calculators start without it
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
    elif calc in ("Nuclear decay", "Nuclear binding energy", "Hydrogen spectrum", "Photoelectric effect"):
        steps = list(atom_result(calc, form, v)[1])
    elif calc in ("Enthalpy of reaction", "Heating curve", "Phase diagram"):
        steps, meta = _thermo(calc, form, v)
    return steps, table, meta


def atom_result(calc: str, form: str, v: dict) -> tuple[str, tuple[str, ...]]:
    """(answer, working) from engines.atoms or engines.nuclear for values typed into the plain boxes."""
    from engines import atoms, nuclear  # here, so the other calculators start without the isotope table
    if form == "Decay over time":
        target = v["_target"]
        half = v["half"] if v["half"] is not None or target == "half" else nuclear.half_life(v["nuclide"])
        value, steps = nuclear.decay_solve(target, half, v["start"], v["left"], v["time"])
        name = {"left": "Amount left", "time": "Time passed", "start": "Starting amount", "half": "Half-life"}[target]
        return f"{name} = {nuclear.show_time(value) if target in ('time', 'half') else _n(value)}", steps
    if calc == "Nuclear decay":
        found = nuclear.decay(v["nuclide"], v["mode"])
    elif calc == "Nuclear binding energy":
        found = nuclear.binding(v["nuclide"])
    elif calc == "Hydrogen spectrum":
        found = atoms.hydrogen_line(v["start"], v["end"])
    else:
        found = atoms.photoelectric_from(v["light"], v["light_unit"], v["work"])
    return found.answer, found.steps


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


# calculators that are not cards but still rely on a constant
FORM_CONSTANTS = {
    ("Real gas (van der Waals)", "van der Waals"): "R = 0.082057 L·atm/(mol·K), gas constant. a and b depend on the gas.",
    ("Strong acid or base", "pH"): "Kw = 1.0e-14 at 25 °C, ion product of water",
    ("Strong acid or base", "After dilution"): "Kw = 1.0e-14 at 25 °C, ion product of water",
    ("pH drift after adding acid or base", "Drift"): "Kw = 1.0e-14 at 25 °C, ion product of water",
    ("Buffer capacity", "Capacity"): "Kw = 1.0e-14 at 25 °C, ion product of water",
}
