"""Chemistry engines. No GUI imports anywhere in this package.

The everyday calculators can be imported straight from here:

    from engines import balance_equation, molar_mass

Each one is loaded the first time it is asked for, so importing one small engine doesn't load RDKit or the rest.
For everything else import the module itself: from engines import calc_engine, redox, thermo.
"""
from importlib import import_module

# name -> the module that holds it. No name here may also be the name of a file in this folder.
_HOME = {name: module for module, names in {
    "bonds": "bond_dipole bond_polarity dipole_estimate molecule_bond_polarities",
    "calc_engine": "explain",
    "electrochem": "nernst",
    "energetics": "gibbs",
    "equilibria": "ice_table ksp_from_solubility molar_solubility",
    "formula_cards": "solve_formula",
    "gases": "ideal_gas",
    "mol_props": "degree_of_unsaturation parse_formula",
    "oxidation": "oxidation_numbers",
    "rates": "arrhenius kinetics rate_law",
    "solutions": "beer_lambert buffer_prep colligative mass_for_solution molality molarity osmotic_pressure "
                 "serial_dilution solve_dilution vant_hoff_factor vapor_pressure",
    "stoich": "balance_equation empirical_formula grams_to_moles limiting_reagent molar_mass moles_to_grams "
              "net_ionic_equation percent_composition percent_yield stoichiometry theoretical_yield",
}.items() for name in names.split()}

__all__ = sorted(_HOME)


def __getattr__(name):
    if name not in _HOME:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = globals()[name] = getattr(import_module(f"{__name__}.{_HOME[name]}"), name)
    return value


def __dir__():
    return sorted({*globals(), *__all__})
