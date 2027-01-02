# Chemistry-Tool

A Python/Tkinter and RDKit desktop chemistry studio combining a 2D molecular sketcher, an interactive 3D viewer, and an organic/general chemistry analysis toolkit.

## Setup (Python 3.15)

The app needs Python with Tkinter, which the Windows and macOS installers from python.org include. On Debian or Ubuntu, Tkinter is a separate package (`python3-tk`).

Windows (PowerShell):

```powershell
git clone https://github.com/wingvenom/Chemistry-Tool.git
cd Chemistry-Tool
py -3.15 -m venv .venv
.venv\Scripts\python -m pip install rdkit numpy pillow
.venv\Scripts\python app.py
```

macOS or Linux:

```bash
git clone https://github.com/wingvenom/Chemistry-Tool.git
cd Chemistry-Tool
python3.15 -m venv .venv
.venv/bin/python -m pip install rdkit numpy pillow
.venv/bin/python app.py
```

| Package | Needed for |
|---|---|
| `rdkit`, `numpy` | Running the app |
| `pillow` | Inserting images and saving pictures |
| `openpyxl` | Opening Excel files in the Lab panel (optional; the app offers to install it) |
| `pytest` | Running the tests |

Chemical names and safety data are looked up on PubChem, so those two need an internet connection.

## Tests

Run these from the repository folder. On macOS or Linux, use `.venv/bin/python` instead.

```powershell
.venv\Scripts\python -m pip install pytest openpyxl

.venv\Scripts\python -m pytest                            # everything
.venv\Scripts\python -m pytest tests/engines            # the maths only, fast, no windows
.venv\Scripts\python -m pytest tests/engines/test_kinetics.py   # one file
.venv\Scripts\python -m pytest -k hess                    # tests whose name contains "hess"
.venv\Scripts\python -m pytest --lf                       # only what failed last time
```

| Folder | Tests | Put here |
|---|---|---|
| `tests/engines/` | The maths, one file per calculator group | **Every new calculator's values**, such as `test_kinetics.py` |
| `tests/ui/` | How panels and cards behave | Clicks and typing on a new card, in the matching `test_cards_*.py` |
| `tests/integration/` | Rules for every calculator: working, examples, layout | Nothing. New calculators are picked up by themselves |

Shared fixtures (`root` for a window, `open_panel` for a calculator panel) are in `tests/conftest.py`, and shared functions in `tests/helpers.py`.

Panel tests open real windows, and are skipped when there is no display. On Linux without one, use `xvfb-run -a .venv/bin/python -m pytest`.

## Code layout

`app.py` is the only entry point.

| Folder | Does | Must not |
|---|---|---|
| `engines/` | Chemistry, maths, data tables and file reading | Import `tkinter` or anything from `ui/` |
| `ui/` | Windows, panels, drawing and reading what you type | Hold chemistry or constants; call an engine instead |
| `tests/` | Tests for both | Depend on a window having the keyboard focus |

- `ui/` imports `engines/`, never the other way round.
- Engines report bad input by raising `ValueError` with a sentence the panel can show as it is.
- Data tables name their source, and estimates are labelled as estimates.
- Colours and fonts come from `ui/theme.py`. Rows that wrap come from `ui/widgets/flow.py`.
- Calculators and equations are chosen with buttons, and units with dropdowns.

### Adding a calculator

1. Put the maths in the engine for its topic (see Engines below). If it goes in one of the modules behind `calc_engine.py`, add its name to the imports there.
2. Add a `Form` to `CALCULATORS` in `ui/panels/chem_calculators.py` (or `CATALOG` in `acid_base.py` or `lab.py`), with an example.
3. Add its line to `TEMPLATES` in `engines/calc_engine.py`, so the working shows the numbers put in.
4. Test its values in the matching file in `tests/engines/`. `tests/integration/` already checks that it shows its working, loads its example and isn't cut off.

## Panels

| Panel | File in `ui/` | What it does |
|---|---|---|
| 2D sketcher | `editor2d.py`, `editor_extras.py` | Draw molecules, arrows and text |
| 3D viewer | `viewer3d.py` | Turn, spin and zoom the 3D model |
| Chair panel | `panels/conformers.py` | Ring conformations |
| Periodic table | `panels/ptable.py`, `widgets/electron_view.py`, `widgets/isotope_view.py` | Element data, colouring by property. Tabs on the right: electron shells, orbitals, Z_eff and ionic radii for atoms and ions; isotopes |
| Chemistry calculators | `panels/chem_calculators.py` | See below |
| Acids and bases | `panels/acid_base.py` | pH and buffer calculators, pKa and pKb inspectors, equilibrium, titration curve |
| Lab | `panels/lab.py` | Bench calculators, graphs, calibration, safety data, timers |

## Calculators

**Chemistry calculators**

| Group | Calculators |
|---|---|
| Equations | Equation balancer, Empirical formula, Percent composition, Net ionic equation |
| Stoichiometry | Mole ratios, Limiting reagent and yield, Molar mass and moles |
| Solutions | Molarity and molality, Dilution, Solution prep, Buffer prep, Serial dilution |
| Gases | Ideal gas, Combined gas law, Partial pressure, Graham's law, Gas density and molar mass, Real gas (van der Waals) |
| Equilibria | ICE table, Solubility (Ksp), Solubility and pH, Complex ion solubility, Kp and Kc, Q vs K, van 't Hoff |
| Thermodynamics | Gibbs free energy, Colligative properties, Clausius-Clapeyron, Calorimetry, Enthalpy of reaction, Heating curve, Phase diagram, ΔH and ΔU |
| Electrochemistry | Oxidation numbers, Redox reactions, Cell potential, Nernst, ΔG° and E°, E° and K, Concentration cell, Electrolysis |
| Kinetics | Rate law, Arrhenius, Half-life, Integrated rate law, Enzyme kinetics |
| Bonds | Degrees of unsaturation, Bond polarity, Dipole (rough estimate) |
| Atoms and nuclei | Nuclear decay (equations, and over time), Nuclear binding energy, Hydrogen spectrum |
| Light | Photon energy, Photoelectric effect, Optical rotation, Beer-Lambert |

**Acids and bases**

| Group | Calculators |
|---|---|
| pH and species | Strong acid or base, Weak acid or base, Salt solution, Species fractions |
| Buffers | Henderson-Hasselbalch, Buffer prep, pH drift after adding acid or base, Buffer capacity |

**Lab**

| Group | Calculators |
|---|---|
| Convert | Unit converter, Concentration converter, Error propagation, Significant figures |
| Solutions | Solution prep, Dilution, Serial dilution, Several dilutions, Concentrated reagent, Molarity and molality, Buffer prep, Beer-Lambert |
| Synthesis | Reagent table, Molar mass and moles, Limiting reagent and yield, Atom economy, E-factor, Extraction, Retention factor |
| Statistics | Replicates, Outliers, t-test |

## Engines

| File in `engines/` | Covers |
|---|---|
| `calc_engine.py` | The place to import calculators from, and the working shown under each answer |
| `stoich.py` | Molar mass, percent composition, balancing, net ionic equations, yields |
| `solutions.py`, `gases.py` | Concentration, dilution, colligative properties, Beer-Lambert; gas laws |
| `equilibria.py` | ICE tables, solubility, Q and K |
| `energetics.py`, `electrochem.py` | Gibbs free energy, ΔH and ΔU; Nernst, E° with ΔG° and K |
| `rates.py`, `bonds.py` | Rate laws, Arrhenius, enzymes; bond polarity and dipoles |
| `atoms.py` | Electron configurations, Slater's rules, hydrogen's lines, the photoelectric effect |
| `nuclear.py` | Decay equations, decay over time, binding energy |
| `element_data.py` | Element and isotope data, ionic radii and ionization energies, with their sources |
| `formula_cards.py` | The fraction cards, electrolysis included, and how they are solved |
| `common.py` | Constants, unit tables and helpers the calculators share |
| `thermo.py`, `phases.py` | Reaction enthalpy and Hess's law; heating curves and phase diagrams |
| `redox.py` | Redox equations, and the place to import the three below from |
| `oxidation.py`, `half_reactions.py` | Oxidation numbers; balancing and joining half-reactions |
| `potentials.py` | Table of standard reduction potentials, standard cells |
| `phpka.py`, `aqueous.py` | pH, buffers and titrations; salt solutions and solubility |
| `acid_base_engine.py` | Acidic and basic sites with rough pKa values |
| `lab_engine.py`, `table_import.py` | Bench maths and statistics; reading CSV, text and Excel tables |
| `mol_props.py`, `groups.py` | Formula reading and unsaturation; functional groups |
| `aromaticity.py`, `stereochemistry.py` | Ring aromaticity; R/S labels |
| `naming.py`, `safety.py` | Names and hazard data from PubChem |

## Line endings

`.gitattributes` keeps every text file as LF on all computers, except Windows scripts (`.bat`, `.cmd`, `.ps1`), which stay CRLF.
