# Molecule Sketcher

A Python/Tkinter and RDKit desktop chemistry studio combining a 2D molecular sketcher, an interactive 3D viewer, and an organic/general chemistry analysis toolkit built with undergraduate chemistry workflows in mind.

## Features

### 2D Sketching & Annotation (`editor2d.py`, `common.py`)
- Draw and edit atoms, single/double/triple bonds, chains, rings (3–8 membered, benzene, chair/boat templates), and wedge/dash stereobonds.
- Annotate mechanisms and figures with charges, lone pairs, radicals, partial charges ($\delta^+/\delta^-$), reshapeable curved arrows, orbital diagrams ($s, p, d, sp^n, \sigma/\pi$ bonding & antibonding), polymer brackets, freehand pen strokes, text boxes, and embedded images.
- Full undo/redo, SMILES import/export, 2D coordinate cleanup, zoom/pan, and PNG/JPEG canvas export.

### 3D Modeling & Multi-Panel Views (`viewer3d.py`, `iupac_name.py`)
- Automatic 3D conformer generation using RDKit (`ETKDGv3`) with MMFF/UFF optimization and standard geometry helpers for metal centers.
- Multiple rendering styles: **Ball & stick**, **Stick**, **Line**, and **Spacefill**, with optional hydrogen toggling.
- Split view supporting up to **4 side-by-side 3D panels** for comparing molecules or fragments.
- Interactive rotation, axis/degree stepping, continuous spin, spinning GIF recording, and export to `.sdf`, `.mol`, `.pdb`, and `.xyz`.
- Asynchronous PubChem IUPAC name lookup.

### Stereochemistry & Aromaticity (`chirality.py`, `aromaticity.py`)
- **Chirality:** Detects tetrahedral stereocenters, assigns CIP $R/S$ labels from 2D wedges/dashes (flagging unspecified centers), and identifies *meso* compounds.
- **Aromaticity:** Groups monocyclic and fused ring systems and classifies rings as **aromatic**, **antiaromatic**, or **non-aromatic** using Hückel's rule.

### Chair & Boat Conformations (`conformers.py`)
- Dedicated panel for substituted **cyclohexane** and **pyranose** (hexose/pentose) rings.
- Displays both chair conformations (ring flip) and the boat conformation with axial/equatorial highlighting.
- Calculates axial strain from stored $A$-values, Boltzmann population ratios at $25\,^\circ\text{C}$, 1,3-diaxial strain warnings, and $R/S$ badges.
- Includes built-in practice examples (e.g., substituted cyclohexanes, menthol, D-sugars).

### Interactive Periodic Table (`ptable_panel.py`)
- Built-in element dataset with search, category filtering, and property heatmaps (electronegativity, radius, ionization energy, density, melting/boiling points, electron affinity, discovery year).
- Interactive temperature slider showing phase states (solid/liquid/gas) in real time.
- Expandable lanthanoid/actinoid rows, isotope lists, and embedded Wikipedia summaries.

## Project Structure

```text
.
├── mol_sketcher.py   # Main entry point, window layout, toolbars, and studio state
├── editor2d.py       # 2D canvas drawing, editing, orbitals, and overlays
├── viewer3d.py       # 3D embedding, rendering, multi-panel views, and export
├── conformers.py     # Chair/boat ring-flip panel, A-values, and sugar presets
├── chirality.py      # Tetrahedral stereocenter detection, R/S CIP labels, meso check
├── aromaticity.py    # Hückel's rule ring classification
├── iupac_name.py     # Asynchronous PubChem IUPAC lookup
├── ptable_panel.py   # Interactive periodic table panel
└── common.py         # Shared colors, constants, fonts, and canvas-to-image export
```

## Installation

### Requirements
- Python 3.9+ (with `tkinter` available)
- `rdkit`
- `numpy`
- `pillow` (for PNG/JPEG/GIF export and embedded images)

Install the core dependencies:

```bash
pip install rdkit numpy pillow
```

*(Note: `ptable_panel.py` uses built-in element data and also includes a prompt for `mendeleev` only if missing.)*

## Usage

Run the application from the project directory:

```bash
python mol_sketcher.py
```

### Quick Shortcuts
- **Undo / Redo:** `Ctrl+Z` / `Ctrl+Y` (`Cmd+Z` / `Cmd+Y` on macOS)
- **Save active panel:** `Ctrl+S` (`Cmd+S` on macOS)
- **Cycle element:** `E`
- **Set selected bond order:** `1`, `2`, `3`
- **Delete selection:** `Delete` / `Backspace` (or right-click items to erase)
- **Pan:** Hold `Ctrl` and drag on the 2D canvas

## Planned Roadmap
- **Shared Core:** `mol_props.py` (formula, MW, IHD, SMARTS tags) and `calc_engine.py` (pure math engine)
- **Spectroscopy (`Spectroscopy.py`):** IR peak highlighter, $^1\text{H}/^{13}\text{C}$ NMR equivalence & splitting helper, IHD & mass spec fragments
- **Stereochemistry (`Stereochemistry_tools.py`):** $E/Z$ alkene labels, stereoisomer panel comparator, Newman projections & dihedral angle scanner
- **Reactivity & Acid-Base (`Resonance.py`, `pHpKa.py`, `Mechanism.py`):** Resonance generator/ranker, curved-arrow checker, $\text{p}K_a$ & titration tools, mechanism & retrosynthesis helpers
- **Sugars, Calc Hub, Inorganic & Biochem:** `sugars_panel.py` (Fischer/Haworth), `chem_calculators.py`, `inorganic.py` (MO/CFT/point groups), `biochem.py` (sequences, pI, protonation states)