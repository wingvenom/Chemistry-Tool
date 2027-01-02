"""Bond polarity and dipoles, from Pauling electronegativities. Dipoles are estimates."""
from __future__ import annotations

import math

from rdkit import Chem
from rdkit.Chem import AllChem

from engines.common import _positive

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
