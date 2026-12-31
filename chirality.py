"""Find stereocenters and assign R/S labels (CIP rules, via RDKit)."""
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

COLORS = {"R": "#c2410c", "S": "#1d4ed8", "r": "#c2410c", "s": "#1d4ed8", "?": "#7c3aed"}


def analyze(mol):
    """One dict per stereocenter: atom index, label ('R', 'S' or '?') and a short reason.

    The molecule should already carry its wedge information (chiral tags).
    """
    mol = Chem.Mol(mol)
    mol.UpdatePropertyCache(strict=False)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True, flagPossibleStereoCenters=True)
    rdCIPLabeler.AssignCIPLabels(mol)
    centers = []
    for info in Chem.FindPotentialStereo(mol):
        if info.type != Chem.StereoType.Atom_Tetrahedral:
            continue
        atom = mol.GetAtomWithIdx(info.centeredOn)
        if info.specified == Chem.StereoSpecified.Specified and atom.HasProp("_CIPCode"):
            label = atom.GetProp("_CIPCode")
            reason = "from your wedges"
        else:
            label, reason = "?", "add a wedge or hash bond to set it"
        centers.append({"atom": info.centeredOn, "label": label, "reason": reason})
    return sorted(centers, key=lambda c: c["atom"])


def is_meso(mol, centers):
    """True if all centers are set and the molecule equals its own mirror image."""
    if len(centers) < 2 or any(c["label"] == "?" for c in centers):
        return False
    mirror = Chem.Mol(mol)
    for atom in mirror.GetAtoms():
        if atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    return Chem.MolToSmiles(mol) == Chem.MolToSmiles(mirror)


def summary(mol, centers, atom_ids):
    """Text for the 3D panel holding these atoms."""
    mine = [c for c in centers if c["atom"] in set(atom_ids)]
    if not mine:
        return "No stereocenters"
    lines = [f"{mol.GetAtomWithIdx(c['atom']).GetSymbol()}{c['atom'] + 1}: {c['label']}"
             + ("" if c["label"] != "?" else " (not set)") for c in mine]
    text = "Stereocenters: " + ", ".join(lines)
    if is_meso(mol, mine):
        text += "  (meso)"
    return text
