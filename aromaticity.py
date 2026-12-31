"""Classify rings as aromatic, antiaromatic or non-aromatic using Hückel's rule."""
from rdkit import Chem

COLORS = {"aromatic": "#bfe8b0", "antiaromatic": "#f7b7b7", "non-aromatic": "#dcdce4"}


def pi_electrons(mol, atom, ring, system):
    """Electrons this atom puts into the ring's pi system, or None if it breaks conjugation."""
    symbol, charge = atom.GetSymbol(), atom.GetFormalCharge()
    for bond in atom.GetBonds():
        if bond.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE):
            other = bond.GetOtherAtom(atom)
            if other.GetIdx() in ring or other.GetIdx() in system:
                return 1
            # a double bond pointing out of the ring, such as C=O
            return 0 if other.GetSymbol() in ("O", "N", "S") else None
    connections = atom.GetTotalDegree()
    if symbol == "C":
        if charge == -1 and connections <= 3:
            return 2
        if charge == 1 and connections <= 3:
            return 0
        return 1 if atom.GetNumRadicalElectrons() == 1 and connections <= 3 else None
    if symbol in ("N", "P", "As"):
        return 2 if (charge == 0 and connections <= 3) or charge == -1 else None
    if symbol in ("O", "S", "Se", "Te"):
        return 2 if connections <= 2 else None
    if symbol == "B":
        return 0 if charge == 0 and connections <= 3 else None
    return None


def analyze(mol):
    """Return one dict per ring: atoms (in ring order), kind, electrons and reason."""
    mol = Chem.Mol(mol)
    mol.UpdatePropertyCache(strict=False)
    rings = [list(r) for r in Chem.GetSymmSSSR(mol)]

    # group fused rings (rings that share a bond)
    systems = []
    for ring in rings:
        group, atoms = [ring], set(ring)
        for other in [s for s in systems if any(len(set(ring) & set(r)) > 1 for r in s[0])]:
            systems.remove(other)
            group += other[0]
            atoms |= other[1]
        systems.append((group, atoms))

    results = []
    for group, system in systems:
        counts = {i: pi_electrons(mol, mol.GetAtomWithIdx(i), system, system) for i in system}
        total = None if None in counts.values() else sum(counts.values())
        for ring in group:
            values = [counts[i] for i in ring]
            electrons = None if None in values else sum(values)
            if electrons is None:
                kind, reason = "non-aromatic", "ring is not fully conjugated"
            elif electrons % 4 == 2:
                kind, reason = "aromatic", f"{electrons} π e⁻, 4n+2"
            elif len(group) > 1 and total is not None and total % 4 == 2:
                kind, reason = "aromatic", f"fused system has {total} π e⁻, 4n+2"
            elif electrons % 4 == 0 and len(ring) < 8:
                kind, reason = "antiaromatic", f"{electrons} π e⁻, 4n"
            elif electrons % 4 == 0:
                kind, reason = "non-aromatic", f"{electrons} π e⁻, likely bends out of plane"
            else:
                kind, reason = "non-aromatic", f"{electrons} π e⁻, unpaired electron"
            results.append({"atoms": ring, "kind": kind, "electrons": electrons, "reason": reason})
    return results


def summary(results, atom_ids):
    """Text for the 3D panel holding these atoms."""
    lines = [f"Ring {n}: {r['kind']} ({r['reason']})" for n, r in enumerate(results, 1)
             if set(r["atoms"]) <= set(atom_ids)]
    return "\n".join(lines) or "No rings"
