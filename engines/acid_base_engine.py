"""Heuristic acid and base sites, their rough pKa values, and proton-transfer direction.

Every pKa here is a textbook estimate for the functional group in water, not a
measurement of the drawn molecule. No tkinter in this file.
"""
from dataclasses import dataclass, field

from rdkit import Chem

from engines import phpka

AUTO_H = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I"}
METALS = {"Li": 1, "Na": 1, "K": 1, "Rb": 1, "Cs": 1, "Mg": 2, "Ca": 2, "Sr": 2, "Ba": 2}
BOND_TYPES = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}


@dataclass
class Site:
    kind: str          # "acid" (loses H+) or "base" (gains H+)
    atom: int          # index in the drawing
    pka: float         # acid: its own pKa; base: pKa of its conjugate acid
    group: str
    confidence: str = "typical"  # "typical", "rough" or "low"
    tautomer: bool = False

    @property
    def pkb(self) -> float:
        return 14.0 - self.pka

    def percent_changed(self, ph: float = 7.4) -> float:
        """Percent deprotonated (acid) or protonated (base) at this pH."""
        protonated, free = phpka.alpha_fractions(ph, [self.pka])
        return 100 * (free if self.kind == "acid" else protonated)


@dataclass
class Molecule:
    atoms: list                                  # drawing indices
    sites: list = field(default_factory=list)
    flags: list = field(default_factory=list)
    charge: int = 0
    name: str = ""                               # SMILES
    spectator: bool = False
    error: str = ""

    def _best(self, kind, pick):
        found = [s for s in self.sites if s.kind == kind]
        return pick(found, key=lambda s: s.pka) if found else None

    @property
    def most_acidic(self):
        return self._best("acid", min)

    @property
    def most_basic(self):
        return self._best("base", max)


@dataclass
class Equilibrium:
    acid: Site
    base: Site
    delta: float       # pKa(conjugate acid of the base) - pKa(acid)
    log_k: int
    side: str          # "products", "reactants" or "neither"
    text: str
    notes: list


# (pKa, group, SMARTS whose first atom holds the proton, confidence, tautomer).
# Order matters: the first pattern to claim an atom wins.
ACIDS = [
    (-10, "hydrogen iodide", "[IH1;D0]"), (-9, "hydrogen bromide", "[BrH1;D0]"),
    (-7, "hydrogen chloride", "[ClH1;D0]"), (3.2, "hydrogen fluoride", "[FH1;D0]"),
    (-1.7, "hydronium", "[OH3+]"), (-2.4, "protonated alcohol or ether", "[OX3+;!H0]", "rough"),
    (2.0, "hydrogen sulfate", "[OX2H]S(=O)(=O)[O-]"),
    (-2.8, "sulfonic or sulfuric acid", "[OX2H]S(=O)=O"),
    (-1.4, "nitric acid", "[OX2H][N+](=O)[O-]"),
    (12.3, "phosphate, third proton", "[OX2H]P(=O)([O-])[O-]"),
    (7.2, "phosphate, second proton", "[OX2H]P(=O)[O-]"),
    (2.1, "phosphoric or phosphonic acid", "[OX2H]P=O"),
    (10.3, "bicarbonate", "[OX2H]C(=O)[O-]"), (6.4, "carbonic acid", "[OX2H]C(=O)[OX2H]"),
    (0.2, "trifluoroacetic-type acid", "[OX2H]C(=O)C(F)(F)F"),
    (0.7, "trichloroacetic-type acid", "[OX2H]C(=O)C(Cl)(Cl)Cl"),
    (2.3, "carboxylic acid beside an ammonium", "[OX2H]C(=O)C[NX4+]"),
    (1.3, "alpha-keto or oxalic acid", "[OX2H]C(=O)C=O", "rough"),
    (3.75, "formic acid", "[OX2H][CH1]=O"), (4.2, "aromatic carboxylic acid", "[OX2H]C(=O)c"),
    (4.8, "carboxylic acid", "[OX2H]C=O"), (3.4, "thioacid", "[SX2H]C=O", "rough"),
    (4.1, "dinitrophenol", "[OX2H]c1ccc([N+](=O)[O-])cc1[N+](=O)[O-]"),
    (7.2, "nitrophenol", "[OX2H]c1ccc([N+](=O)[O-])cc1"),
    (7.2, "nitrophenol", "[OX2H]c1ccccc1[N+](=O)[O-]"),
    (10.0, "phenol", "[OX2H]c"), (6.6, "aryl thiol", "[SX2H]c"),
    (7.0, "hydrogen sulfide", "[SH2]"), (10.5, "thiol", "[SX2H]"),
    (9.2, "hydrogen cyanide", "[CH1]#N"), (25, "terminal alkyne", "[CH1]#C"),
    (13.6, "guanidinium", "[NX3+;!H0]=C(N)N"), (13.6, "guanidinium", "[NX3;!H0]C(N)=[NX3+]"),
    (12.4, "amidinium", "[NX3+;!H0]=CN", "rough"),
    (7.0, "imidazolium", "[nH+]1cc[nH]c1"), (7.0, "imidazolium", "[nH+]1c[nH]cc1"),
    (5.2, "pyridinium-type", "[nH+]"), (4.6, "anilinium", "[NX4+;!H0]c"),
    (9.25, "ammonium", "[NH4+]"), (10.6, "alkylammonium", "[NX4+;!H0]"),
    (7.0, "iminium", "[NX3+;!H0]=C", "low"),
    (9.6, "imide N-H", "[NX3H](C=O)C=O"), (10.1, "sulfonamide N-H", "[NX3;!H0]S(=O)=O"),
    (9.0, "1,3-diketone C-H", "[CX4;!H0]([CX3](=O)[#6])[CX3](=O)[#6]", "rough", True),
    (11.0, "beta-ketoester C-H", "[CX4;!H0]([CX3](=O)[#6])C(=O)O", "rough", True),
    (13.0, "malonate C-H", "[CX4;!H0](C(=O)O)C(=O)O", "rough", True),
    (10.2, "nitroalkane C-H", "[CX4;!H0][N+](=O)[O-]", "typical", True),
    (11.6, "hydroperoxide", "[OX2H]O", "rough"), (11.0, "oxime", "[OX2H]N=C", "rough"),
    (15.7, "water", "[OH2]"), (11.0, "enol", "[OX2H]C=C", "rough", True), (15.5, "methanol", "[OX2H][CH3]"),
    (17.0, "tertiary alcohol", "[OX2H]C([#6])([#6])[#6]"), (16.0, "alcohol", "[OX2H][#6]"),
    (17.0, "amide N-H", "[NX3;!H0]C=O", "rough"), (14.4, "imidazole N-H", "[nH]1ccnc1"),
    (17.0, "pyrrole-type N-H", "[nH]"),
    (19.5, "C-H beside a ketone or aldehyde", "[CX4;!H0][CX3](=O)[#6,#1]", "rough", True),
    (25, "C-H beside an ester", "[CX4;!H0]C(=O)O[#6]", "rough", True),
    (25, "C-H beside a nitrile", "[CX4;!H0]C#N", "rough"),
    (38, "ammonia", "[NH3]"), (36, "amine N-H", "[NX3;!H0]", "rough"),
]
# only reported when a molecule has no better acid
LAST_ACIDS = [
    (43, "aromatic C-H", "[cH]", "low"), (41, "benzylic C-H", "[CX4;!H0]c", "low"),
    (43, "allylic C-H", "[CX4;!H0]C=C", "low"), (44, "vinylic C-H", "[CX3;!H0]=C", "low"),
    (50, "alkane C-H", "[CX4;!H0]", "low"),
]
# (pKa of the conjugate acid, group, SMARTS whose first atom takes the proton, ...)
BASES = [
    (36, "hydride", "[H-]", "rough"), (9.2, "cyanide", "[C-]#N"), (25, "acetylide", "[C-]#C"),
    (19.5, "enolate carbon", "[#6-]C=O", "rough", True), (50, "carbanion", "[#6-]", "low"),
    (9.6, "imide anion", "[N-](C=O)C=O"), (10.1, "sulfonamide anion", "[N-]S(=O)=O"),
    (36, "amide anion", "[NX1-,NX2-;!$(N=[N+])]", "rough"),
    (15.7, "hydroxide", "[OH1-]"),
    (10.3, "carbonate", "[O-]C(=O)[O-]"), (6.4, "bicarbonate", "[O-]C(=O)O"),
    (0.2, "trifluoroacetate-type", "[O-]C(=O)C(F)(F)F"), (3.75, "formate", "[O-][CH1]=O"),
    (4.2, "aromatic carboxylate", "[O-]C(=O)c"), (4.8, "carboxylate", "[O-]C=O"),
    (2.0, "sulfate", "[O-]S(=O)(=O)[O-]"), (-2.8, "sulfonate", "[O-]S(=O)=O"),
    (-1.4, "nitrate", "[O-][N+](=O)[O-]"),
    (12.3, "phosphate trianion", "[O-]P(=O)([O-])[O-]"), (7.2, "phosphate dianion", "[O-]P(=O)[O-]"),
    (2.1, "dihydrogen phosphate", "[O-]P=O"),
    (7.2, "nitrophenoxide", "[O-]c1ccc([N+](=O)[O-])cc1"), (10.0, "phenoxide", "[O-]c"),
    (19.5, "enolate", "[O-]C=C", "rough", True), (17.0, "tertiary alkoxide", "[O-]C([#6])([#6])[#6]"), (16.0, "alkoxide", "[O-;!$(O[#7+])][#6]"),
    (6.6, "aryl thiolate", "[S-]c"), (10.5, "thiolate", "[S-]"),
    (3.2, "fluoride", "[F-]"), (-7, "chloride", "[Cl-]"), (-9, "bromide", "[Br-]"),
    (-10, "iodide", "[I-]"),
    (13.6, "guanidine", "[NX2]=C([NX3])[NX3]"), (12.4, "amidine", "[NX2]=C[NX3]", "rough"),
    (7.0, "imidazole nitrogen", "[nX2]1cc[nH,n]c1"), (7.0, "imidazole nitrogen", "[nX2]1c[nH,n]cc1"),
    (5.2, "pyridine-type nitrogen", "[nX2;+0]"),
    (8.1, "hydrazine", "[NX3;+0;!$(NC=O)]N", "rough"), (6.0, "hydroxylamine", "[NX3;+0]O", "rough"),
    (4.6, "aromatic amine", "[NX3;+0;!$(NC=O);!$(NS=O)]c"),
    (9.25, "ammonia", "[NH3;+0]"),
    (11.0, "secondary amine", "[NX3;H1;+0;!$(NC=[O,N,S]);!$(NS=O)]([CX4])[CX4]"),
    (10.2, "tertiary amine", "[NX3;H0;+0;!$(NC=[O,N,S]);!$(NS=O)]([CX4])([CX4])[CX4]"),
    (10.6, "alkylamine", "[NX3;+0;!$(NC=[O,N,S]);!$(NS=O)]"),
    (7.0, "imine", "[NX2;+0]=C", "low"),
]
LAST_BASES = [
    (-1.7, "water", "[OH2;+0]"), (-2.4, "alcohol oxygen", "[OX2H;+0][CX4]", "rough"),
    (-0.5, "amide oxygen", "[OX1]=C[NX3]", "rough"), (-3.5, "ether oxygen", "[OX2;+0]([CX4])[CX4]", "rough"),
    (-7, "carbonyl oxygen", "[OX1]=[CX3]", "rough"), (-10, "nitrile nitrogen", "[NX1]#C", "rough"),
    (-7, "thioether sulfur", "[SX2;+0]([#6])[#6]", "low"),
    (-7, "thiol sulfur", "[SX2H;+0][#6]", "low"),
]


CATION_CH = "C-H beside a carbocation"
# How much each neighbour steadies a carbocation, in rough pKa units. The better the
# charge is stabilized, the weaker an acid the cation is.
_WITHDRAWING = Chem.MolFromSmarts("[$(C=O),$(C#N),$(C(F)(F)F),$([N+](=O)[O-])]")


def _donation(mol, neighbour, cation):
    symbol = neighbour.GetSymbol()
    if symbol in ("N", "O", "S"):
        if neighbour.GetFormalCharge() > 0 and symbol == "N":
            return -5.0  # nitro, ammonium: pulls electrons away
        return {"N": 18.0, "O": 12.0, "S": 10.0}[symbol]
    if symbol in ("F", "Cl", "Br", "I"):
        return 1.5 if symbol == "F" else 0.5  # induction nearly cancels the lone-pair donation
    if symbol != "C":
        return 0.0
    if any(neighbour.GetIdx() in match for match in mol.GetSubstructMatches(_WITHDRAWING)):
        return -5.0
    if neighbour.GetIsAromatic():
        return 8.0
    if any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(neighbour).GetSymbol() == "C"
           for b in neighbour.GetBonds()):
        return 6.0
    return 3.0


def _cation_sites(mol):
    """{atom index: pKa} for the C-H next to each carbocation (also drawn as C=O+ or C=N+)."""
    found = {}
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C" or atom.GetIsAromatic():
            continue
        plus_partner = [b.GetOtherAtom(atom) for b in atom.GetBonds()
                        if b.GetBondTypeAsDouble() == 2
                        and b.GetOtherAtom(atom).GetSymbol() in ("O", "N")
                        and b.GetOtherAtom(atom).GetFormalCharge() == 1]
        if atom.GetFormalCharge() != 1 and not plus_partner:
            continue
        pka = -19.0 + sum(_donation(mol, n, atom) for n in atom.GetNeighbors())
        for n in atom.GetNeighbors():
            if (n.GetSymbol() == "C" and n.GetTotalNumHs()
                    and mol.GetBondBetweenAtoms(atom.GetIdx(), n.GetIdx()).GetBondTypeAsDouble() == 1):
                found[n.GetIdx()] = min(pka, found.get(n.GetIdx(), pka))
    return found


# ---------- nearby groups ----------
# Rough drop in pKa for a group on the carbon next to the acidic or basic atom. It
# fades by 0.4 for every carbon further away, and each path to the group counts.
_ADJUSTED = {"carboxylic acid", "carboxylate", "alcohol", "methanol", "tertiary alcohol", "alkoxide",
             "tertiary alkoxide", "alcohol oxygen", "alkylammonium", "ammonium", "alkylamine",
             "secondary amine", "tertiary amine", "carbonyl oxygen", "amide oxygen", "ether oxygen",
             "nitrile nitrogen"}
_FADE = 0.4
# through a C=C, as in an enol (a group on the far carbon)
_CONJUGATED = [(Chem.MolFromSmarts(smarts), drop) for smarts, drop in (
    ("[$([N+](=O)[O-])]", 5.0), ("[$(C=O)]", 5.0), ("[$(C#N)]", 3.5), ("[$(C(F)(F)F)]", 1.5))]


def _pull(atom):
    """How strongly a neighbouring atom (with what it carries) withdraws electrons."""
    symbol = atom.GetSymbol()
    if symbol in ("F", "Cl", "Br", "I"):
        return {"F": 2.2, "Cl": 1.94, "Br": 1.9, "I": 1.6}[symbol]
    if symbol == "O":
        return 2.5 if atom.GetFormalCharge() == 0 else 0.0
    if symbol == "N":
        if atom.GetFormalCharge() > 0:
            return 3.1 if any(n.GetSymbol() == "O" for n in atom.GetNeighbors()) else 3.0
        return 0.6
    if symbol != "C":
        return 0.0
    if sum(n.GetSymbol() in ("F", "Cl", "Br") for n in atom.GetNeighbors()) >= 2:
        return 3.0  # CF3, CCl3 and the like
    for bond in atom.GetBonds():
        partner = bond.GetOtherAtom(atom).GetSymbol()
        if bond.GetBondTypeAsDouble() == 3 and partner == "N":
            return 2.5
        if bond.GetBondTypeAsDouble() == 2 and partner == "O":
            return 1.2
    return 0.0


def _saturated(atom):
    return atom.GetSymbol() == "C" and all(b.GetBondTypeAsDouble() == 1 for b in atom.GetBonds())


def _walk(carbon, seen, depth):
    """Total pull felt at a carbon from everything hanging off it."""
    total = 0.0
    for n in carbon.GetNeighbors():
        if n.GetIdx() in seen:
            continue
        pull = _pull(n)
        if pull:
            total += pull * _FADE ** depth
            continue
        if n.GetSymbol() != "C" or depth >= 3:
            continue
        if not _saturated(n):  # an alkene or arene carbon is mildly withdrawing itself
            total += 0.6 * _FADE ** depth
        total += _walk(n, seen | {n.GetIdx()}, depth + 1)
    return total


def _nearby_shift(mol, index, group):
    """How much to add to a site's table value because of the groups around it."""
    atom = mol.GetAtomWithIdx(index)
    if group == "enol":
        vinyl = next(n for n in atom.GetNeighbors() if n.GetSymbol() == "C")
        far = [b.GetOtherAtom(vinyl) for b in vinyl.GetBonds() if b.GetBondTypeAsDouble() == 2]
        drop = 0.0
        for carbon in far:
            for n in carbon.GetNeighbors():
                if n.GetIdx() != vinyl.GetIdx():
                    drop += max([d for pattern, d in _CONJUGATED
                                 if any(m[0] == n.GetIdx() for m in mol.GetSubstructMatches(pattern))],
                                default=0.0)
        return -drop
    if group not in _ADJUSTED:
        return 0.0
    carboxyl = group.startswith("carbox")
    if carboxyl or group in ("carbonyl oxygen", "amide oxygen"):  # start beside the C=O
        centre = atom.GetNeighbors()[0]
        starts = [n for n in centre.GetNeighbors() if n.GetSymbol() == "C"]
        seen = {index, centre.GetIdx()}
    else:
        starts = [n for n in atom.GetNeighbors() if n.GetSymbol() == "C"]
        seen = {index}
    shift = 0.0
    for carbon in starts:
        shift -= _walk(carbon, seen | {carbon.GetIdx()}, 0)
        if carboxyl:  # alkyl groups donate a little
            shift += 0.1 * sum(_saturated(n) and not _pull(n) for n in carbon.GetNeighbors())
    return shift


def _compile(table):
    rows = []
    for pka, group, smarts, *extra in table:
        pattern = Chem.MolFromSmarts(smarts)
        confidence = extra[0] if extra else "typical"
        rows.append((pka, group, pattern, confidence, len(extra) > 1 and extra[1]))
    return rows


_TABLES = {"acid": (_compile(ACIDS), _compile(LAST_ACIDS)),
           "base": (_compile(BASES), _compile(LAST_BASES))}


def build_mol(atoms, bonds):
    """RDKit molecule from the sketcher's atom dicts and [u, v, order] bonds.

    Bonds from a group 1 or 2 metal to O, N, S or a halogen are read as ionic.
    """
    charges = [a.get("q", 0) for a in atoms]
    covalent = []
    for u, v, order in bonds:
        a, b = atoms[u]["el"], atoms[v]["el"]
        metal, other = (u, v) if a in METALS else (v, u)
        if atoms[metal]["el"] in METALS and atoms[other]["el"] in ("O", "N", "S", "F", "Cl", "Br", "I"):
            charges[metal] += 1
            charges[other] -= 1
        else:
            covalent.append((u, v, order))
    linked = {i for u, v, _ in bonds for i in (u, v)}
    mol = Chem.RWMol()
    for i, a in enumerate(atoms):
        if a["el"] in METALS and i not in linked and not charges[i]:
            charges[i] = METALS[a["el"]]
        atom = Chem.Atom(a["el"])
        atom.SetFormalCharge(charges[i])
        atom.SetNumRadicalElectrons(a.get("rad", 0))
        atom.SetNoImplicit(a["el"] not in AUTO_H)
        mol.AddAtom(atom)
    for u, v, order in covalent:
        if u != v and mol.GetBondBetweenAtoms(u, v) is None:
            mol.AddBond(u, v, BOND_TYPES[order])
    return mol.GetMol()


def _sites(mol, indices):
    sites = []
    for kind, (main, last) in _TABLES.items():
        claimed, found = set(), []
        if kind == "acid":
            for atom, pka in _cation_sites(mol).items():
                claimed.add(atom)
                found.append(Site(kind, indices[atom], pka, CATION_CH, "low"))
        for table in (main, last):
            if table is last and any(s.pka < 30 if kind == "acid" else s.pka > 0 for s in found):
                break
            for pka, group, pattern, confidence, tautomer in table:
                for match in mol.GetSubstructMatches(pattern, uniquify=False, maxMatches=2000):
                    if match[0] not in claimed:
                        claimed.add(match[0])
                        value = round(pka + _nearby_shift(mol, match[0], group), 2)
                        found.append(Site(kind, indices[match[0]], value, group, confidence, tautomer))
        sites += found
    return sites


def _separated_charges(mol):
    """True for a zwitterion (nitro, N-oxide and other bonded +/- pairs don't count)."""
    plus = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() > 0}
    minus = {a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() < 0}
    for bond in mol.GetBonds():
        pair = {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        if pair & plus and pair & minus:
            plus -= pair
            minus -= pair
    return bool(plus and minus)


def _flags(mol, sites, charge):
    flags = []
    acids = [s for s in sites if s.kind == "acid" and s.pka < 15 and s.group != CATION_CH]
    if any(s.group == CATION_CH for s in sites):
        flags.append("Carbocation: ranked by how well its neighbours stabilize the charge. "
                     "The less stabilized, the more acidic.")
    if len(acids) > 1:
        flags.append("Polyprotic: after one proton leaves, the other pKa values shift upward.")
    if len([s for s in sites if s.kind == "base" and s.pka > 3]) > 1:
        flags.append("More than one basic site: protonating one lowers the others.")
    if any(s.tautomer for s in sites):
        flags.append("Tautomers possible: the C-H value depends on which form dominates.")
    if _separated_charges(mol):
        flags.append("Zwitterion: carries both a positive and a negative charge.")
    elif not charge:
        strong = [s for s in sites if s.kind == "acid" and s.pka < 7]
        basic = [s for s in sites if s.kind == "base" and s.pka > 7]
        if strong and basic:
            flags.append("Likely a zwitterion in neutral water: click the charged form to see its values.")
    if charge:
        flags.append(f"Net charge {charge:+d}: counterions and nearby charges can move the pKa.")
    if any(s.confidence == "low" for s in sites):
        flags.append("Low confidence: at least one group has only a ballpark value.")
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        flags.append("Radical: these estimates are for closed-shell molecules.")
    if not sites:
        flags.append("No group here is in the pKa table, so nothing is estimated.")
    return flags


def analyze(atoms, bonds) -> list:
    """One Molecule for each connected piece of the drawing. Never raises on bad drawings."""
    if not atoms:
        return []
    try:
        whole = build_mol(atoms, bonds)
        pieces = Chem.GetMolFrags(whole)
        frags = Chem.GetMolFrags(whole, asMols=True, sanitizeFrags=False)
    except Exception as exc:  # unknown element or broken bond list
        return [Molecule(list(range(len(atoms))), error=f"Can't read this drawing: {exc}")]
    result = []
    for indices, mol in zip(pieces, frags):
        indices = list(indices)
        try:
            Chem.SanitizeMol(mol)
            charge = Chem.GetFormalCharge(mol)
            name = Chem.MolToSmiles(mol)
            if len(indices) == 1 and atoms[indices[0]]["el"] in METALS:
                result.append(Molecule(indices, charge=charge, name=name, spectator=True,
                                       flags=["Counterion: a spectator in proton transfer."]))
                continue
            sites = _sites(mol, indices)
            result.append(Molecule(indices, sites, _flags(mol, sites, charge), charge, name))
        except Exception as exc:
            reason = str(exc).split("\n")[0]
            result.append(Molecule(indices, error=f"Can't analyze this piece: {reason}"))
    return result


def best_pair(molecules):
    """(acid index, base index) of two different molecules giving the most favoured transfer."""
    pairs = [(b.most_basic.pka - a.most_acidic.pka, i, j)
             for i, a in enumerate(molecules) for j, b in enumerate(molecules)
             if i != j and a.most_acidic and b.most_basic]
    if not pairs:
        return None
    _, i, j = max(pairs, key=lambda p: p[0])
    return i, j


def rank_by_acidity(molecules):
    """Molecules that have an acidic H, most acidic (lowest pKa) first."""
    return sorted((m for m in molecules if not m.spectator and not m.error and m.most_acidic),
                  key=lambda m: m.most_acidic.pka)


def rank_by_basicity(molecules):
    """Molecules that have a basic site, most basic (lowest pKb) first."""
    return sorted((m for m in molecules if not m.spectator and not m.error and m.most_basic),
                  key=lambda m: -m.most_basic.pka)


def predict(acid_molecule, base_molecule):
    """Direction of HA + B ⇌ A⁻ + BH⁺, or None when either side has no usable site."""
    acid, base = acid_molecule.most_acidic, base_molecule.most_basic
    if acid is None or base is None:
        return None
    delta = base.pka - acid.pka
    log_k = round(delta)
    if delta >= 1:
        side = "products"
        text = (f"Products favoured. The stronger acid is the {acid.group} (pKa {acid.pka:g}) "
                f"and the stronger base is the {base.group}.")
    elif delta <= -1:
        side = "reactants"
        text = (f"Reactants favoured. The stronger acid is the product, the protonated {base.group} "
                f"(pKa {base.pka:g}), and the stronger base is the deprotonated {acid.group}.")
    else:
        side = "neither"
        text = "The two acids are within 1 pKa unit, so a real mixture of both sides remains."
    notes = []
    if acid.pka < -1.7 or base.pka > 15.7:
        notes.append("In water, anything stronger than H₃O⁺ or OH⁻ is levelled; "
                     "values outside -1.7 to 15.7 are very rough.")
    if "low" in (acid.confidence, base.confidence):
        notes.append("Low-confidence group involved: trust the direction only when ΔpKa is large.")
    return Equilibrium(acid, base, delta, log_k, side, text, notes)
