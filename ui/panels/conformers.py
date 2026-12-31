"""Chair-flip window: draw a saturated six-membered ring with substituents, then see both
chairs and a boat with axial and equatorial positions, and which chair is more stable
(from A-values). Also holds the chair and boat shapes used by the ring buttons in the 2D editor.
"""
import json
import math
import tkinter as tk
from tkinter import filedialog

from rdkit import Chem

from engines import stereochemistry
from ui.theme import CHIP, ELEMENTS, LABEL, canvas_image

PURPLE, GOLD, CARD, EDGE, INK = "#4b2e83", "#e8d3a2", "#f5f2fb", "#a996d1", "#1f2933"
BAR = "#e4dcf4"
AXIAL, EQUATORIAL, GREY = "#c2410c", "#1d4ed8", "#9aa0aa"
RT = 0.5925  # kcal/mol at 25 °C
BOAT_ABOVE_CHAIR, TWIST_BOAT_ABOVE_CHAIR = 6.9, 5.5  # kcal/mol, unsubstituted cyclohexane
ANG = [180, 120, 60, 0, 300, 240]  # ring atom k as seen from above (back of the ring is up)
BOND = 40.0  # bond length in the drawing area, before zooming

# A-values in kcal/mol: how much an axial group costs compared with equatorial
A_VALUES = {
    "CH₃": 1.74, "CH₂CH₃": 1.79, "CH₂CH₂CH₃": 1.79, "CH(CH₃)₂": 2.15, "C(CH₃)₃": 4.9,
    "C₆H₅": 2.8, "CH=CH₂": 1.49, "C≡CH": 0.41, "CF₃": 2.5, "OH": 0.87, "OCH₃": 0.6,
    "OCOCH₃": 0.71, "NH₂": 1.2, "N(CH₃)₂": 2.1, "NO₂": 1.1, "CN": 0.17, "COOH": 1.35,
    "COOCH₃": 1.27, "CHO": 0.8, "COCH₃": 1.17, "CONH₂": 1.4, "CH₂OH": 1.76, "SH": 1.1,
    "F": 0.15, "Cl": 0.43, "Br": 0.38, "I": 0.43,
    "cyclopropyl": 1.14, "cyclohexyl": 2.2,
}
# what a drawn group looks like to RDKit (* marks where it joins the ring) -> its name
GROUP_SMILES = {
    "*C": "CH₃", "*CC": "CH₂CH₃", "*CCC": "CH₂CH₂CH₃", "*C(C)C": "CH(CH₃)₂",
    "*C(C)(C)C": "C(CH₃)₃", "*c1ccccc1": "C₆H₅", "*C=C": "CH=CH₂", "*C#C": "C≡CH",
    "*C(F)(F)F": "CF₃", "*O": "OH", "*OC": "OCH₃", "*OC(C)=O": "OCOCH₃", "*N": "NH₂",
    "*N(C)C": "N(CH₃)₂", "*[N+](=O)[O-]": "NO₂", "*N(=O)=O": "NO₂", "*C#N": "CN",
    "*C(=O)O": "COOH", "*C(=O)OC": "COOCH₃", "*C=O": "CHO", "*C(C)=O": "COCH₃",
    "*C(N)=O": "CONH₂", "*CO": "CH₂OH", "*S": "SH", "*F": "F", "*Cl": "Cl", "*Br": "Br",
    "*I": "I", "*C1CC1": "cyclopropyl", "*C1CCCCC1": "cyclohexyl",
}


def canonical(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:  # e.g. a five-valent nitro group
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
    return Chem.MolToSmiles(mol)


GROUP_BY_KEY = {canonical(k): v for k, v in GROUP_SMILES.items()}

# Groups you can stamp onto the ring. Each atom is (element, along the bond, across it[, charge]),
# in bond lengths; the first atom bonds to the atom you click.
S = 0.87
TEMPLATES = {
    "CH₃": ([("C", 1, 0)], []),
    "CH₂CH₃": ([("C", 1, 0), ("C", 1.5, S)], [(0, 1, 1)]),
    "CH(CH₃)₂": ([("C", 1, 0), ("C", 1.5, S), ("C", 1.5, -S)], [(0, 1, 1), (0, 2, 1)]),
    "C(CH₃)₃": ([("C", 1, 0), ("C", 1.5, S), ("C", 1.5, -S), ("C", 2, 0)],
                [(0, 1, 1), (0, 2, 1), (0, 3, 1)]),
    "OH": ([("O", 1, 0)], []), "NH₂": ([("N", 1, 0)], []), "SH": ([("S", 1, 0)], []),
    "F": ([("F", 1, 0)], []), "Cl": ([("Cl", 1, 0)], []), "Br": ([("Br", 1, 0)], []),
    "I": ([("I", 1, 0)], []),
    "COOH": ([("C", 1, 0), ("O", 1.5, S), ("O", 1.5, -S)], [(0, 1, 2), (0, 2, 1)]),
    "COOCH₃": ([("C", 1, 0), ("O", 1.5, S), ("O", 1.5, -S), ("C", 2.5, -S)],
               [(0, 1, 2), (0, 2, 1), (2, 3, 1)]),
    "CHO": ([("C", 1, 0), ("O", 1.5, S)], [(0, 1, 2)]),
    "COCH₃": ([("C", 1, 0), ("O", 1.5, S), ("C", 1.5, -S)], [(0, 1, 2), (0, 2, 1)]),
    "CONH₂": ([("C", 1, 0), ("O", 1.5, S), ("N", 1.5, -S)], [(0, 1, 2), (0, 2, 1)]),
    "NO₂": ([("N", 1, 0, 1), ("O", 1.5, S), ("O", 1.5, -S, -1)], [(0, 1, 2), (0, 2, 1)]),
    "CN": ([("C", 1, 0), ("N", 2, 0)], [(0, 1, 3)]),
    "CF₃": ([("C", 1, 0), ("F", 1.5, S), ("F", 1.5, -S), ("F", 2, 0)],
            [(0, 1, 1), (0, 2, 1), (0, 3, 1)]),
    "OCH₃": ([("O", 1, 0), ("C", 1.5, S)], [(0, 1, 1)]),
    "CH₂OH": ([("C", 1, 0), ("O", 1.5, S)], [(0, 1, 1)]),
    "C₆H₅": ([("C", 1, 0), ("C", 1.5, S), ("C", 2.5, S), ("C", 3, 0), ("C", 2.5, -S),
              ("C", 1.5, -S)], [(0, 1, 2), (1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 5, 2), (5, 0, 1)]),
}
# the common groups offered by the Add button (alkyls and plain atoms have their own tools)
ADD_MENU = ["OH", "NH₂", "COOH", "COOCH₃", "CHO", "COCH₃", "CONH₂", "NO₂", "CN", "CF₃",
            "OCH₃", "CH₂OH", "C₆H₅"]

# practice-problem rings; ring corners 0-5 run clockwise from the left, as drawn on screen
EXAMPLES = {
    "Methylcyclohexane": {"groups": [(0, "up", "CH₃")]},
    "tert-Butylcyclohexane": {"groups": [(0, "up", "C(CH₃)₃")]},
    "Cyclohexanecarboxylic acid": {"groups": [(0, "up", "COOH")]},
    "1,1-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (0, "down", "CH₃")]},
    "cis-1,2-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (1, "up", "CH₃")]},
    "trans-1,2-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (1, "down", "CH₃")]},
    "cis-1,3-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (2, "up", "CH₃")]},
    "trans-1,3-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (2, "down", "CH₃")]},
    "cis-1,4-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (3, "up", "CH₃")]},
    "trans-1,4-Dimethylcyclohexane": {"groups": [(0, "up", "CH₃"), (3, "down", "CH₃")]},
    "trans-1,2-Dichlorocyclohexane": {"groups": [(0, "up", "Cl"), (1, "down", "Cl")]},
    "trans-1,4-Dibromocyclohexane": {"groups": [(0, "up", "Br"), (3, "down", "Br")]},
    "cis-1-tert-Butyl-4-methylcyclohexane": {"groups": [(0, "up", "C(CH₃)₃"), (3, "up", "CH₃")]},
    "trans-1-tert-Butyl-4-methylcyclohexane": {"groups": [(0, "up", "C(CH₃)₃"), (3, "down", "CH₃")]},
    "cis-4-tert-Butylcyclohexanol": {"groups": [(0, "up", "C(CH₃)₃"), (3, "up", "OH")]},
    "trans-4-tert-Butylcyclohexanol": {"groups": [(0, "up", "C(CH₃)₃"), (3, "down", "OH")]},
    "(–)-Menthol": {"groups": [(0, "up", "OH"), (1, "down", "CH(CH₃)₂"), (4, "up", "CH₃")]},
}


def pyranose(c1, c2, c3, c4, c5=None):
    """A sugar ring from its up/down pattern. Corners: C4=0, C5=1, ring O=2, C1=3, C2=4, C3=5."""
    groups = [(3, c1, "OH"), (4, c2, "OH"), (5, c3, "OH"), (0, c4, "OH")]
    return groups + ([(1, c5, "CH₂OH")] if c5 else [])


SUGARS = {  # Haworth up/down for D-sugars: C1 (alpha down, beta up), C2, C3, C4, then C5 (CH₂OH up)
    "hexose": {
        "β-D-Glucopyranose": pyranose("up", "down", "up", "down", "up"),
        "α-D-Glucopyranose": pyranose("down", "down", "up", "down", "up"),
        "β-D-Galactopyranose": pyranose("up", "down", "up", "up", "up"),
        "α-D-Galactopyranose": pyranose("down", "down", "up", "up", "up"),
        "β-D-Mannopyranose": pyranose("up", "up", "up", "down", "up"),
        "α-D-Mannopyranose": pyranose("down", "up", "up", "down", "up"),
    },
    "pentose": {
        "β-D-Xylopyranose": pyranose("up", "down", "up", "down"),
        "α-D-Xylopyranose": pyranose("down", "down", "up", "down"),
        "β-D-Ribopyranose": pyranose("up", "down", "down", "down"),
        "β-D-Arabinopyranose": pyranose("up", "up", "down", "down"),
        "α-D-Arabinopyranose": pyranose("down", "up", "down", "down"),
    },
}
for _kind, _sugars in SUGARS.items():
    for _name, _groups in _sugars.items():
        EXAMPLES[_name] = {"mode": _kind, "groups": _groups}
MODES = {"cyclohexane": "Cyclohexane", "hexose": "Hexose", "pentose": "Pentose"}
DEFAULT_EXAMPLE = {"cyclohexane": "Methylcyclohexane", "hexose": "β-D-Glucopyranose",
                   "pentose": "β-D-Xylopyranose"}
# numbering shown beside each ring corner (sugars: C4, C5, ring O, C1, C2, C3)
NUMBERS = {"cyclohexane": ["1", "2", "3", "4", "5", "6"], "hexose": ["4", "5", "", "1", "2", "3"],
           "pentose": ["4", "5", "", "1", "2", "3"]}


def examples_for(mode):
    return [n for n, e in EXAMPLES.items() if e.get("mode", "cyclohexane") == mode]

VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "F": 1, "Cl": 1, "Br": 1, "I": 1, "H": 1}
SUBSCRIPT = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
# what the atom buttons say when hovered, with the A-value of the simplest group they make
ATOM_TIPS = {
    "C": "Carbon: a single carbon on the ring is a methyl group, A-value 1.74 kcal/mol",
    "N": "Nitrogen: on the ring it makes an amino group, NH₂, A-value 1.2 kcal/mol",
    "O": "Oxygen: on the ring it makes a hydroxyl group, OH, A-value 0.87 kcal/mol",
    "S": "Sulfur: on the ring it makes a thiol, SH, A-value 1.1 kcal/mol",
    "P": "Phosphorus (no common A-value)",
    "F": "Fluorine: A-value 0.15 kcal/mol (small, barely prefers equatorial)",
    "Cl": "Chlorine: A-value 0.43 kcal/mol",
    "Br": "Bromine: A-value 0.38 kcal/mol",
    "I": "Iodine: A-value 0.43 kcal/mol",
    "H": "Hydrogen: A-value 0, the reference every other group is measured against",
}


# ---------- geometry (y points up here) ----------
def chair_points():
    """Textbook chair: opposite ring bonds are parallel. Atom 0 is the left foot."""
    u, w, t = (0.7, 0.9), (1.0, -0.2), (0.9, 0.5)
    bonds = [u, w, t, (-u[0], -u[1]), (-w[0], -w[1]), (-t[0], -t[1])]
    pts = [(0.0, 0.0)]
    for dx, dy in bonds[:5]:
        pts.append((pts[-1][0] + dx, pts[-1][1] + dy))
    return pts


SIGMA = [3, 2, 1, 0, 5, 4]  # a symmetry of the chair that relabels atoms in the flipped drawing


def chair_up(k, flip):
    """True if ring atom k points its axial bond up in this chair."""
    return (k % 2 == 1) != flip


def chair_layout(flip):
    """Ring atom positions and, for each atom, the axial and equatorial bond vectors."""
    pts = chair_points()
    width = max(x for x, _ in pts)
    if flip:  # the ring-flipped chair is the mirror-image drawing
        pts = [(width - pts[SIGMA[k]][0], pts[SIGMA[k]][1]) for k in range(6)]
    cx, cy = sum(x for x, _ in pts) / 6, sum(y for _, y in pts) / 6
    atoms = []
    for k in range(6):
        up = chair_up(k, flip)
        # equatorial bonds run parallel to the ring bonds once removed, pointing outward
        a, b = pts[(k + 1) % 6], pts[(k + 2) % 6]
        dx, dy = b[0] - a[0], b[1] - a[1]
        size = math.hypot(dx, dy)
        dx, dy = dx / size * 0.85, dy / size * 0.85
        if dx * (pts[k][0] - cx) + dy * (pts[k][1] - cy) < 0:
            dx, dy = -dx, -dy
        ax = (0.0, 0.8 if up else -0.8)
        atoms.append({"up_atom": up, "axial": ax, "equatorial": (dx, dy)})
    return pts, atoms


def boat_layout():
    """A boat from a small 3D model: bow and stern (atoms 0 and 3) are raised."""
    z = [0.8, 0, 0, 0.8, 0, 0]
    xyz = [(math.cos(math.radians(a)), math.sin(math.radians(a)), h) for a, h in zip(ANG, z)]
    tilt = math.radians(28)

    def screen(p):
        return 1.3 * p[0], p[2] * math.cos(tilt) + p[1] * math.sin(tilt)

    def sub(a, b):
        return tuple(i - j for i, j in zip(a, b))

    def unit(v):
        n = math.sqrt(sum(i * i for i in v)) or 1
        return tuple(i / n for i in v)

    pts = [screen(p) for p in xyz]
    atoms = []
    for k in range(6):
        u1, u2 = unit(sub(xyz[k - 1], xyz[k])), unit(sub(xyz[(k + 1) % 6], xyz[k]))
        bis = unit(tuple(i + j for i, j in zip(u1, u2)))
        nor = unit((u1[1] * u2[2] - u1[2] * u2[1], u1[2] * u2[0] - u1[0] * u2[2],
                    u1[0] * u2[1] - u1[1] * u2[0]))
        c, s = math.cos(math.radians(54.75)), math.sin(math.radians(54.75))
        dirs = [tuple(-b * c + sign * n * s for b, n in zip(bis, nor)) for sign in (1, -1)]
        high, low = sorted(dirs, key=lambda d: -d[2])
        moved = []
        for d in (high, low):
            tip = tuple(x + 0.9 * i for x, i in zip(xyz[k], d))
            moved.append(tuple(i - j for i, j in zip(screen(tip), pts[k])))
        atoms.append({"up_atom": z[k] > 0, "high": moved[0], "low": moved[1]})
    return pts, atoms


# ---------- energies ----------
def axial_groups(atoms, subs, flip):
    """[(ring position 1-6, group, A-value)] for the groups that are axial in this chair."""
    found = []
    for k in range(6):
        if atoms[k] != "C":
            continue
        for slot in ("up", "down"):
            entry = subs[k][slot]
            if entry and ((slot == "up") == chair_up(k, flip)):
                found.append((k + 1, entry[0], entry[1]))
    return found


def analyze(atoms, subs):
    """Energies of both chairs and which is favoured. Groups with no A-value count as 0."""
    groups = [axial_groups(atoms, subs, flip) for flip in (False, True)]
    energy = [sum(a or 0 for _, _, a in g) for g in groups]
    diff = energy[1] - energy[0]
    stable = None if abs(diff) < 0.005 else (0 if diff > 0 else 1)
    major = 1 / (1 + math.exp(-abs(diff) / RT))
    return {"groups": groups, "energy": energy, "diff": abs(diff), "stable": stable,
            "major": major, "syn": [syn_diaxial(g) for g in groups]}


def syn_diaxial(groups):
    """True if two axial groups sit on the same face at positions 1,3 (extra strain)."""
    spots = [p - 1 for p, _, _ in groups]
    return any((a - b) % 6 in (2, 4) for a in spots for b in spots if a != b)


KINDS = {
    "Chair L": "Chair (foot on the left) with axial and equatorial carbons attached",
    "Chair R": "Chair (foot on the right) with axial and equatorial carbons attached",
    "Boat": "Boat with carbons attached for substituents",
}


def kind_layout(kind):
    return {"Chair L": lambda: chair_layout(False), "Chair R": lambda: chair_layout(True),
            "Boat": boat_layout}[kind]()


def editor_shape(kind, bond_px):
    """Atoms (x, y, flat_x, flat_y, face) and bonds for the 2D editor, centred on the ring.

    Atoms 0-5 are the ring; each ring carbon then gets two attached carbons (axial and
    equatorial for the chairs, flagpole/bowsprit-style for the boat). The picture is a
    perspective drawing, so flat_x/flat_y give the same atoms as seen from above and face says
    whether a group points up or down; together they let the editor work out R and S.
    """
    pts, info = kind_layout(kind)
    side = sum(math.dist(pts[k], pts[(k + 1) % 6]) for k in range(6)) / 6
    scale = bond_px / side
    cx, cy = sum(p[0] for p in pts) / 6, sum(p[1] for p in pts) / 6

    def flat(k, radius, turn=0.0):
        angle = math.radians(ANG[k]) + turn
        return radius * math.cos(angle), -radius * math.sin(angle)

    atoms = [((x - cx) * scale, -(y - cy) * scale, *flat(k, bond_px), None)
             for k, (x, y) in enumerate(pts)]
    bonds = [(k, (k + 1) % 6) for k in range(6)]
    for k in range(6):
        if kind == "Boat":
            vectors = ((info[k]["high"], "up"), (info[k]["low"], "down"))
        else:
            axial_face = "up" if info[k]["up_atom"] else "down"
            vectors = ((info[k]["axial"], axial_face),
                       (info[k]["equatorial"], "down" if axial_face == "up" else "up"))
        for (dx, dy), face in vectors:
            atoms.append(((pts[k][0] + dx - cx) * scale, -(pts[k][1] + dy - cy) * scale,
                          *flat(k, 2 * bond_px, 0.25 if face == "up" else -0.25), face))
            bonds.append((k, len(atoms) - 1))
    return atoms, bonds


def ring_icon(kind, size=24):
    """Ring outline for a toolbar button."""
    pts = kind_layout(kind)[0]
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    scale = (size - 6) / max(max(xs) - min(xs), max(ys) - min(ys))
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    return "p " + " ".join(f"{(x - cx) * scale + size / 2:.1f} {size / 2 - (y - cy) * scale:.1f}"
                           for x, y in pts)


def icon_spec(size=24):
    """Chair outline for the toolbar button, in the 24 x 24 icon grid."""
    pts = chair_points()
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    scale = (size - 6) / max(max(xs) - min(xs), max(ys) - min(ys))
    cx, cy = (max(xs) + min(xs)) / 2, (max(ys) + min(ys)) / 2
    return "p " + " ".join(f"{(x - cx) * scale + size / 2:.1f} {size / 2 - (y - cy) * scale:.1f}"
                           for x, y in pts)


# ---------- the drawing model (no windows involved, so it can be tested) ----------
class RingModel:
    """A cyclohexane ring (atoms 0-5, fixed) plus anything drawn on it."""

    def __init__(self):
        self.error = None
        self.reset()

    def reset(self, mode="cyclohexane"):
        self.error = None
        self.marks = {}  # (ring carbon, first atom of group) -> "up"/"down", as the chairs read it
        self.atoms = [{"x": BOND * math.cos(math.radians(a)), "y": -BOND * math.sin(math.radians(a)),
                       "el": "C", "q": 0} for a in ANG]
        if mode != "cyclohexane":  # a sugar ring has its oxygen at corner 2
            self.atoms[2]["el"] = "O"
        self.bonds = [[k, (k + 1) % 6, 1] for k in range(6)]
        self.wedges = {}  # (narrow end, wide end) -> "up" or "down"

    # ----- limits: a ring carbon carries at most two groups, one up and one down -----
    def style_of(self, k, j):
        return self.wedges.get((k, j)) or self.wedges.get((j, k))

    def groups_on(self, k):
        return [b[1] if b[0] == k else b[0] for b in self.bonds if k in b[:2] and max(b[:2]) >= 6]

    def room(self, k, style, ignore=None):
        """None if ring atom k can take another group, else the reason it can't."""
        if self.atoms[k]["el"] != "C":
            return f"A ring {self.atoms[k]['el']} can't hold groups. Only ring carbons can."
        others = [j for j in self.groups_on(k) if j != ignore]
        if len(others) >= 2:
            return "A ring carbon holds at most 2 groups: one wedge and one dash."
        if style and any(self.style_of(k, j) == style for j in others):
            return (f"This carbon already has a {'wedge' if style == 'up' else 'dash'}. "
                    "The second group has to be the opposite.")
        return None

    def check(self, k, style, ignore=None):
        problem = self.room(k, style, ignore) if k is not None and k < 6 else None
        if problem:
            self.error = problem
        return problem is None

    def restyle(self, u, v, order, style):
        """Change an existing bond's order or wedge/dash."""
        ring, other = (u, v) if u < 6 else (v, u)
        if ring < 6 and other >= 6 and not self.check(ring, style, ignore=other):
            return
        self.set_bond(u, v, order, style)

    def set_element(self, i, el):
        if i < 6 and el != "C" and self.groups_on(i):
            self.error = "Remove the groups on this ring carbon before changing it to another atom."
            return
        self.atoms[i]["el"] = el

    def add_atom(self, x, y, el="C", q=0):
        self.atoms.append({"x": x, "y": y, "el": el, "q": q})
        return len(self.atoms) - 1

    def pos(self, i):
        return self.atoms[i]["x"], self.atoms[i]["y"]

    def neighbours(self, i):
        return [b[1] if b[0] == i else b[0] for b in self.bonds if i in b[:2]]

    def find_atom(self, x, y, tol):
        near = [(math.hypot(a["x"] - x, a["y"] - y), i) for i, a in enumerate(self.atoms)]
        best = min(near)
        return best[1] if best[0] <= tol else None

    def find_bond(self, x, y, tol):
        best, found = tol, None
        for k, (u, v, _) in enumerate(self.bonds):
            (x1, y1), (x2, y2) = self.pos(u), self.pos(v)
            dx, dy = x2 - x1, y2 - y1
            t = max(0, min(1, ((x - x1) * dx + (y - y1) * dy) / ((dx * dx + dy * dy) or 1)))
            dist = math.hypot(x - x1 - t * dx, y - y1 - t * dy)
            if dist <= best:
                best, found = dist, k
        return found

    def is_ring_bond(self, k):
        return self.bonds[k][0] < 6 and self.bonds[k][1] < 6

    def free_direction(self, i):
        """Angle pointing into the widest gap between the bonds already on atom i."""
        x, y = self.pos(i)
        angles = sorted(math.atan2(self.pos(j)[1] - y, self.pos(j)[0] - x) for j in self.neighbours(i))
        if not angles:
            return -math.pi / 6
        gaps = [((angles[(n + 1) % len(angles)] - a) % math.tau or math.tau, a)
                for n, a in enumerate(angles)]
        gap, start = max(gaps)
        return start + gap / 2

    def mark(self, u, v, style):
        self.wedges.pop((u, v), None)
        self.wedges.pop((v, u), None)
        if style:
            self.wedges[(u, v)] = style

    def set_bond(self, u, v, order, style=None):
        for b in self.bonds:
            if {b[0], b[1]} == {u, v}:
                b[2] = order
                break
        else:
            self.bonds.append([u, v, order])
        self.mark(u, v, style)

    def connect(self, start, start_xy, end, end_xy, order, style, el):
        """Bond from an atom (or empty space) to an atom (or a new atom of element el)."""
        joined = start is not None and end is not None and any(
            {b[0], b[1]} == {start, end} for b in self.bonds)
        for k in (start, end):
            if k is not None and k < 6 and not joined and not (start is not None and end is not None
                                                               and start < 6 and end < 6):
                if not self.check(k, style):
                    return None
        s = start if start is not None else self.add_atom(*start_xy, "C")
        if end is None:
            sx, sy = self.pos(s)
            angle = round(math.atan2(end_xy[1] - sy, end_xy[0] - sx) / (math.pi / 6)) * (math.pi / 6)
            end = self.add_atom(sx + BOND * math.cos(angle), sy + BOND * math.sin(angle), el)
        if s == end or (s < 6 and end < 6):
            return None
        self.set_bond(s, end, order, style)
        return end

    def attach_group(self, anchor, name, style=None):
        """Stamp a named group onto an atom, in the widest free direction."""
        atoms, bonds = TEMPLATES[name]
        if not self.check(anchor, style):
            return None
        theta = self.free_direction(anchor)
        ux, uy, px, py = math.cos(theta), math.sin(theta), -math.sin(theta), math.cos(theta)
        ax, ay = self.pos(anchor)
        ids = []
        for el, dx, dy, *q in atoms:
            ids.append(self.add_atom(ax + BOND * (dx * ux + dy * px), ay + BOND * (dx * uy + dy * py),
                                     el, q[0] if q else 0))
        self.set_bond(anchor, ids[0], 1, style if anchor < 6 else None)
        for i, j, order in bonds:
            self.bonds.append([ids[i], ids[j], order])
        return ids[0]

    def chain_points(self, start_xy, end_xy):
        angle = math.atan2(end_xy[1] - start_xy[1], end_xy[0] - start_xy[0])
        count = max(1, min(30, round(math.hypot(end_xy[0] - start_xy[0], end_xy[1] - start_xy[1])
                                     / (BOND * 0.866))))
        x, y = start_xy
        points = []
        for k in range(count):
            turn = angle + (-1) ** k * math.pi / 6
            x, y = x + BOND * math.cos(turn), y + BOND * math.sin(turn)
            points.append((x, y))
        return points

    def add_chain(self, start, start_xy, end_xy):
        if start is not None and not self.check(start, None):
            return
        if start is not None:
            start_xy = self.pos(start)
        prev = start if start is not None else self.add_atom(*start_xy)
        for x, y in self.chain_points(start_xy, end_xy):
            i = self.add_atom(x, y)
            self.bonds.append([prev, i, 1])
            prev = i

    def place_ring(self, sides, benzene, xy, hit):
        """A new ring joined to atom `hit` by a single bond (or floating if hit is None)."""
        if hit is not None and not self.check(hit, None):
            return
        r = BOND / (2 * math.sin(math.pi / sides))
        if hit is not None:
            ax, ay = self.pos(hit)
            direction = self.free_direction(hit)
            centre = (ax + (BOND + r) * math.cos(direction), ay + (BOND + r) * math.sin(direction))
            first = direction + math.pi
        else:
            centre, first = xy, -math.pi / 2
        ids = [self.add_atom(centre[0] + r * math.cos(first + math.tau * k / sides),
                             centre[1] + r * math.sin(first + math.tau * k / sides))
               for k in range(sides)]
        for k in range(sides):
            self.bonds.append([ids[k], ids[(k + 1) % sides], 2 if benzene and k % 2 == 0 else 1])
        if hit is not None:
            self.bonds.append([hit, ids[0], 1])

    def delete_atoms(self, doomed):
        doomed = {i for i in doomed if i >= 6}
        keep = [i for i in range(len(self.atoms)) if i not in doomed]
        new = {old: k for k, old in enumerate(keep)}
        self.atoms = [self.atoms[i] for i in keep]
        self.bonds = [[new[u], new[v], o] for u, v, o in self.bonds if u in new and v in new]
        self.wedges = {(new[u], new[v]): d for (u, v), d in self.wedges.items() if u in new and v in new}

    def delete_bond(self, k):
        if not self.is_ring_bond(k):
            u, v, _ = self.bonds.pop(k)
            self.mark(u, v, None)

    def label(self, i):
        """Text shown on an atom (carbons in the middle of a drawing are left blank)."""
        el, q = self.atoms[i]["el"], self.atoms[i]["q"]
        used = sum(b[2] for b in self.bonds if i in b[:2])
        if el == "C" and used and not q:
            return None
        valence = VALENCE.get(el, 0) + (q if el in ("N", "O", "S", "P") else -abs(q) if el == "C" else 0)
        hs = max(0, valence - used)
        text = el + (f"H{str(hs).translate(SUBSCRIPT) if hs > 1 else ''}" if hs else "")
        return text + ("" if not q else ("⁺" if q > 0 else "⁻"))

    def to_rdkit(self):
        """An RDKit molecule carrying the drawing's wedges (plain groups count as up, as in the
        chairs), or None if the drawing isn't a valid molecule."""
        marks = dict(self.wedges)
        for (k, j), slot in self.marks.items():
            marks.pop((k, j), None)
            marks.pop((j, k), None)
            marks[(k, j)] = slot
        orders = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
        mol = Chem.RWMol()
        for a in self.atoms:
            atom = Chem.Atom(a["el"])
            atom.SetFormalCharge(a["q"])
            mol.AddAtom(atom)
        for u, v, o in self.bonds:
            if (v, u) in marks:  # the narrow end of a wedge must come first
                u, v = v, u
            mol.AddBond(u, v, orders[o])
        mol = mol.GetMol()
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            return None
        conf = Chem.Conformer(len(self.atoms))
        conf.Set3D(False)
        for i, a in enumerate(self.atoms):
            conf.SetAtomPosition(i, (a["x"] / BOND, -a["y"] / BOND, 0))
        mol.AddConformer(conf)
        for (u, v), style in marks.items():
            bond = mol.GetBondBetweenAtoms(u, v)
            if bond and bond.GetBeginAtomIdx() == u:
                bond.SetBondDir(Chem.BondDir.BEGINWEDGE if style == "up" else Chem.BondDir.BEGINDASH)
        Chem.AssignChiralTypesFromBondDirs(mol)
        return mol

    def stereocenters(self):
        mol = self.to_rdkit()
        return stereochemistry.analyze(mol) if mol is not None else []

    # ----- what the drawing means for the chairs -----
    def group_info(self, ring_atom, first):
        """(name, A-value or None, smiles) of the group hanging from ring_atom through atom first,
        or None if it is H, or the string 'bridge' if it loops back to the ring."""
        group, todo = {first}, [first]
        while todo:
            i = todo.pop()
            for u, v, _ in self.bonds:
                if i not in (u, v):
                    continue
                j = v if u == i else u
                if j < 6 and not (i == first and j == ring_atom):
                    return "bridge"
                if j >= 6 and j not in group:
                    group.add(j)
                    todo.append(j)
        if group == {first} and self.atoms[first]["el"] == "H":
            return None
        mol = Chem.RWMol()
        dummy = mol.AddAtom(Chem.Atom(0))
        ids = {}
        for i in sorted(group):
            atom = Chem.Atom(self.atoms[i]["el"])
            atom.SetFormalCharge(self.atoms[i]["q"])
            ids[i] = mol.AddAtom(atom)
        mol.AddBond(dummy, ids[first], Chem.BondType.SINGLE)
        orders = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
        for u, v, o in self.bonds:
            if u in group and v in group:
                mol.AddBond(ids[u], ids[v], orders[o])
        mol = mol.GetMol()
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            mol.UpdatePropertyCache(strict=False)
        key = Chem.MolToSmiles(mol)
        name = GROUP_BY_KEY.get(key)
        return (name or "R", A_VALUES.get(name) if name else None, key)

    def read_groups(self):
        """([{'up': (name, A), 'down': ...} for each ring corner], [warnings])."""
        subs = [{"up": None, "down": None} for _ in range(6)]
        notes, plain = [], 0
        self.marks = {}
        for k in range(6):
            attached = [(b[1] if b[0] == k else b[0], b[2]) for b in self.bonds
                        if k in b[:2] and max(b[:2]) >= 6]
            if self.atoms[k]["el"] != "C":
                if attached:
                    notes.append(f"Ring atom {k + 1} is {self.atoms[k]['el']}, so the groups drawn on it are ignored.")
                continue
            wanted = []
            for j, order in attached:
                if order != 1:
                    notes.append(f"Ring carbon {k + 1} has a double bond to a group (an sp² carbon). It is ignored.")
                    continue
                info = self.group_info(k, j)
                if info == "bridge":
                    notes.append(f"A group on ring carbon {k + 1} loops back to the ring (bridged or fused). It is ignored.")
                    continue
                if info is None:
                    continue
                name, a_value, key = info
                if name == "R":
                    notes.append(f"No A-value is stored for the group {key.replace('*', '–')} on C{k + 1}. It counts as 0.")
                style = self.wedges.get((k, j)) or self.wedges.get((j, k))
                wanted.append((style, (name, a_value), j))
            for style, entry, j in sorted(wanted, key=lambda w: w[0] is None):
                slot = style or next((s for s in ("up", "down") if subs[k][s] is None), None)
                if style is None:
                    plain += 1
                if slot is None or subs[k][slot] is not None:
                    notes.append(f"Ring carbon {k + 1} has two groups on the same face. One is ignored.")
                    continue
                subs[k][slot] = entry
                self.marks[(k, j)] = slot
        if plain > 1:
            notes.append("Groups drawn without a wedge or dash are treated as pointing up. "
                         "Use wedge and dash bonds to show trans.")
        return subs, notes


# ---------- the window ----------
TOOL_BUTTONS = [  # (tool, icon, hover text incl. A-values where they apply)
    ("wedge", "p 4 20 16 3 21 8",
     "Wedge: the group points toward you (up). Drag from a ring carbon, or click one. Click a bond to turn it into a wedge."),
    ("dash", "l 6 16 8 18; l 9 12 13 16; l 12 8 17 13; l 16 4 21 9",
     "Dash: the group points away from you (down). Trans comes from one wedge and one dash."),
    ("single", "l 4 20 20 4",
     "Single bond: drag to draw, click an atom to add one. One carbon on the ring is a methyl (A = 1.74)."),
    ("double", "l 3 17 17 3; l 7 21 21 7",
     "Double bond: drag, or click a bond to change it. Vinyl, CH=CH₂, has A = 1.49."),
    ("triple", "l 2 15 15 2; l 4 20 20 4; l 9 22 22 9",
     "Triple bond: drag, or click a bond to change it. Ethynyl A = 0.41, cyano (C≡N) A = 0.17."),
    ("chain", "l 2 16 7 8 12 16 17 8 22 16",
     "Chain: drag out carbons. Ethyl A = 1.79, isopropyl 2.15, tert-butyl about 4.9 kcal/mol."),
]
RING_TIPS = {
    3: "Cyclopropane ring, joined to the atom you click. Cyclopropyl A = 1.14 kcal/mol.",
    4: "Cyclobutane ring, joined to the atom you click (no common A-value).",
    5: "Cyclopentane ring, joined to the atom you click (no common A-value).",
    6: "Cyclohexane ring, joined to the atom you click. Cyclohexyl A = 2.2 kcal/mol.",
    7: "Cycloheptane ring, joined to the atom you click (no common A-value).",
    8: "Cyclooctane ring, joined to the atom you click (no common A-value).",
    "Benzene": "Benzene ring, joined to the atom you click. Phenyl A = 2.8 kcal/mol.",
}
ICONS = {
    "clear": "l 6 7 8 21 16 21 18 7; l 3 7 21 7; l 9 7 9 3 15 3 15 7",
    "erase": "p 3 15 13 5 20 12 12 20 8 20; l 8 10 15 17",
    "left": "p 2 5 22 5 22 19 2 19; l 12 5 12 19; d 5 10 9 14",
    "right": "p 2 5 22 5 22 19 2 19; l 12 5 12 19; d 15 10 19 14",
    "minus": "l 5 12 19 12", "plus": "l 5 12 19 12; l 12 5 12 19",
    "rs": "l 12 3 12 21; p 12 3 4 9 12 13; p 12 13 20 17 12 21",
    "undo": "l 4 9 16 9 20 13 20 18; l 9 4 4 9 9 14",
    "redo": "l 20 9 8 9 4 13 4 18; l 15 4 20 9 15 14",
}


def ring_spec(sides, benzene=False):
    spec = "p " + " ".join(f"{12 + 10 * math.sin(math.tau * i / sides):.1f} "
                           f"{12 - 10 * math.cos(math.tau * i / sides):.1f}" for i in range(sides))
    return spec + ("; o 7 7 17 17" if benzene else "")


class ConformerPanel(tk.Frame):
    def __init__(self, parent, icon_button, add_tip):
        super().__init__(parent, bg=CARD, highlightthickness=3, highlightbackground=PURPLE,
                         highlightcolor=PURPLE)
        self.icon_button, self.add_tip = icon_button, add_tip
        self.model = RingModel()
        self.subs, self.notes = self.model.read_groups()
        self.tool, self.element, self.zoom = "single", "C", 1.15
        self.mode, self.numbers = "cyclohexane", NUMBERS["cyclohexane"]
        self.undo_stack, self.redo_stack, self.before = [], [], None
        self.last_side = "left"  # which half was clicked last, for Ctrl+S
        self.show_rs, self.centers, self.rs_button = False, [], None
        self.start = self.start_atom = None
        self.moved = False
        self.tool_buttons, self.chips = {}, {}
        self.rowconfigure(1, weight=1)
        self.columnconfigure((0, 2), weight=1, uniform="half")

        self.build_top_bar()
        left = tk.Frame(self, bg=CARD)
        left.grid(row=1, column=0, sticky="nsew")
        tk.Frame(self, bg=GOLD, width=3).grid(row=1, column=1, sticky="ns")
        right = tk.Frame(self, bg=CARD)
        right.grid(row=1, column=2, sticky="nsew")
        self.build_left(left)
        self.build_right(right)
        self.load_example("Methylcyclohexane")
        self.undo_stack.clear()

    # ----- layout -----
    def build_top_bar(self):
        bar = tk.Frame(self, bg=BAR, highlightthickness=1, highlightbackground=EDGE, padx=4, pady=3)
        bar.grid(row=0, column=0, columnspan=3, sticky="ew")
        for icon, command, tip in (
                ("undo", self.undo, "Undo (Ctrl+Z)"), ("redo", self.redo, "Redo (Ctrl+Y)"),
                ("clear", self.clear, "Clear: remove everything you drew and keep the plain ring"),
                ("erase", lambda: self.set_tool("erase"), "Erase: click or drag over atoms and bonds (right-click also erases)"),
                ("rs", self.toggle_rs, "R/S: mark every stereocenter with a dashed ring and its R or S (both sides)"),
                ("left", lambda: self.save_picture("left"), "Save a picture of the left side only (PNG or JPG)"),
                ("right", lambda: self.save_picture("right"), "Save a picture of the right side only (PNG or JPG)")):
            button = self.icon_button(bar, ICONS[icon], command, tip, 34)
            button.pack(side=tk.LEFT, padx=2)
            if icon == "erase":
                self.tool_buttons["erase"] = button
            if icon == "rs":
                self.rs_button = button

        self.mode_var = tk.StringVar(self, "cyclohexane")
        group = tk.Frame(bar, bg=BAR)
        group.pack(side=tk.LEFT, padx=(14, 2))
        tk.Label(group, text="Ring", bg=BAR, fg=PURPLE, font=("Helvetica", 10, "bold")).pack(side=tk.LEFT, padx=(0, 4))
        for mode, text in MODES.items():
            r = tk.Radiobutton(group, text=text, value=mode, variable=self.mode_var, indicatoron=False,
                               bg=BAR, fg=PURPLE, selectcolor=GOLD, padx=8, pady=2,
                               command=lambda m=mode: self.set_mode(m))
            r.pack(side=tk.LEFT)
        self.add_tip(group, "Switch between a plain cyclohexane and sugar rings (hexose or pentose pyranoses)")

        add = tk.Menubutton(bar, text="Add ▾", bg=GOLD, fg=PURPLE, relief=tk.RAISED,
                            font=("Helvetica", 11, "bold"), padx=10)
        menu = tk.Menu(add, tearoff=False)
        for name in ADD_MENU:
            sub = tk.Menu(menu, tearoff=False)
            sub.add_command(label="▲ wedge (up)", command=lambda n=name: self.set_tool(("group", n, "up")))
            sub.add_command(label="▼ dash (down)", command=lambda n=name: self.set_tool(("group", n, "down")))
            menu.add_cascade(label=f"{name}    A = {A_VALUES[name]}", menu=sub)
        add["menu"] = menu
        add.pack(side=tk.LEFT, padx=(14, 4))
        self.add_tip(add, "Add a common group, then click a ring carbon. The A-value of each group is in the menu.")

        strip = tk.Frame(bar, bg=GOLD, highlightthickness=1, highlightbackground=PURPLE)
        strip.pack(side=tk.LEFT, padx=8)
        tk.Label(strip, text="Examples", bg=GOLD, fg=PURPLE, font=("Helvetica", 11, "bold"),
                 padx=6).pack(side=tk.LEFT)
        pick = tk.StringVar(self, "choose a ring…")
        self.example_menu = tk.OptionMenu(strip, pick, "")
        self.example_menu.config(bg="white", fg=INK, width=30, anchor="w")
        self.example_menu.pack(side=tk.LEFT)
        self.add_tip(strip, "Common rings from practice problems (substituted chairs, menthol, sugars)")


    def build_left(self, left):
        self.hint = tk.Label(left, anchor="w", bg=CARD, fg="#52606d", font=("Helvetica", 9),
                             text="Pick a tool, then drag or click on the ring. Wedge = toward you, dash = away. "
                                  "Right-click erases.")
        self.hint.pack(fill=tk.X, padx=6)
        row = tk.Frame(left, bg=CARD)
        row.pack(fill=tk.BOTH, expand=True)

        tools = tk.Frame(row, bg=CARD, highlightthickness=1, highlightbackground=PURPLE, padx=3, pady=3)
        tools.pack(side=tk.LEFT, fill=tk.Y, padx=(4, 0), pady=4)
        buttons = list(TOOL_BUTTONS) + [
            (f"ring{n}", ring_spec(n), RING_TIPS[n]) for n in (3, 4, 5, 6, 7, 8)
        ] + [("ringB", ring_spec(6, True), RING_TIPS["Benzene"])]
        for i, (tool, spec, tip) in enumerate(buttons):
            b = self.icon_button(tools, spec, lambda t=tool: self.set_tool(t), tip, 34)
            b.grid(row=i // 2, column=i % 2, padx=1, pady=1)
            self.tool_buttons[tool] = b

        atoms = tk.Frame(row, bg=CARD, highlightthickness=1, highlightbackground=PURPLE, padx=3, pady=3)
        atoms.pack(side=tk.RIGHT, fill=tk.Y, padx=(0, 4), pady=4)
        tk.Label(atoms, text="Atoms", bg=PURPLE, fg="white", font=("Helvetica", 10, "bold")).pack(fill=tk.X, pady=(0, 3))
        for el in ELEMENTS:
            color = LABEL.get(el, INK)
            chip = tk.Label(atoms, text=el, width=3, pady=1, bg=CHIP[el], fg=color, cursor="hand2",
                            font=("Helvetica", 12, "bold"), highlightthickness=2,
                            highlightbackground=color, highlightcolor=color)
            chip.bind("<Button-1>", lambda _e, x=el: self.pick_element(x))
            chip.pack(pady=2, padx=2)
            self.add_tip(chip, ATOM_TIPS[el])
            self.chips[el] = chip

        self.flat = tk.Canvas(row, bg="white", highlightthickness=1, highlightbackground=EDGE,
                              width=50, height=50)
        self.flat.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=4, pady=4)
        self.flat.bind("<Button-1>", self.press)
        self.flat.bind("<B1-Motion>", self.drag)
        self.flat.bind("<ButtonRelease-1>", self.release)
        for seq in ("<Button-2>", "<Button-3>"):
            self.flat.bind(seq, self.right_click)
        self.flat.bind("<MouseWheel>", lambda e: self.set_zoom(1.1 if e.delta > 0 else 1 / 1.1))
        self.flat.bind("<Button-4>", lambda _e: self.set_zoom(1.1))
        self.flat.bind("<Button-5>", lambda _e: self.set_zoom(1 / 1.1))
        self.flat.bind("<Configure>", lambda _e: self.redraw())
        self.bind_shortcuts(self.flat)
        self.flat.bind("<Button-1>", lambda _e: setattr(self, "last_side", "left"), add="+")

        zoom = tk.Frame(self.flat, bg=CARD, highlightthickness=1, highlightbackground=PURPLE, padx=2, pady=2)
        self.icon_button(zoom, ICONS["minus"], lambda: self.set_zoom(1 / 1.2), "Zoom out", 28).pack(side=tk.LEFT)
        self.zoom_label = tk.Label(zoom, text="115%", width=4, bg=CARD, fg=PURPLE)
        self.zoom_label.pack(side=tk.LEFT)
        self.icon_button(zoom, ICONS["plus"], lambda: self.set_zoom(1.2), "Zoom in", 28).pack(side=tk.LEFT)
        zoom.place(relx=1.0, rely=1.0, x=-6, y=-6, anchor="se")
        self.pick_element("C", select_tool=False)
        self.set_tool("single")

    def build_right(self, right):
        self.cv = tk.Canvas(right, bg="white", highlightthickness=1, highlightbackground=EDGE,
                            width=50, height=50)
        self.cv.pack(fill=tk.BOTH, expand=True, padx=4, pady=(4, 2))
        self.cv.bind("<Configure>", lambda _e: self.redraw())
        self.bind_shortcuts(self.cv)
        self.cv.bind("<Button-1>", lambda _e: setattr(self, "last_side", "right"), add="+")
        self.text = tk.Text(right, height=7, wrap="word", bg=CARD, fg=INK, relief=tk.FLAT,
                            font=("Helvetica", 10), padx=6, pady=2)
        self.text.pack(fill=tk.X, padx=4, pady=(0, 4))
        self.text.bind("<Button-1>", lambda _e: setattr(self, "last_side", "right"), add="+")
        self.text.tag_configure("best", foreground="#166534", font=("Helvetica", 10, "bold"))
        self.text.tag_configure("note", foreground="#7a5a00")

    def bind_shortcuts(self, widget):
        """Ctrl+Z / Ctrl+Y while the pointer is over this window (Command on a Mac)."""
        mods = ["Control"] + (["Command"] if self.tk.call("tk", "windowingsystem") == "aqua" else [])
        widget.bind("<Enter>", lambda _e: widget.focus_set(), add="+")
        for mod in mods:  # "break" stops the main window's own undo from also firing
            widget.bind(f"<{mod}-z>", lambda _e: (self.undo(), "break")[1])
            widget.bind(f"<{mod}-y>", lambda _e: (self.redo(), "break")[1])
            widget.bind(f"<{mod}-Z>", lambda _e: (self.redo(), "break")[1])

    # ----- tools and state -----
    def set_tool(self, tool):
        self.tool = tool
        for name, b in self.tool_buttons.items():
            b.config(bg=GOLD if name == tool else b.base)
        for el, chip in self.chips.items():
            chip.config(highlightbackground=GOLD if (tool == "atom" and el == self.element) else LABEL.get(el, INK))
        if isinstance(tool, tuple):
            side = "wedge" if tool[2] == "up" else "dash"
            self.hint.config(text=f"Click a ring carbon to add {tool[1]} (as a {side}). Click other atoms to attach it there.")
        elif tool == "atom":
            self.hint.config(text=f"Drawing with {self.element}: click an atom to change it, or drag from an atom to add one.")
        else:
            self.hint.config(text="Pick a tool, then drag or click on the ring. Wedge = toward you, dash = away. "
                                  "Right-click erases.")

    def pick_element(self, el, select_tool=True):
        self.element = el
        for name, chip in self.chips.items():
            color = LABEL.get(name, INK)
            on = name == el
            chip.config(bg=color if on else CHIP[name], fg="white" if on else color)
        if select_tool:
            self.set_tool("atom")

    def set_zoom(self, factor):
        self.zoom = min(2.5, max(0.3, self.zoom * factor))
        self.zoom_label.config(text=f"{self.zoom:.0%}")
        self.redraw()

    # ----- history -----
    def snapshot(self):
        m = self.model
        return json.dumps({"mode": self.mode, "atoms": m.atoms, "bonds": m.bonds,
                           "wedges": [[u, v, d] for (u, v), d in m.wedges.items()]})

    def record(self, before):
        if before is not None and self.snapshot() != before:
            self.undo_stack = self.undo_stack[-99:] + [before]
            self.redo_stack.clear()

    def restore(self, snap):
        data = json.loads(snap)
        self.apply_mode(data["mode"])
        m = self.model
        m.atoms, m.bonds = data["atoms"], data["bonds"]
        m.wedges = {(u, v): d for u, v, d in data["wedges"]}
        self.redraw()

    def undo(self):
        if self.undo_stack:
            self.redo_stack.append(self.snapshot())
            self.restore(self.undo_stack.pop())

    def redo(self):
        if self.redo_stack:
            self.undo_stack.append(self.snapshot())
            self.restore(self.redo_stack.pop())

    def apply_mode(self, mode):
        self.mode, self.numbers = mode, NUMBERS[mode]
        self.mode_var.set(mode)
        menu = self.example_menu["menu"]
        menu.delete(0, "end")
        for name in examples_for(mode):
            menu.add_command(label=name, command=lambda n=name: self.load_example(n))

    def set_mode(self, mode):
        self.load_example(DEFAULT_EXAMPLE[mode])

    def clear(self):
        before = self.snapshot()
        self.model.reset(self.mode)
        self.record(before)
        self.redraw()

    def load_example(self, name):
        before = self.snapshot() if hasattr(self, "text") else None
        example = EXAMPLES[name]
        self.apply_mode(example.get("mode", "cyclohexane"))
        self.model.reset(self.mode)
        for k, slot, group in example["groups"] if "groups" in example else []:
            self.model.attach_group(k, group, slot)
        self.record(before)
        self.redraw()

    def toggle_rs(self):
        self.show_rs = not self.show_rs
        self.rs_button.config(bg=GOLD if self.show_rs else self.rs_button.base)
        self.redraw()

    def ring_badge(self, canvas, x, y, label, size):
        """Dashed ring round a stereocenter with its R/S letter beside it."""
        color = stereochemistry.COLORS.get(label, PURPLE)
        canvas.create_oval(x - size, y - size, x + size, y + size, outline=color, width=2,
                           dash=(3, 2) if label == "?" else ())
        bx, by = x + size * 1.15, y - size * 1.15
        canvas.create_oval(bx - 9, by - 9, bx + 9, by + 9, fill="white", outline=color, width=2)
        canvas.create_text(bx, by, text=label, fill=color, font=("Helvetica", 11, "bold"))

    def report(self):
        """Show why the last action was refused, if it was."""
        if self.model.error:
            self.hint.config(text=self.model.error)
            self.model.error = None

    # ----- mouse handling on the drawing area -----
    def to_model(self, x, y):
        return (x - self.flat.winfo_width() / 2) / self.zoom, (y - self.flat.winfo_height() / 2) / self.zoom

    def tolerance(self):
        return 15 / self.zoom

    def erase_at(self, x, y):
        m = self.model
        atom = m.find_atom(x, y, self.tolerance())
        if atom is not None and atom >= 6:
            m.delete_atoms({atom})
        elif atom is None:
            bond = m.find_bond(x, y, 7 / self.zoom)
            if bond is not None:
                m.delete_bond(bond)
        self.redraw()

    def right_click(self, e):
        before = self.snapshot()
        self.erase_at(*self.to_model(e.x, e.y))
        self.record(before)

    def press(self, e):
        x, y = self.to_model(e.x, e.y)
        self.before = self.snapshot()
        self.flat.focus_set()
        self.start, self.moved = (x, y), False
        self.start_atom = self.model.find_atom(x, y, self.tolerance())
        tool = self.tool
        if tool == "erase":
            self.erase_at(x, y)
            self.start = None
        elif isinstance(tool, tuple):
            if self.start_atom is not None:
                self.model.attach_group(self.start_atom, tool[1], tool[2])
            self.start = None
            self.redraw()
        elif isinstance(tool, str) and tool.startswith("ring"):
            sides = 6 if tool == "ringB" else int(tool[4:])
            self.model.place_ring(sides, tool == "ringB", (x, y), self.start_atom)
            self.start = None
            self.redraw()

    def drag(self, e):
        if self.start is None:
            return
        x, y = self.to_model(e.x, e.y)
        if self.tool == "erase":
            self.erase_at(x, y)
            return
        if math.hypot(x - self.start[0], y - self.start[1]) > 6 / self.zoom:
            self.moved = True
        self.redraw()
        if not self.moved:
            return
        start = self.model.pos(self.start_atom) if self.start_atom is not None else self.start
        sx, sy = self.screen(*start)
        if self.tool == "chain":
            pts = [start] + self.model.chain_points(start, (x, y))
            self.flat.create_line(*[v for p in pts for v in self.screen(*p)], width=2, fill="#3b6cf6")
            ex, ey = self.screen(*pts[-1])
            self.flat.create_text(ex + 14, ey - 14, anchor="w", fill="#1d4ed8",
                                  font=("Helvetica", 13, "bold"), text=f"+{len(pts) - 1} C")
        elif self.tool in ("single", "double", "triple", "wedge", "dash", "atom"):
            self.flat.create_line(sx, sy, *self.screen(*self.drag_end(x, y)), width=2, fill="#3b6cf6", dash=(4, 3))

    def drag_end(self, x, y):
        end = self.model.find_atom(x, y, self.tolerance())
        if end is not None:
            return self.model.pos(end)
        sx, sy = self.model.pos(self.start_atom) if self.start_atom is not None else self.start
        angle = round(math.atan2(y - sy, x - sx) / (math.pi / 6)) * (math.pi / 6)
        return sx + BOND * math.cos(angle), sy + BOND * math.sin(angle)

    def release(self, e):
        try:
            self.finish_release(e)
        finally:  # one undo step per mouse action, and say so if something was refused
            self.record(self.before)
            self.before = None
            self.redraw()
            self.report()

    def finish_release(self, e):
        if self.start is None:
            return
        x, y = self.to_model(e.x, e.y)
        tool, m, start, hit = self.tool, self.model, self.start, self.start_atom
        self.start = None
        order = {"single": 1, "double": 2, "triple": 3, "wedge": 1, "dash": 1, "atom": 1}.get(tool)
        style = {"wedge": "up", "dash": "down"}.get(tool)
        if tool == "chain":
            if self.moved:
                m.add_chain(hit, start, (x, y))
        elif order and self.moved:
            m.connect(hit, start, m.find_atom(x, y, self.tolerance()), (x, y), order, style, self.element)
        elif order and hit is not None:  # a click on an atom
            if tool == "atom":
                m.set_element(hit, self.element)
            else:
                m.connect(hit, start, None, self.free_point(hit), order, style, self.element)
        elif order and tool != "atom":  # a click on a bond changes it
            bond = m.find_bond(x, y, 7 / self.zoom)
            if bond is not None and not m.is_ring_bond(bond):
                u, v, _ = m.bonds[bond]
                m.restyle(u, v, order, style)
        self.redraw()

    def free_point(self, i):
        x, y = self.model.pos(i)
        angle = self.model.free_direction(i)
        return x + BOND * math.cos(angle), y + BOND * math.sin(angle)

    # ----- drawing the left side -----
    def screen(self, x, y):
        return self.flat.winfo_width() / 2 + x * self.zoom, self.flat.winfo_height() / 2 + y * self.zoom

    def draw_flat(self):
        c, m, z = self.flat, self.model, self.zoom
        c.delete("all")
        if c.winfo_width() < 80:
            return
        ring = [self.screen(*m.pos(k)) for k in range(6)]
        c.create_polygon(*[v for p in ring for v in p], fill="#f7f4fc", outline="")
        c.create_text(8, 8, anchor="nw", text="viewed from above", fill=GREY,
                      font=("Helvetica", 9, "italic"))
        labels = {i: m.label(i) for i in range(len(m.atoms))}
        for u, v, order in m.bonds:
            self.draw_bond(u, v, order, labels)
        font = ("Helvetica", max(8, int(13 * z)), "bold")
        for i, text in labels.items():
            if text:
                x, y = self.screen(*m.pos(i))
                c.create_text(x, y, text=text, font=font, fill=LABEL.get(m.atoms[i]["el"], INK))
        for center in self.centers:
            x, y = self.screen(*m.pos(center["atom"]))
            self.ring_badge(c, x, y, center["label"], max(11, 15 * z))
        for k in range(6):
            if not self.numbers[k]:
                continue
            x, y = self.screen(*m.pos(k))
            cx, cy = self.screen(0, 0)
            length = math.hypot(cx - x, cy - y) or 1
            c.create_text(x + (cx - x) / length * 17 * z, y + (cy - y) / length * 17 * z, text=self.numbers[k],
                          fill=PURPLE, font=("Helvetica", max(7, int(9 * z)), "bold"))

    def draw_bond(self, u, v, order, labels):
        c, m, z = self.flat, self.model, self.zoom
        (x1, y1), (x2, y2) = self.screen(*m.pos(u)), self.screen(*m.pos(v))
        dx, dy = x2 - x1, y2 - y1
        length = math.hypot(dx, dy) or 1
        ux, uy = dx / length, dy / length
        gap = lambda i: (max(9, 4.5 * len(labels[i])) + 3) * z if labels[i] else 0
        x1, y1, x2, y2 = x1 + ux * gap(u), y1 + uy * gap(u), x2 - ux * gap(v), y2 - uy * gap(v)
        nx, ny = -uy, ux
        key = (u, v) if (u, v) in m.wedges else (v, u) if (v, u) in m.wedges else None
        if key and order == 1:  # narrow end sits on key[0]
            style = m.wedges[key]
            if key[0] == v:
                x1, y1, x2, y2 = x2, y2, x1, y1
            w = 6 * z
            if style == "up":
                c.create_polygon(x1, y1, x2 + nx * w, y2 + ny * w, x2 - nx * w, y2 - ny * w, fill=INK)
            else:
                for i in range(1, 9):
                    t = i / 8
                    px, py = x1 + (x2 - x1) * t, y1 + (y2 - y1) * t
                    c.create_line(px + nx * w * t, py + ny * w * t, px - nx * w * t, py - ny * w * t, width=2)
            return
        thick = u < 6 and v < 6
        offsets = {1: [0], 2: [-3, 3], 3: [-5, 0, 5]}[order]
        for off in offsets:
            c.create_line(x1 + nx * off * z, y1 + ny * off * z, x2 + nx * off * z, y2 + ny * off * z,
                          width=(4 if thick else 2.5) * max(z, 0.6), fill=INK, capstyle=tk.ROUND)

    # ----- the right side: the conformations -----
    def stub(self, k, slot, layout, kind):
        """(bond vector, role) for the group in this slot, with y pointing up."""
        a = layout[1][k]
        if kind == "boat":
            vec = a["high"] if slot == "up" else a["low"]
            other = a["low"] if slot == "up" else a["high"]
            return vec, ("axial" if abs(vec[1]) > abs(other[1]) else "equatorial")
        axial = (slot == "up") == a["up_atom"]
        return (a["axial"], "axial") if axial else (a["equatorial"], "equatorial")

    def draw_conformers(self, result):
        c = self.cv
        c.delete("all")
        w, h = c.winfo_width(), c.winfo_height()
        if w < 120 or h < 100:
            return
        atoms = [a["el"] for a in self.model.atoms[:6]]
        cells = [("Chair 1", chair_layout(False), "chair", False),
                 ("Chair 2 (ring flip)", chair_layout(True), "chair", True),
                 ("Boat", boat_layout(), "boat", False)]
        cw = w / 3
        top, bottom = 46, 34
        scale = 1e9
        for _, layout, kind, _ in cells:  # one scale so the three drawings stay comparable
            xs, ys = [p[0] for p in layout[0]], [p[1] for p in layout[0]]
            for k in range(6):
                for slot in ("up", "down"):
                    vec, _ = self.stub(k, slot, layout, kind)
                    xs.append(layout[0][k][0] + vec[0] * 1.1)
                    ys.append(layout[0][k][1] + vec[1] * 1.1)
            scale = min(scale, (cw - 20) / (max(xs) - min(xs)), (h - top - bottom - 10) / (max(ys) - min(ys)))
        c.create_text(8, 8, anchor="nw", text="● axial", fill=AXIAL, font=("Helvetica", 9, "bold"))
        c.create_text(62, 8, anchor="nw", text="● equatorial", fill=EQUATORIAL, font=("Helvetica", 9, "bold"))
        for n, (title, layout, kind, flip) in enumerate(cells):
            pts = layout[0]
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            for k in range(6):
                for slot in ("up", "down"):
                    vec, _ = self.stub(k, slot, layout, kind)
                    xs.append(pts[k][0] + vec[0] * 1.1)
                    ys.append(pts[k][1] + vec[1] * 1.1)
            ox = n * cw + cw / 2 - (max(xs) + min(xs)) / 2 * scale
            oy = top + (h - top - bottom) / 2 + (max(ys) + min(ys)) / 2 * scale

            def to_screen(p, ox=ox, oy=oy):
                return ox + p[0] * scale, oy - p[1] * scale

            if kind == "chair" and result["stable"] == int(flip):
                c.create_rectangle(n * cw + 4, top - 4, (n + 1) * cw - 4, h - bottom + 22,
                                   outline=GOLD, width=4)
            c.create_text(n * cw + cw / 2, 30, text=title, font=("Helvetica", 11, "bold"), fill=PURPLE)
            slot_of = (lambda k: SIGMA[k]) if flip else (lambda k: k)
            for k in range(6):  # ring bonds; the front edge is drawn thicker
                j = (k + 1) % 6
                thick = {slot_of(k), slot_of(j)} in ({0, 5}, {5, 4}, {4, 3})
                c.create_line(*to_screen(pts[k]), *to_screen(pts[j]), width=5 if thick else 2,
                              fill=INK, capstyle=tk.ROUND)
            for k in range(6):
                x, y = to_screen(pts[k])
                if atoms[k] != "C":
                    c.create_oval(x - 10, y - 10, x + 10, y + 10, fill="white", outline="white")
                    c.create_text(x, y, text=self.model.label(k) or atoms[k],
                                  font=("Helvetica", 11, "bold"), fill=LABEL.get(atoms[k], INK))
                    continue
                for slot in ("up", "down"):
                    vec, role = self.stub(k, slot, layout, kind)
                    ex, ey = to_screen((pts[k][0] + vec[0], pts[k][1] + vec[1]))
                    entry = self.subs[k][slot]
                    color = AXIAL if role == "axial" else EQUATORIAL
                    c.create_line(x, y, ex, ey, width=3 if entry else 1, fill=color if entry else "#c9ccd3")
                    length = math.hypot(ex - x, ey - y) or 1
                    label = entry[0] if entry else "H"
                    run = (ex - x) / length  # longer labels move out so they clear the ring
                    lx, ly = ex + run * (7 + 3.6 * len(label) * abs(run)), ey + (ey - y) / length * 9
                    c.create_text(lx, ly, text=label, fill=color if entry else GREY,
                                  font=("Helvetica", 12, "bold") if entry else ("Helvetica", 8))
            mx, my = to_screen((sum(p[0] for p in pts) / 6, sum(p[1] for p in pts) / 6))
            for k in range(6):  # position numbers match the flat ring
                if not self.numbers[k]:
                    continue
                x, y = to_screen(pts[k])
                length = math.hypot(mx - x, my - y) or 1
                bx, by = x + (mx - x) / length * 13, y + (my - y) / length * 13
                c.create_oval(bx - 7, by - 7, bx + 7, by + 7, fill="white", outline=EDGE)
                c.create_text(bx, by, text=self.numbers[k], fill=PURPLE, font=("Helvetica", 8, "bold"))
            for center in self.centers:  # R/S is the same in every conformation
                if center["atom"] < 6:
                    x, y = to_screen(pts[center["atom"]])
                    self.ring_badge(c, x, y, center["label"], 15)
            if kind == "chair":
                energy = result["energy"][int(flip)]
                note = f"axial strain {energy:.2f} kcal/mol"
                if result["stable"] == int(flip):
                    note += "  ★ more stable"
                color = "#166534" if result["stable"] == int(flip) else INK
            else:
                note, color = f"≈ +{BOAT_ABOVE_CHAIR} kcal/mol above the chair", INK
            c.create_text(n * cw + cw / 2, h - 12, text=note, fill=color, font=("Helvetica", 9, "bold"))

    def summary(self, result):
        t = self.text
        t.config(state=tk.NORMAL)
        t.delete("1.0", tk.END)
        for n in (0, 1):
            groups = result["groups"][n]
            listing = ", ".join(f"{g} on C{self.numbers[p - 1]} ({'?' if a is None else a})" for p, g, a in groups) \
                or "none (all axial positions are H)"
            t.insert(tk.END, f"Chair {n + 1}: axial groups: {listing}. Total {result['energy'][n]:.2f} kcal/mol.\n")
        if result["stable"] is None:
            t.insert(tk.END, "The two chairs are equal in energy by A-values, so both are equally populated.\n", "best")
        else:
            t.insert(tk.END, f"Chair {result['stable'] + 1} is more stable by {result['diff']:.2f} kcal/mol "
                     f"(about {result['major'] * 100:.0f}% : {100 - result['major'] * 100:.0f}% at 25 °C).\n", "best")
        if any(result["syn"]):
            which = " and ".join(str(i + 1) for i in (0, 1) if result["syn"][i])
            t.insert(tk.END, f"Chair {which} has two axial groups on the same face (1,3-diaxial). "
                     "That extra strain is not in the A-value sum, so the real preference may be larger.\n", "note")
        if self.mode != "cyclohexane":
            t.insert(tk.END, "Sugars: A-values ignore the anomeric effect (which favours an axial OH on C1) and "
                     "hydrogen bonding, so treat this as a guide.\n", "note")
        elif any(self.model.atoms[k]["el"] != "C" for k in range(6)):
            t.insert(tk.END, "A-values are for cyclohexane; a ring heteroatom changes them, so treat this as a guide.\n", "note")
        if self.show_rs:
            if not self.centers:
                t.insert(tk.END, "R/S: no stereocenters in this drawing.\n", "note")
            else:
                names = [f"{'C' + self.numbers[c['atom']] if c['atom'] < 6 else 'atom ' + str(c['atom'] + 1)}: {c['label']}"
                         for c in self.centers]
                t.insert(tk.END, "R/S: " + ", ".join(names) + ". Ring flips don't change R/S.\n", "best")
                if any(c["label"] == "?" for c in self.centers):
                    t.insert(tk.END, "A ? means that carbon has no wedge or dash, so its R/S isn't set.\n", "note")
        for note in self.notes:
            t.insert(tk.END, note + "\n", "note")
        t.insert(tk.END, f"Boat: about {BOAT_ABOVE_CHAIR} kcal/mol above the chair (twist-boat about "
                 f"{TWIST_BOAT_ABOVE_CHAIR}); it is a transition state, not a stable shape.")
        t.config(state=tk.DISABLED)

    def redraw(self):
        if not hasattr(self, "text"):
            return
        self.subs, self.notes = self.model.read_groups()
        self.centers = self.model.stereocenters() if self.show_rs else []
        result = analyze([a["el"] for a in self.model.atoms[:6]], self.subs)
        self.draw_flat()
        self.draw_conformers(result)
        self.summary(result)

    # ----- pictures -----
    def save_picture(self, side):
        path = filedialog.asksaveasfilename(defaultextension=".png",
                                            filetypes=[("PNG", "*.png"), ("JPEG", "*.jpg")],
                                            initialfile=f"chair_{side}.png")
        if not path:
            return
        try:
            image = canvas_image(self.flat) if side == "left" else self.right_image()
            image.convert("RGB").save(path)
            self.hint.config(text=f"Saved {path}")
        except Exception as exc:
            self.hint.config(text=f"Save failed: {exc}")

    def right_image(self):
        """The conformations plus the written summary underneath."""
        from PIL import Image, ImageDraw, ImageFont
        base = canvas_image(self.cv)
        font = ImageFont.load_default()
        for name in ("arial.ttf", "DejaVuSans.ttf", "/Library/Fonts/Arial Unicode.ttf"):
            try:
                font = ImageFont.truetype(name, 24)
                break
            except OSError:
                pass
        scratch = ImageDraw.Draw(Image.new("RGB", (1, 1)))
        lines = []
        for paragraph in self.text.get("1.0", "end-1c").splitlines():
            line = ""
            for word in paragraph.split():
                trial = (line + " " + word).strip()
                if line and scratch.textlength(trial, font=font) > base.width - 30:
                    lines.append(line)
                    line = word
                else:
                    line = trial
            lines.append(line)
        image = Image.new("RGB", (base.width, base.height + 34 * len(lines) + 20), "white")
        image.paste(base, (0, 0))
        draw = ImageDraw.Draw(image)
        for n, line in enumerate(lines):
            draw.text((15, base.height + 10 + 34 * n), line, fill=INK, font=font)
        return image
