"""The common functional groups, shared by the conformers tab and the 2D drawer.
No tkinter in this file.
"""
import math

# Groups you can stamp onto an atom. Each atom is (element, along the bond, across it[, charge]),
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
# the common groups offered by both Add menus (alkyls and plain atoms have their own tools)
ADD_MENU = ["OH", "NH₂", "COOH", "COOCH₃", "CHO", "COCH₃", "CONH₂", "NO₂", "CN", "CF₃",
            "OCH₃", "CH₂OH", "C₆H₅"]


def place(name, x, y, angle, length):
    """Atom dicts and bonds for a group whose first atom sits at (x, y), pointing along `angle`
    (radians, screen coordinates). Atom 0 is the one to bond to the parent."""
    atoms, bonds = TEMPLATES[name]
    ux, uy = math.cos(angle), math.sin(angle)
    placed = [{"x": x + length * ((along - 1) * ux - across * uy),
               "y": y + length * ((along - 1) * uy + across * ux),
               "el": el, "q": charge[0] if charge else 0}
              for el, along, across, *charge in atoms]
    return placed, [list(bond) for bond in bonds]
