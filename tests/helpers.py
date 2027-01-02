"""Plain functions shared by the tests. Fixtures are in conftest.py."""
import pathlib

from rdkit import Chem

from engines import acid_base_engine as ab

ROOT = pathlib.Path(__file__).resolve().parents[1]  # the repository folder
WORDS = {"TRadiobutton", "TButton", "Radiobutton", "Button", "Label"}


# ---------- windows ----------
def wait(root, ms=20):
    """Let the window run for a while, so delayed updates happen."""
    import tkinter as tk
    done = tk.BooleanVar(root)
    root.after(ms, lambda: done.set(True))
    root.wait_variable(done)
    root.update()


def descendants(widget):
    for child in widget.winfo_children():
        yield child
        yield from descendants(child)


def cut_off(panel):
    """(class, text) of whatever is narrower than its words or sticks out of a box around it."""
    found = []
    for widget in descendants(panel):
        if not widget.winfo_ismapped() or widget.winfo_class() not in WORDS:
            continue
        left, right, scrolls, outer = widget.winfo_rootx(), widget.winfo_rootx() + widget.winfo_width(), False, widget.master
        inside = True
        while outer is not panel.master:
            scrolls = scrolls or outer.winfo_class() == "Canvas" and bool(str(outer.cget("xscrollcommand")))
            inside = inside and left >= outer.winfo_rootx() and right <= outer.winfo_rootx() + outer.winfo_width()
            outer = outer.master
        if not scrolls and (widget.winfo_reqwidth() > widget.winfo_width() or not inside):
            found.append((widget.winfo_class(), str(widget.cget("text"))[:40]))
    return found


def overlaps(panel):
    """Pairs of visible grid neighbours that cover each other."""
    found = []
    for parent in (panel, *descendants(panel)):
        boxes = [(w, w.winfo_x(), w.winfo_y(), w.winfo_x() + w.winfo_width(), w.winfo_y() + w.winfo_height())
                 for w in parent.grid_slaves() if w.winfo_ismapped()]
        for i, (a, ax0, ay0, ax1, ay1) in enumerate(boxes):
            for b, bx0, by0, bx1, by1 in boxes[i + 1:]:
                if min(ax1, bx1) - max(ax0, bx0) > 1 and min(ay1, by1) - max(ay0, by0) > 1:
                    found.append((str(a), str(b)))
    return found


# ---------- molecules ----------
def drawing(smiles):
    """The same atom dicts and bond list the 2D editor keeps."""
    mol = Chem.MolFromSmiles(smiles)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    atoms = [{"x": 40.0 * i, "y": 0.0, "el": a.GetSymbol(), "q": a.GetFormalCharge()}
             for i, a in enumerate(mol.GetAtoms())]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())]
             for b in mol.GetBonds()]
    return atoms, bonds


def one(smiles):
    molecules = ab.analyze(*drawing(smiles))
    assert len(molecules) == 1 and not molecules[0].error, molecules
    return molecules[0]
