"""Run this file: the window, toolbars and everything shared."""
import importlib
import json
import math
import os
import site
import subprocess
import sys
import tkinter as tk
from tkinter import filedialog
from tkinter import messagebox
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from engines import aromaticity
from engines import stereochemistry
from ui.panels import conformers
from ui.panels.acid_base import AcidBasePanel
from ui.panels.chem_calculators import ChemCalculatorsPanel
from engines.naming import NameLookup
from ui.theme import ELEMENTS
from ui.theme import INK
from ui.theme import LABEL
from ui.theme import BOND_TYPES
from ui.theme import BOND_PX
from ui.theme import PURPLE
from ui.theme import GOLD
from ui.theme import HOVER
from ui.theme import BAR
from ui.theme import CARD
from ui.theme import EDGE
from ui.theme import CHIP
from ui.theme import TIPS
from ui.theme import AUTO_H
from ui.theme import UI_FONT
from ui.theme import PRESETS
from ui.theme import canvas_image
from ui.editor2d import Editor2DBase, Editor2DTools, Editor2DStudio
from ui.dialogs.disclaimer import show_review
from ui.editor_extras import Editor2DExtras
from ui.viewer3d import Viewer3DBase, Viewer3DTools, Viewer3DStudio, turn


class MolSketcher(Editor2DBase, Viewer3DBase):
    def __init__(self, root):
        self.root = root
        root.title("Molecule Sketcher")
        root.geometry("1280x720")
        root.configure(bg="white")

        self.atoms, self.bonds = [], []
        self.sel_bond = None
        self.selected = self.hover = self.job = self.mol3d = None
        self.element = "C"
        self.undo_stack, self.redo_stack = [], []
        self.listeners = []  # told about every edit to the drawing
        self.split_before_widening = None
        self.rot = np.eye(3)
        self.zoom = 1.0
        self.drag = (0, 0)
        self.show_h = tk.BooleanVar(value=True)

        self.build_ui()

        self.c2d.bind("<Button-1>", self.left_click)
        for seq in ("<Button-2>", "<Button-3>"):
            self.c2d.bind(seq, self.right_click)
        self.c2d.bind("<Motion>", self.motion)
        self.c2d.bind("<Configure>", self.keep_centred)
        self.c3d.bind("<ButtonPress-1>", lambda e: setattr(self, "drag", (e.x, e.y)))
        self.c3d.bind("<B1-Motion>", self.rotate)
        self.c3d.bind("<MouseWheel>", lambda e: self.scale_3d(1.1 if e.delta > 0 else 0.9))
        self.c3d.bind("<Button-4>", lambda _e: self.scale_3d(1.1))  # Linux wheel
        self.c3d.bind("<Button-5>", lambda _e: self.scale_3d(0.9))
        self.c3d.bind("<Configure>", lambda _e: self.draw_3d())

        mods = ["Control"]
        if root.tk.call("tk", "windowingsystem") == "aqua":
            mods.append("Command")
        for m in mods:
            self.shortcut(f"<{m}-z>", self.undo)
            self.shortcut(f"<{m}-y>", self.redo)
        self.shortcut("<e>", self.next_element)
        for order in (1, 2, 3):
            self.shortcut(f"<Key-{order}>", lambda o=order: self.set_bond(o))

        self.set_element("C")
        root.update()
        self.load_smiles(PRESETS["Aspirin"])
        self.undo_stack.clear()

    def shortcut(self, seq, fn):
        # Don't fire while typing in the SMILES box
        self.root.bind(seq, lambda e: None if isinstance(e.widget, (tk.Entry, tk.Text)) else fn())

    def set_element(self, el):
        self.element = el
        for name, b in self.el_buttons.items():
            color = LABEL.get(name, INK)
            on = name == el  # the chosen atom is filled with its own colour
            b.config(bg=color if on else CHIP[name], fg="white" if on else color,
                     highlightbackground=GOLD if on else color)
        if el not in self.el_buttons:
            self.status.config(text=f"Drawing with {el}.")

    def next_element(self):
        i = ELEMENTS.index(self.element) + 1 if self.element in ELEMENTS else 0
        self.set_element(ELEMENTS[i % len(ELEMENTS)])

    def periodic_table(self):
        if getattr(self, "popout", None):  # second click on the icon closes it
            self.close_table()
            return
        from ui.panels.ptable import SERIES, category  # same colours as the big table
        table = Chem.GetPeriodicTable()
        win = self.popout = tk.Frame(self.root, bg=CARD, highlightthickness=3,
                                     highlightbackground=PURPLE, highlightcolor=PURPLE)

        head = tk.Frame(win, bg=PURPLE)
        head.pack(fill=tk.X)
        title = tk.Label(head, text="Choose an element", bg=PURPLE, fg="white",
                         font=("Helvetica", 12, "bold"), pady=5)
        title.pack(side=tk.LEFT, padx=8)
        shut = tk.Label(head, text="✕", bg=PURPLE, fg=GOLD, cursor="hand2",
                        font=("Helvetica", 13, "bold"), padx=10)
        shut.pack(side=tk.RIGHT)
        shut.bind("<Button-1>", lambda _e: self.close_table())
        tk.Frame(win, bg=GOLD, height=3).pack(fill=tk.X)
        grid = tk.Frame(win, bg=CARD, padx=8, pady=8)
        grid.pack()

        def pick(symbol):
            self.set_element(symbol)
            self.close_table()

        starts = (1, 3, 11, 19, 37, 55, 87, 119)
        for z in range(1, 119):
            period = next(i for i in range(7) if starts[i] <= z < starts[i + 1])
            offset = z - starts[period]
            row = period
            if period == 0:
                col = 0 if z == 1 else 17
            elif period in (1, 2):
                col = offset if offset < 2 else offset + 10
            elif period in (3, 4):
                col = offset
            elif offset < 2:
                col = offset
            elif offset <= 16:  # lanthanoids and actinoids sit underneath
                row, col = period + 3, offset
            else:
                col = offset - 14
            symbol = table.GetElementSymbol(z)
            color = SERIES[category(z)]
            chosen = symbol == self.element
            chip = tk.Label(grid, text=symbol, width=3, pady=3, cursor="hand2",
                            bg=PURPLE if chosen else color, fg="white" if chosen else "#111111",
                            font=("Helvetica", 11, "bold"), highlightthickness=2,
                            highlightbackground=EDGE, highlightcolor=EDGE)
            chip.grid(row=row, column=col, padx=1, pady=1)

            def enter(_e, chip=chip, z=z):
                chip.config(highlightbackground=PURPLE)
                title.config(text=f"{z}  {table.GetElementName(z)}")

            chip.bind("<Enter>", enter)
            chip.bind("<Leave>", lambda _e, chip=chip: chip.config(highlightbackground=EDGE))
            chip.bind("<Button-1>", lambda _e, x=symbol: pick(x))
        grid.grid_rowconfigure(7, minsize=10)
        win.place(relx=0.5, y=50, anchor="n")  # always fully visible
        win.lift()
        self.root.bind("<Escape>", lambda _e: self.close_table())

    def close_table(self):
        if getattr(self, "popout", None):
            self.popout.destroy()
            self.popout = None

    # ---------- history ----------
    def snapshot(self):
        return json.dumps([self.atoms, self.bonds, self.notes,
                           [[u, v, d] for (u, v), d in self.wedges.items()]])

    def push_undo(self):
        self.undo_stack = self.undo_stack[-79:] + [self.snapshot()]
        self.redo_stack.clear()

    def step(self, source, dest):
        if source:
            dest.append(self.snapshot())
            self.atoms, self.bonds, self.notes, w = json.loads(source.pop())
            self.wedges = {(u, v): d for u, v, d in w}
            self.picked = set()
            self.selected = self.hover = self.sel_bond = None
            self.changed()

    def undo(self):
        self.step(self.undo_stack, self.redo_stack)

    def redo(self):
        self.step(self.redo_stack, self.undo_stack)

    def clear(self):
        self.push_undo()
        self.atoms, self.bonds, self.notes = [], [], []
        self.wedges, self.picked = {}, set()
        self.selected = self.hover = self.sel_bond = None
        self.changed()

    # ---------- molecule ----------
    def to_mol(self):
        mol = Chem.RWMol()
        for a in self.atoms:
            atom = Chem.Atom(a["el"])
            atom.SetFormalCharge(a.get("q", 0))
            atom.SetNumRadicalElectrons(a.get("rad", 0))
            atom.SetNoImplicit(a["el"] not in AUTO_H)
            mol.AddAtom(atom)
        for u, v, order in self.bonds:
            mol.AddBond(u, v, BOND_TYPES[order])
        return mol.GetMol()

    def load_smiles(self, smiles=None):
        if smiles:
            self.entry.delete(0, tk.END)
            self.entry.insert(0, smiles)
        mol = Chem.MolFromSmiles(self.entry.get().strip())
        if mol is None or not mol.GetNumAtoms():
            self.status.config(text="Invalid SMILES string.")
            return
        # Benzene fix: turn aromatic (1.5) bonds into alternating single/double
        Chem.Kekulize(mol, clearAromaticFlags=True)
        rdDepictor.Compute2DCoords(mol)
        Chem.WedgeMolBonds(mol, mol.GetConformer())
        xy = mol.GetConformer().GetPositions()[:, :2]
        mid = (xy.max(axis=0) + xy.min(axis=0)) / 2
        span = np.maximum(xy.max(axis=0) - xy.min(axis=0), 1e-6)
        w, h = self.c2d.winfo_width(), self.c2d.winfo_height()
        scale = min(BOND_PX / 1.5, (w - 80) / span[0], (h - 80) / span[1])
        self.push_undo()
        self.atoms = [{"x": w / 2 + float(p[0] - mid[0]) * scale,
                       "y": h / 2 - float(p[1] - mid[1]) * scale,
                       "el": a.GetSymbol(), "q": a.GetFormalCharge(), "rad": a.GetNumRadicalElectrons()}
                      for a, p in zip(mol.GetAtoms(), xy)]
        self.bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
                       max(1, min(3, int(b.GetBondTypeAsDouble())))] for b in mol.GetBonds()]
        styles = {Chem.BondDir.BEGINWEDGE: "up", Chem.BondDir.BEGINDASH: "down"}
        self.wedges = {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()): styles[b.GetBondDir()]
                       for b in mol.GetBonds() if b.GetBondDir() in styles}
        self.notes, self.picked = [], set()
        self.selected = self.hover = self.sel_bond = None
        self.changed()

    def subscribe(self, callback):
        """Call callback() after every edit; returns a function that stops it."""
        self.listeners.append(callback)
        return lambda: callback in self.listeners and self.listeners.remove(callback)

    def changed(self):
        for callback in list(self.listeners):
            try:
                callback()
            except Exception as exc:  # a side panel must never break the editor
                print("Drawing listener failed:", exc)
        self.draw_2d()
        if self.job:
            self.root.after_cancel(self.job)
        self.job = self.root.after(250, self.build_3d)


class Sketcher(MolSketcher, Editor2DTools, Viewer3DTools):
    def __init__(self, root):
        self.notes, self.wedges, self.picked = [], {}, set()
        self.start = self.arrow_from = self.arrow_drag = None
        self.panning = False
        self.window_selected = "2d"
        self.arrow_hover = self.arrow_skip = None
        self.info = ([], {})
        self.tool = tk.StringVar(root, "Draw")
        self.ring = tk.StringVar(root, "Benzene")
        super().__init__(root)
        self.c2d.bind("<B1-Motion>", self.drag_2d)
        self.c2d.bind("<ButtonRelease-1>", self.release)
        self.shortcut("<Delete>", lambda: self.delete(self.picked))
        self.shortcut("<BackSpace>", lambda: self.delete(self.picked))

    def set_element(self, el):
        self.tool.set("Draw")
        super().set_element(el)

    def stereo_marks(self):
        """Wedges and dashes, including the hidden ones that chair and boat shapes carry."""
        marks = dict(self.wedges)
        for s, atom in enumerate(self.atoms):
            if not atom.get("face"):
                continue
            for u, v, _ in self.bonds:
                if s in (u, v):
                    r = v if u == s else u
                    ring = self.atoms[r]
                    if "fx" in ring and "face" not in ring and (r, s) not in marks and (s, r) not in marks:
                        marks[(r, s)] = atom["face"]
        return marks

    def apply_stereo(self, mol):
        marks = self.stereo_marks()
        n = mol.GetNumAtoms()

        def positions(flat):
            conf = Chem.Conformer(n)
            conf.Set3D(False)
            for i, a in enumerate(self.atoms):
                x, y = (a["fx"], a["fy"]) if flat and "fx" in a else (a["x"], a["y"])
                conf.SetAtomPosition(i, (x / BOND_PX, -y / BOND_PX, 0))
            return conf

        for (u, v), style in marks.items():
            bond = mol.GetBondBetweenAtoms(u, v)
            if bond and bond.GetBeginAtomIdx() == u:
                bond.SetBondDir(Chem.BondDir.BEGINWEDGE if style == "up"
                                else Chem.BondDir.BEGINDASH)
        mol.AddConformer(positions(False))
        Chem.AssignChiralTypesFromBondDirs(mol)
        # chair and boat shapes are perspective drawings: read their ring carbons from the
        # top-view layout they carry, and everything else from the drawing itself
        top_view = [i for i, a in enumerate(self.atoms) if "fx" in a and "face" not in a]
        if top_view:
            tags = [atom.GetChiralTag() for atom in mol.GetAtoms()]
            mol.RemoveAllConformers()
            mol.AddConformer(positions(True))
            Chem.AssignChiralTypesFromBondDirs(mol)
            for i, atom in enumerate(mol.GetAtoms()):
                if i not in top_view:
                    atom.SetChiralTag(tags[i])
            mol.RemoveAllConformers()
            mol.AddConformer(positions(False))
        Chem.DetectBondStereochemistry(mol)
        Chem.AssignStereochemistry(mol, force=True, cleanIt=True)

    def to_mol(self):
        flip = {frozenset(k): k for k in self.stereo_marks()}
        saved = self.bonds
        # put the narrow end of each wedge first
        self.bonds = [[*flip.get(frozenset(b[:2]), b[:2]), b[2]] for b in saved]
        mol = super().to_mol()
        self.bonds = saved
        return mol


class Studio(Editor2DExtras, Sketcher, Editor2DStudio, Viewer3DStudio):
    def __init__(self, root):
        self.style = tk.StringVar(root, "Ball & stick")
        self.axis = tk.StringVar(root, "Y")
        self.spinning = False
        self.namer = NameLookup(root, lambda: self.draw_3d())
        self.pressed, self.plain_click = None, False
        self.show_aromatic = False
        self.show_chiral = False
        self.split = 1
        self.views, self.active = [None] * 4, 0
        self.rots = [np.eye(3) for _ in range(4)]
        self.shown, self.recording = [None], False
        self.targets = [tk.BooleanVar(root, True) for _ in range(4)]
        self.editing = self.editor = None
        super().__init__(root)
        self.c3d.bind("<ButtonPress-1>", self.pick_panel, add="+")
        for seq, fn in (("<Button-1>", self.left_click), ("<B1-Motion>", self.drag_2d),
                        ("<ButtonRelease-1>", self.release), ("<Motion>", self.motion),
                        ("<Button-2>", self.right_click), ("<Button-3>", self.right_click)):
            self.c2d.bind(seq, self.zoomed(fn))
        self.c2d.bind("<MouseWheel>", lambda e: self.set_zoom(1.1 if e.delta > 0 else 1 / 1.1))
        self.c2d.bind("<Button-4>", lambda _e: self.set_zoom(1.1))
        self.c2d.bind("<Button-5>", lambda _e: self.set_zoom(1 / 1.1))

    # ---------- layout ----------
        self.setup_extras()

    def icon_button(self, parent, spec, command, tip, size=34):
        """Square button with an icon drawn on a 24 x 24 grid."""
        base = parent.cget("bg")
        b = tk.Canvas(parent, width=size, height=size, bg=base, highlightthickness=1,
                      highlightbackground=EDGE, highlightcolor=EDGE, cursor="hand2")
        b.base = base
        k, off = (size - 8) / 24, 4
        for part in spec.split(";"):
            kind, *args = part.split()
            if kind == "t":
                b.create_text(size / 2, size / 2, text=args[0], fill=PURPLE,
                              font=("Helvetica", int(args[1]), "bold"))
                continue
            xy = [off + float(v) * k for v in args]
            if kind == "l":
                b.create_line(*xy, fill=PURPLE, width=2, capstyle=tk.ROUND)
            elif kind == "o":
                b.create_oval(*xy, outline=PURPLE, width=2)
            elif kind == "d":
                b.create_oval(*xy, outline=PURPLE, fill=PURPLE)
            else:
                b.create_polygon(*xy, outline=PURPLE, fill="", width=2)
        b.bind("<Button-1>", lambda _e: command())

        def enter(_e):
            self.status.config(text=tip)
            if b.cget("bg") == base:
                b.config(bg=HOVER)

        b.bind("<Enter>", enter)
        b.bind("<Leave>", lambda _e: b.cget("bg") == HOVER and b.config(bg=base))
        self.add_tip(b, tip)
        return b

    def add_tip(self, widget, text):
        """Show a small popup box after the mouse rests on a widget."""
        def show():
            root = self.root
            self.tip.config(text=text)
            self.tip.update_idletasks()
            x = widget.winfo_rootx() - root.winfo_rootx() + widget.winfo_width() + 6
            y = widget.winfo_rooty() - root.winfo_rooty() + 4
            if x + self.tip.winfo_reqwidth() > root.winfo_width() - 8:  # flip to the left
                x -= widget.winfo_width() + self.tip.winfo_reqwidth() + 12
            self.tip.place(x=x, y=y)
            self.tip.lift()

        def hide(_e=None):
            if self.tip_job:
                self.root.after_cancel(self.tip_job)
                self.tip_job = None
            self.tip.place_forget()

        def enter(_e):
            hide()
            self.tip_job = self.root.after(350, show)

        widget.bind("<Enter>", enter, add="+")
        widget.bind("<Leave>", hide, add="+")
        widget.bind("<Button-1>", hide, add="+")

    def ptable_icon(self, parent, command, tip):
        button_ = self.icon_button(parent, "t . 1", command, tip)
        button_.delete("all")
        layout = ((0, 8), (0, 1, 6, 7, 8), (0, 1, 6, 7, 8), range(9), range(9))
        for row, cols in enumerate(layout + ((), range(2, 9))):
            for col in cols:
                x, y = 4 + col * 3.3, 5 + row * 3.8
                color = "#b7860b" if row == 6 else PURPLE
                button_.create_rectangle(x, y, x + 2.3, y + 2.8, fill=color, outline=color)
        return button_

    def card(self, parent):
        return tk.Frame(parent, bg=CARD, highlightthickness=1,
                        highlightbackground=PURPLE, padx=3, pady=3)

    def popup(self, entries):
        menu = tk.Menu(self.root, tearoff=False)
        for label, command in entries:
            menu.add_command(label=label, command=command)
        menu.tk_popup(*self.root.winfo_pointerxy())

    def build_ui(self):
        root = self.root
        width = min(1400, int(root.winfo_screenwidth() * 0.92))
        height = min(820, int(root.winfo_screenheight() * 0.85))
        root.geometry(f"{width}x{height}")
        root.minsize(820, 620)
        self.photos, self.picture, self.stroke = {}, None, None
        self.pen_color = tk.StringVar(root, "black")
        self.arrow_color = tk.StringVar(root, "#c026d3")
        self.arrow_width = tk.IntVar(root, 2)
        self.pen_width = tk.IntVar(root, 3)
        self.canvas_size, self.view_zoom = None, 1.0
        self.ptable = None
        self.conf_panel = self.conf_sash = None
        self.calc_panel = self.acid_panel = None

        root.config(bg=CARD, highlightthickness=3, highlightbackground=PURPLE,
                    highlightcolor=PURPLE)
        self.tip = tk.Label(root, bg="#fff8e1", fg="#1c1430", font=UI_FONT, padx=6, pady=3,
                            relief=tk.SOLID, bd=1)
        self.tip_job = None
        header = tk.Frame(root, bg=PURPLE)
        header.pack(fill=tk.X)
        tk.Label(header, text="Molecule Sketcher (version 2)", bg=PURPLE, fg="white",
                 font=("Helvetica", 14, "bold")).pack(side=tk.LEFT, padx=10, pady=6)
        self.entry = tk.Entry(header, font=UI_FONT, width=12)
        tk.Label(header, text="SMILES", bg=PURPLE, fg=GOLD).pack(side=tk.LEFT, padx=(10, 4))
        for text, command in (("Add", self.add_molecule), ("Load", self.load_smiles)):
            tk.Button(header, text=text, command=command, highlightbackground=PURPLE,
                      fg=PURPLE, bg=GOLD).pack(side=tk.RIGHT, padx=4)
        self.entry.pack(side=tk.LEFT, fill=tk.X, expand=True, ipady=3)
        self.add_tip(self.entry, "Type a SMILES string, then press Load or Add")
        self.entry.bind("<Return>", lambda _e: self.load_smiles())

        tk.Frame(root, bg=GOLD, height=3).pack(fill=tk.X)
        bar = tk.Frame(root, bg=BAR, highlightthickness=1, highlightbackground=EDGE,
                       padx=4, pady=3)
        bar.pack(fill=tk.X)
        actions = (
            ("l 4 9 16 9 20 13 20 18; l 9 4 4 9 9 14", self.undo, "Undo"),
            ("l 20 9 8 9 4 13 4 18; l 15 4 20 9 15 14", self.redo, "Redo"),
            ("p 9 8 20 8 20 21 9 21; l 15 4 4 4 4 17", self.copy_selection, "Copy the selection (Ctrl+C)"),
            ("p 5 5 19 5 19 21 5 21; p 9 2 15 2 15 7 9 7; l 8 12 16 12; l 8 16 16 16", self.paste,
             "Paste at the last mouse position (Ctrl+V)"),
            ("l 6 7 8 21 16 21 18 7; l 3 7 21 7; l 9 7 9 3 15 3 15 7", self.clear, "Clear"),
            ("l 4 20 15 9; l 18 2 18 8; l 15 5 21 5", self.optimize_2d, "Tidy the 2D structure"),
            ("p 12 2 21 7 21 17 12 22 3 17 3 7; l 3 7 12 12 21 7; l 12 12 12 22",
             self.optimize_3d, "Optimize the 3D structure"),
            ("p 3 3 17 3 21 7 21 21 3 21; o 8 11 16 19", lambda: self.save(self.c2d),
             "Save 2D image"),
            ("l 12 3 12 15; l 7 10 12 15 17 10; l 4 20 20 20", lambda: self.save(self.c3d),
             "Export 3D image or file"),
            ("p 12 2 21 7 21 17 12 22 3 17 3 7; o 7 7 17 17", self.toggle_aromaticity,
             "Aromaticity: highlight rings and classify them"),
            ("l 12 3 12 21; p 12 3 4 9 12 13; p 12 13 20 17 12 21", self.toggle_chirality,
             "Chirality: find stereocenters and label R/S"),
            ("p 5 2 19 2 19 22 5 22; l 8 6 16 6; d 7 10 10 13; d 14 10 17 13; d 7 16 10 19; "
             "d 14 16 17 19", self.toggle_calculators, "Chemistry calculators (replaces the 3D side)"),
            ("l 9 3 15 3; l 10 3 10 9; l 14 3 14 9; l 10 9 4 21; l 14 9 20 21; l 4 21 20 21; l 7 15 17 15",
             self.toggle_acid_base, "Acids and bases (replaces the 3D side)"),
            (conformers.icon_spec(), self.toggle_conformers,
             "Chair conformations: ring flip, axial/equatorial and A-values"),
            ("t SMI 8", self.show_smiles, "Show the SMILES code of the selected molecule in the SMILES box"),
            ("p 2 5 22 5 22 19 2 19; l 13 5 13 19", self.toggle_3d, "Show or hide 3D"))
        for spec, command, tip in actions:
            self.icon_button(bar, spec, command, tip).pack(side=tk.LEFT, padx=2)
        self.ptable_icon(bar, self.toggle_ptable,
                         "Open or close the periodic table panel").pack(side=tk.LEFT, padx=2)
        self.icon_button(bar, "o 3 3 21 21; l 12 11 12 17; d 10.7 6 13.3 8.6", lambda: show_review(self.root),
                         "Disclaimer and About").pack(side=tk.RIGHT, padx=2)

        self.status = tk.Label(root, anchor="w", bg="#32215c", fg="white", font=UI_FONT)
        self.status.pack(side=tk.BOTTOM, fill=tk.X)
        panes = tk.Frame(root, bg=GOLD)
        panes.pack(fill=tk.BOTH, expand=True)
        panes.rowconfigure(0, weight=1)
        halves = []
        for col in (0, 1):
            panes.columnconfigure(col, weight=1, uniform="half")
            half = tk.Frame(panes, bg="white", width=100, height=100)
            half.grid(row=0, column=col, sticky="nsew", padx=(col * 2, 0))
            half.pack_propagate(False)
            halves.append(half)
        left_half, self.right_half = halves
        self.left_half = left_half
        for half in halves:  # the selected window gets a coloured border (see select_window)
            half.config(highlightthickness=3, highlightbackground="white", highlightcolor="white")
        root.bind_all("<ButtonPress-1>", self.note_click, add="+")
        for mod in ["Control"] + (["Command"] if root.tk.call("tk", "windowingsystem") == "aqua" else []):
            root.bind(f"<{mod}-s>", lambda _e: self.save_selected())
        # drag this bar to change how wide the 2D and 3D sides are
        self.split_fraction = 0.5
        self.divider = tk.Frame(panes, bg=PURPLE, width=8, cursor="sb_h_double_arrow",
                                highlightthickness=1, highlightbackground=GOLD)
        self.divider.bind("<B1-Motion>", self.drag_divider)
        self.divider.bind("<Enter>", lambda _e: self.divider.config(bg=GOLD))
        self.divider.bind("<Leave>", lambda _e: self.divider.config(bg=PURPLE))
        self.add_tip(self.divider, "Drag to resize the 2D and 3D sides")
        self.divider.place(relx=0.5, rely=0, relheight=1, anchor="n")
        self.c2d = tk.Canvas(left_half, bg="white", highlightthickness=0, width=50, height=50)
        self.c2d.pack(fill=tk.BOTH, expand=True)
        self.c3d = tk.Canvas(self.right_half, bg="#e6e0f3", highlightthickness=0,
                             width=50, height=50)
        self.c3d.pack(fill=tk.BOTH, expand=True)

        # left tool card: two columns of square icons
        tools = self.card(left_half)
        orbitals = ("s", "p", "dxy", "dxz", "dyz", "dx²−y²", "dz²", "sp", "sp2", "sp3",
                    "σ bonding", "σ* antibonding", "π bonding", "π* antibonding",
                    "s–s σ", "s–pz σ", "spⁿ–spⁿ σ", "spⁿ–s σ", "pz–pz σ", "pz–dz² σ",
                    "dz²–dz² σ", "dx²−y²–dx²−y² σ")
        items = [
            ("Pan", "p 8 22 3 14 5 12.5 8 15 8 5 10.8 5 10.8 11 11.2 2.5 14 2.5 14 11 14.6 4 17.2 4 "
                    "17.2 12 17.8 7 20.5 7 20 17 17 22"),
            ("Select", "p 5 3 19 13 12 14 9 21"),
            ("Erase", "p 3 15 13 5 20 12 12 20 8 20; l 8 10 15 17"),
            ("Draw", "l 4 20 20 4"), ("Chain", "l 2 16 7 8 12 16 17 8 22 16"),
            ("Arrow", "l 3 18 7 8 15 6 20 12; l 14 12 20 12 20 6"),
            ("=1", "l 4 20 20 4"), ("=2", "l 3 17 17 3; l 7 21 21 7"),
            ("=3", "l 2 15 15 2; l 4 20 20 4; l 9 22 22 9"),
            ("Wedge up", "p 4 20 16 3 21 8"),
            ("Wedge down", "l 6 16 8 18; l 9 12 13 16; l 12 8 17 13; l 16 4 21 9"),
            ("+ charge", "o 3 3 21 21; l 8 12 16 12; l 12 8 12 16"),
            ("- charge", "o 3 3 21 21; l 8 12 16 12"), ("Radical", "d 9 9 15 15"),
            ("Lone pair", "d 4 9 10 15; d 14 9 20 15"), ("δ+", "t δ+ 13"), ("δ-", "t δ− 13"),
            ("Text", "t A 16"), ("Pen", "p 4 20 5 15 16 4 20 8 9 19"),
            ("Brackets", "l 8 3 4 3 4 21 8 21; l 16 3 20 3 20 21 16 21"),
            ("Image", "p 3 4 21 4 21 20 3 20; l 4 18 10 11 14 16 17 13 20 17; o 14 7 17 10"),
            ("Orbitals", "o 8 1 16 12; o 8 12 16 23")]
        buttons = {}
        for i, (name, spec) in enumerate(items):
            if name.startswith("="):
                order = int(name[1])
                command = lambda o=order: self.pick_bond(o)
                word = ('single', 'double', 'triple')[order - 1]
                tip = f"Drag to draw a {word} bond, or click a bond to make it {word}"
            elif name == "Image":
                command, tip = self.insert_image, "Insert image"
            elif name == "Orbitals":
                command = lambda: self.popup([(n, lambda n=n: self.tool.set(n + " orbital"))
                                              for n in orbitals])
                tip = "Orbitals"
            else:
                command, tip = lambda n=name: self.tool.set(n), TIPS.get(name, name)
                if name == "Pen":
                    tip = "Pen (right-click for colour and size)"
            b = self.icon_button(tools, spec, command, tip)
            b.grid(row=i // 2, column=i % 2, padx=1, pady=1)
            buttons[name] = b
        pen_menu = [(c, lambda c=c: self.pen_color.set(c))
                    for c in ("black", "red", "blue", "green", "orange", "purple")]
        pen_menu += [(f"Size {n}", lambda n=n: self.pen_width.set(n)) for n in (1, 3, 5, 8)]
        arrow_menu = [(name, lambda v=v: self.arrow_color.set(v)) for name, v in (
            ("Pink", "#c026d3"), ("Black", "black"), ("Red", "red"), ("Blue", "blue"),
            ("Green", "green"), ("Orange", "orange"), ("Purple", "purple"))]
        arrow_menu += [(f"Size {n}", lambda n=n: self.arrow_width.set(n)) for n in (1, 2, 3, 5, 8)]
        for seq in ("<Button-2>", "<Button-3>"):
            buttons["Pen"].bind(seq, lambda _e: self.popup(pen_menu))
            buttons["Arrow"].bind(seq, lambda _e: self.popup(arrow_menu))
        tools.place(in_=self.c2d, x=8, y=8)

        def highlight(*_):
            tool = self.tool.get()
            for name, b in buttons.items():
                on = (name == tool or (name == "Orbitals" and "orbital" in tool)
                      or (name.startswith("=") and tool == "bond" + name[1]))
                b.config(bg=GOLD if on else b.base)

        self.tool.trace_add("write", highlight)
        highlight()

        atoms = self.card(left_half)
        tk.Label(atoms, text="Atoms", bg=PURPLE, fg="white",
                 font=("Helvetica", 10, "bold")).pack(fill=tk.X, pady=(0, 3))
        self.el_buttons = {}
        for el in ELEMENTS:
            color = LABEL.get(el, INK)
            b = tk.Label(atoms, text=el, width=3, pady=1, bg=CHIP[el], fg=color, cursor="hand2",
                         font=("Helvetica", 12, "bold"), highlightthickness=2,
                         highlightbackground=color, highlightcolor=color)
            b.bind("<Button-1>", lambda _e, x=el: self.set_element(x))
            b.pack(pady=2, padx=2)
            self.el_buttons[el] = b
            self.add_tip(b, f"Draw with {el}")
        self.icon_button(atoms, "l 12 13 12 5; l 12 13 5 18; l 12 13 19 18; d 9 2 15 8; d 2 15 8 21; d 16 15 22 21",
                         self.group_menu, "Add a functional group", 30).pack(pady=(3, 0))
        self.ptable_icon(atoms, self.periodic_table, "Open the element picker").pack(pady=(3, 0))
        atoms.place(in_=self.c2d, relx=1.0, x=-8, y=8, anchor="ne")

        rings = self.card(left_half)
        for n in ("3", "4", "5", "6", "7", "8", "Benzene"):
            sides = 6 if n == "Benzene" else int(n)
            spec = "p " + " ".join(
                f"{12 + 10 * math.sin(math.tau * i / sides):.1f} "
                f"{12 - 10 * math.cos(math.tau * i / sides):.1f}" for i in range(sides))
            if n == "Benzene":
                spec += "; o 7 7 17 17"

            def pick(n=n):
                self.ring.set(n)
                self.tool.set("Ring")

            self.icon_button(rings, spec, pick, f"Ring: {n}", 30).pack(side=tk.LEFT)
        for n, tip in conformers.KINDS.items():
            def pick_shape(n=n):
                self.ring.set(n)
                self.tool.set("Ring")

            self.icon_button(rings, conformers.ring_icon(n), pick_shape, tip, 30).pack(side=tk.LEFT)
        rings.place(in_=self.c2d, x=8, rely=1.0, y=-8, anchor="sw")

        zoom = self.card(left_half)
        self.icon_button(zoom, "l 5 12 19 12", lambda: self.set_zoom(1 / 1.2), "Zoom out",
                         30).pack(side=tk.LEFT)
        self.zoom_label = tk.Label(zoom, text="100%", width=4, bg="white", fg=PURPLE)
        self.zoom_label.pack(side=tk.LEFT)
        self.icon_button(zoom, "l 5 12 19 12; l 12 5 12 19", lambda: self.set_zoom(1.2),
                         "Zoom in", 30).pack(side=tk.LEFT)
        zoom.place(in_=self.c2d, relx=1.0, rely=1.0, x=-8, y=-8, anchor="se")

        # rotation settings popout, then the 3D button card
        options = self.card(self.right_half)
        tk.Label(options, text="Apply to panel", bg="white").pack()
        ticks = tk.Frame(options, bg="white")
        ticks.pack()
        for k, var in enumerate(self.targets):
            tk.Checkbutton(ticks, text=str(k + 1), variable=var, bg="white").pack(side=tk.LEFT)
        tk.Button(options, text="All",
                  command=lambda: [v.set(True) for v in self.targets]).pack(fill=tk.X)
        tk.Label(options, text="Degrees and axis", bg="white").pack()
        self.degrees = tk.Entry(options, width=6)
        self.degrees.insert(0, "30")
        self.degrees.pack()
        tk.OptionMenu(options, self.axis, "X", "Y", "Z", "View").pack(fill=tk.X)
        self.speed = tk.Scale(options, from_=1, to=12, orient=tk.HORIZONTAL, label="Spin speed",
                              bg="white")
        self.speed.set(3)
        self.speed.pack()
        tk.Checkbutton(options, text="Show hydrogens", variable=self.show_h,
                       command=self.draw_3d, bg="white").pack()

        def toggle_options():
            if options.winfo_manager():
                options.place_forget()
            else:
                options.place(in_=self.c3d, x=56, y=8)
                options.lift()

        views = self.card(self.right_half)
        styles = [(n, lambda n=n: (self.style.set(n), self.draw_3d()))
                  for n in ("Ball & stick", "Stick", "Line", "Spacefill")]
        panel_menu = [(f"{n} panel(s)", lambda n=n: self.set_panels(n)) for n in (1, 2, 3, 4)]
        for spec, command, tip in (
                ("l 4 6 20 6; l 4 12 20 12; l 4 18 20 18; d 7 4 11 8; d 13 10 17 14; d 8 16 12 20",
                 toggle_options, "Rotation settings"),
                ("o 3 3 21 21; d 9 9 15 15", lambda: self.popup(styles), "Display style"),
                ("p 3 3 21 3 21 21 3 21; l 12 3 12 21; l 3 12 21 12",
                 lambda: self.popup(panel_menu), "3D panels"),
                ("p 2 17 8 8 22 8 16 17", self.flatten, "Flatten"),
                ("t XY 10", lambda: self.set_view(np.eye(3)), "View XY plane"),
                ("t XZ 10", lambda: self.set_view(turn("X", 90)), "View XZ plane"),
                ("t YZ 10", lambda: self.set_view(turn("Y", -90)), "View YZ plane"),
                ("l 19 8 14 4 8 4 4 9 4 15 8 20 15 20 20 16; l 14 9 19 8 20 3",
                 self.rotate_by, "Rotate by the set degrees"),
                ("p 7 4 20 12 7 20", self.toggle_spin, "Spin on or off"),
                ("t GIF 9", self.save_gif, "Save GIF")):
            self.icon_button(views, spec, command, tip).pack(pady=1)
        views.place(in_=self.c3d, x=8, y=8)
        self.select_window("2d")

    def keep_centred(self, e):
        """Move the drawing with the centre of the 2D area when the window resizes."""
        if self.canvas_size:
            dx = (e.width - self.canvas_size[0]) / 2
            dy = (e.height - self.canvas_size[1]) / 2
            for item in self.atoms + self.notes:
                for key, d in (("x", dx), ("y", dy), ("x2", dx), ("y2", dy)):
                    if key in item:
                        item[key] += d
        self.canvas_size = (e.width, e.height)
        self.draw_2d()

    # ---------- aromaticity ----------
    def toggle_aromaticity(self):
        self.show_aromatic = not self.show_aromatic
        self.draw_2d()
        self.draw_3d()
        self.status.config(text="Aromaticity on: green aromatic, red antiaromatic, grey non-aromatic."
                           if self.show_aromatic else "Aromaticity off.")

    def rings(self):
        try:
            return aromaticity.analyze(self.to_mol())
        except Exception:  # an unfinished drawing
            return []

    # ---------- chirality ----------
    def toggle_chirality(self):
        self.show_chiral = not self.show_chiral
        self.draw_2d()
        self.draw_3d()
        if not self.show_chiral:
            self.status.config(text="Chirality off.")
            return
        mol, centers = self.stereo()
        if not centers:
            self.status.config(text="Chirality on: no stereocenters in this drawing.")
        elif any(c["label"] == "?" for c in centers):
            self.status.config(text="Chirality on. A purple ? means the center needs a "
                               "wedge or hash bond (Wedge up / Wedge down tools).")
        else:
            self.status.config(text="Chirality on: R in orange, S in blue.")

    def stereo(self):
        """(molecule with your wedges applied, list of stereocenters)."""
        key = json.dumps([self.atoms, self.bonds, [[u, v, d] for (u, v), d in self.wedges.items()]])
        if getattr(self, "stereo_key", None) == key:  # 3D redraws every frame while rotating
            return self.stereo_result
        try:
            mol = self.to_mol()
            Chem.SanitizeMol(mol)
            self.apply_stereo(mol)
            result = mol, stereochemistry.analyze(mol)
        except Exception:  # an unfinished drawing
            result = None, []
        self.stereo_key, self.stereo_result = key, result
        return result

    def side_panels(self):
        """Whatever can fill the right-hand side, keyed by name (unopened ones are None)."""
        return {"3d": self.right_half, "calc": self.calc_panel, "acid": self.acid_panel}

    def side_open(self):
        return any(f is not None and f.winfo_manager() for f in self.side_panels().values())

    def show_side(self, name):
        """Show one right-hand panel by name, or none of them."""
        panes = self.right_half.master
        for frame in self.side_panels().values():
            if frame is not None:
                frame.grid_remove()
        if name is None:
            self.divider.place_forget()
            panes.columnconfigure(1, weight=0, uniform="")
        else:
            if name == "3d":
                self.right_half.grid()
            else:
                self.side_panels()[name].grid(row=0, column=1, sticky="nsew", padx=(2, 0))
            panel = self.acid_panel
            self.widen_side(name == "acid" and panel.showing(panel.inspector), apply=False)
            self.apply_split()
        if self.window_selected in self.side_panels() and self.window_selected != name:
            self.select_window("2d")

    def widen_side(self, wide, apply=True):
        """Give the right-hand side more room, or put the divider back where it was."""
        if wide and self.split_before_widening is None:
            self.split_before_widening = self.split_fraction
            self.split_fraction = min(self.split_fraction, 0.37)
        elif not wide and self.split_before_widening is not None:
            self.split_fraction, self.split_before_widening = self.split_before_widening, None
        if apply:
            self.apply_split()

    def toggle_3d(self):
        self.show_side(None if self.right_half.winfo_manager() else "3d")

    def toggle_panel(self, name):
        frame = self.side_panels()[name]
        if frame is not None and frame.winfo_manager():
            self.show_side("3d")  # closing a panel brings 3D back
            return
        if frame is None:
            cls = {"calc": ChemCalculatorsPanel, "acid": AcidBasePanel}[name]
            extra = {"open_acid_base": self.toggle_acid_base} if name == "calc" else {"source": self}
            setattr(self, name + "_panel", cls(self.right_half.master, **extra))
        self.show_side(name)

    def toggle_calculators(self):
        self.toggle_panel("calc")

    def toggle_acid_base(self):
        self.toggle_panel("acid")

    def toggle_ptable(self, retry=True):
        if self.ptable and self.ptable.winfo_manager():
            self.close_ptable()
            return
        panes = self.right_half.master
        if self.ptable is None:
            self.status.config(text="Loading element data…")
            self.root.update_idletasks()
            try:
                from ui.panels.ptable import PeriodicPanel
                self.ptable = PeriodicPanel(self.root, self.set_element)
            except ImportError as exc:
                if retry and self.install_package("mendeleev", exc):
                    self.toggle_ptable(retry=False)
                return
            self.ptable.pack_propagate(False)
            self.ptable.config(highlightthickness=3, highlightbackground=CARD, highlightcolor=CARD)
            self.sash = tk.Frame(self.root, height=8, bg=PURPLE, cursor="sb_v_double_arrow",
                                 highlightthickness=1, highlightbackground=GOLD)
            self.sash.bind("<B1-Motion>", self.resize_ptable)
            self.sash.bind("<Enter>", lambda _e: self.sash.config(bg=GOLD))
            self.sash.bind("<Leave>", lambda _e: self.sash.config(bg=PURPLE))
            self.add_tip(self.sash, "Drag to resize the periodic table")
            self.ptable.config(height=int(self.root.winfo_height() * 0.5))
        self.close_conformers()
        # table goes along the bottom, above the status bar
        self.ptable.pack(side=tk.BOTTOM, fill=tk.X, before=panes)
        self.sash.pack(side=tk.BOTTOM, fill=tk.X, before=panes)

    def install_package(self, name, reason):
        question = (f"{reason}\n\nInstall {name} into the Python running this app?\n"
                    f"{sys.executable}")
        if not messagebox.askyesno("Missing package", question):
            return False
        self.status.config(text=f"Installing {name}. This can take a few minutes…")
        self.root.update()
        result = subprocess.run([sys.executable, "-m", "pip", "install", name],
                                capture_output=True, text=True)
        if result.returncode:
            report = (result.stderr or result.stdout)[-1200:]
            print(report)
            messagebox.showerror("Install failed", report)
            return False
        importlib.invalidate_caches()
        site.addsitedir(site.getusersitepackages())  # in case pip used the user folder
        return True

    # ---------- selected window, Ctrl+S, SMILES ----------
    def window_frames(self):
        frames = {"2d": self.left_half, "3d": self.right_half, "chair": self.conf_panel,
                  "ptable": self.ptable, "calc": self.calc_panel, "acid": self.acid_panel}
        return {k: f for k, f in frames.items() if f is not None}

    def select_window(self, name):
        self.window_selected = name
        for key, frame in self.window_frames().items():
            normal = {"chair": PURPLE, "ptable": CARD}.get(key, "white")
            colour = "#d99a00" if key == name else normal
            frame.config(highlightthickness=3, highlightbackground=colour, highlightcolor=colour)

    def note_click(self, e):
        widget = e.widget
        while widget is not None and not isinstance(widget, str):
            for name, frame in self.window_frames().items():
                if widget is frame:
                    if name != self.window_selected:
                        self.select_window(name)
                    return
            widget = getattr(widget, "master", None)

    def save_selected(self):
        """Ctrl+S: save a picture of whichever window has the highlighted border."""
        chair = self.conf_panel and self.conf_panel.winfo_manager()
        if self.window_selected == "3d":
            self.save(self.c3d)  # the file types include GIF, PDB, XYZ and more
        elif self.window_selected == "chair" and chair:
            self.conf_panel.save_picture(self.conf_panel.last_side)
        elif self.window_selected == "ptable" and self.ptable and self.ptable.winfo_manager():
            self.save(self.ptable.canvas)
        else:
            self.save(self.c2d)

    def show_smiles(self):
        mol, _ = self.stereo()
        if mol is None:
            self.status.config(text="Can't read the drawing yet, so there's no SMILES to show.")
            return
        view = self.views[self.active]
        index = next((i for i, a in enumerate(self.atoms) if a is view), None)
        if index is not None:  # the molecule shown in the active 3D panel
            ids = next(f for f in Chem.GetMolFrags(mol) if index in f)
            smiles = Chem.MolFragmentToSmiles(mol, atomsToUse=list(ids))
        else:  # nothing picked yet: everything on the canvas
            smiles = Chem.MolToSmiles(mol)
        self.entry.delete(0, tk.END)
        self.entry.insert(0, smiles)
        self.status.config(text=f"SMILES: {smiles}")

    def toggle_conformers(self):
        panes = self.right_half.master
        if self.conf_panel and self.conf_panel.winfo_manager():
            self.close_conformers()
            return
        if self.conf_panel is None:
            self.conf_panel = conformers.ConformerPanel(self.root, self.icon_button, self.add_tip)
            self.conf_panel.pack_propagate(False)
            self.conf_panel.grid_propagate(False)
            self.conf_sash = tk.Frame(self.root, height=8, bg=PURPLE, cursor="sb_v_double_arrow",
                                      highlightthickness=1, highlightbackground=GOLD)
            self.conf_sash.bind("<B1-Motion>", self.resize_conformers)
            self.conf_sash.bind("<Enter>", lambda _e: self.conf_sash.config(bg=GOLD))
            self.conf_sash.bind("<Leave>", lambda _e: self.conf_sash.config(bg=PURPLE))
            self.add_tip(self.conf_sash, "Drag to resize the chair panel")
            self.conf_panel.config(height=int(self.root.winfo_height() * 0.5))
        self.close_ptable()
        self.conf_panel.pack(side=tk.BOTTOM, fill=tk.X, before=panes)
        self.conf_sash.pack(side=tk.BOTTOM, fill=tk.X, before=panes)

    def close_conformers(self):
        if self.conf_panel and self.conf_panel.winfo_manager():
            self.conf_panel.pack_forget()
            self.conf_sash.pack_forget()
            if self.window_selected == "chair":
                self.select_window("2d")

    def close_ptable(self):
        if self.ptable and self.ptable.winfo_manager():
            self.ptable.pack_forget()
            self.sash.pack_forget()
            if self.window_selected == "ptable":
                self.select_window("2d")

    def resize_conformers(self, e):
        bottom = self.conf_panel.winfo_rooty() + self.conf_panel.winfo_height()
        limit = self.root.winfo_height() - 250
        self.conf_panel.config(height=max(320, min(limit, bottom - e.y_root)))

    def resize_ptable(self, e):
        bottom = self.ptable.winfo_rooty() + self.ptable.winfo_height()
        limit = self.root.winfo_height() - 250
        self.ptable.config(height=max(220, min(limit, bottom - e.y_root)))

    def apply_split(self, percent=None):
        panes = self.right_half.master
        left = max(1, round(self.split_fraction * 1000))
        if self.side_open():
            panes.columnconfigure(0, weight=left, uniform="half")
            panes.columnconfigure(1, weight=1000 - left, uniform="half")
            self.divider.place(relx=self.split_fraction, rely=0, relheight=1, anchor="n")
            self.divider.lift()

    def drag_divider(self, e):
        panes = self.right_half.master
        fraction = (e.x_root - panes.winfo_rootx()) / max(1, panes.winfo_width())
        self.split_fraction = min(0.8, max(0.2, fraction))
        self.apply_split()

    def add_molecule(self):
        atoms, bonds = list(self.atoms), [list(b) for b in self.bonds]
        notes, wedges = [dict(n) for n in self.notes], dict(self.wedges)
        before = self.atoms
        self.load_smiles()
        if self.atoms is before or not atoms:
            return
        n = len(atoms)
        shift = max(a["x"] for a in atoms) + 90 - min(a["x"] for a in self.atoms)
        for a in self.atoms:
            a["x"] += shift
        self.bonds = bonds + [[u + n, v + n, o] for u, v, o in self.bonds]
        self.wedges = {**wedges, **{(u + n, v + n): d for (u, v), d in self.wedges.items()}}
        self.views[self.active] = self.atoms[-1]
        self.atoms, self.notes = atoms + self.atoms, notes
        self.changed()

    # ---------- export ----------
    def save(self, canvas):
        self.commit_text()
        types = [("PNG", "*.png"), ("JPEG", "*.jpg")]
        if canvas is self.c3d:
            types += [("Spinning GIF", "*.gif"), ("SDF", "*.sdf"), ("MOL", "*.mol"), ("PDB", "*.pdb"),
                      ("XYZ", "*.xyz")]
        path = filedialog.asksaveasfilename(filetypes=types, defaultextension=".png")
        if not path:
            return
        writers = {"sdf": Chem.MolToMolFile, "mol": Chem.MolToMolFile,
                   "pdb": Chem.MolToPDBFile, "xyz": Chem.MolToXYZFile}
        kind = path.rsplit(".", 1)[-1].lower()
        if kind == "gif" and canvas is self.c3d:
            self.record_gif(path)
            return
        try:
            if kind in writers:
                writers[kind](self.mol3d, path)
            else:
                canvas_image(canvas).save(path)
            self.status.config(text=f"Saved {path}")
        except Exception as exc:
            self.status.config(text=f"Save failed: {exc}")

