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
from tkinter import ttk
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from engines import aromaticity
from engines import stereochemistry
from ui.panels import conformers
from ui.panels.acid_base import AcidBasePanel
from ui.panels.chem_calculators import ChemCalculatorsPanel
from ui.panels.lab import LabPanel
from engines.naming import NameLookup
from ui.theme import ELEMENTS
from ui.theme import INK
from ui.theme import LABEL
from ui.theme import BOND_TYPES
from ui.theme import BOND_PX
from ui.theme import PURPLE
from ui.theme import GOLD
from ui.theme import GOLD_INK
from ui.theme import HAIRLINE
from ui.theme import HOVER
from ui.theme import ACTIVE
from ui.theme import CARD
from ui.theme import EDGE
from ui.theme import ACTIVE_EDGE
from ui.theme import MUTED
from ui.theme import STUDIO
from ui.theme import WHITE
from ui.theme import WholeScale
from ui.theme import CHIP
from ui.theme import TIPS
from ui.theme import AUTO_H
from ui.theme import UI_FONT
from ui.theme import PRESETS
from ui.theme import apply_theme
from ui.theme import canvas_image
from ui.theme import font
from ui.theme import grip
from ui.theme import hairline
from ui.theme import mark_active
from ui.editor2d import Editor2DBase, Editor2DTools, Editor2DStudio
from ui.dialogs.disclaimer import show_review
from ui.editor_extras import Editor2DExtras
from ui.widgets.timers import TimerBoard, clock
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
                     highlightbackground=color if on else CHIP[name])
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
        win = self.popout = tk.Frame(self.root, bg=WHITE, highlightthickness=1,
                                     highlightbackground=ACTIVE_EDGE, highlightcolor=ACTIVE_EDGE)

        tk.Frame(win, bg=PURPLE, height=3).pack(fill=tk.X)
        head = tk.Frame(win, bg=WHITE)
        head.pack(fill=tk.X)
        title = tk.Label(head, text="Choose an element", bg=WHITE, fg=INK,
                         font=font(12, "bold"), pady=7)
        title.pack(side=tk.LEFT, padx=12)
        shut = tk.Label(head, text="✕", bg=WHITE, fg=MUTED, cursor="hand2",
                        font=font(12), padx=12)
        shut.pack(side=tk.RIGHT)
        shut.bind("<Button-1>", lambda _e: self.close_table())
        hairline(win).pack(fill=tk.X)
        grid = tk.Frame(win, bg=WHITE, padx=12, pady=12)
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
                            bg=PURPLE if chosen else color, fg="white" if chosen else INK,
                            font=font(10, "bold"), highlightthickness=1,
                            highlightbackground=color, highlightcolor=color)
            chip.grid(row=row, column=col, padx=1, pady=1)

            def enter(_e, chip=chip, z=z):
                chip.config(highlightbackground=PURPLE)
                title.config(text=f"{z}  {table.GetElementName(z)}")

            chip.bind("<Enter>", enter)
            chip.bind("<Leave>", lambda _e, chip=chip, color=color: chip.config(highlightbackground=color))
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
        b = tk.Canvas(parent, width=size - 2, height=size - 2, bg=base, highlightthickness=1,
                      highlightbackground=base, highlightcolor=base, cursor="hand2")
        b.base = base
        k, off = (size - 10) / 24, 5
        for part in spec.split(";"):
            kind, *args = part.split()
            if kind == "t":
                b.create_text(size / 2, size / 2, text=args[0], fill=PURPLE,
                              font=font(int(args[1]), "bold"))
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
            self.tip_job = None
            if not widget.winfo_exists():  # its panel was closed while the timer ran
                return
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

    def ptable_icon(self, parent, command, tip, size=34):
        button_ = self.icon_button(parent, "t . 1", command, tip, size)
        button_.delete("all")
        layout = ((0, 8), (0, 1, 6, 7, 8), (0, 1, 6, 7, 8), range(9), range(9))
        for row, cols in enumerate(layout + ((), range(2, 9))):
            for col in cols:
                # whole pixels, so the gaps between the squares stay even
                x, y = (size - 26) // 2 + col * 3, (size - 20) // 2 + row * 3
                color = GOLD_INK if row == 6 else PURPLE
                button_.create_rectangle(x, y, x + 2, y + 2, fill=color, outline="")
        return button_

    def card(self, parent):
        return tk.Frame(parent, bg=CARD, highlightthickness=1, highlightbackground=EDGE,
                        highlightcolor=EDGE, padx=4, pady=4)

    def refresh_actions(self):
        """Tint the toolbar buttons whose overlay or panel is switched on."""
        shown = lambda frame: frame is not None and bool(frame.winfo_manager())
        on = {"aromatic": self.show_aromatic, "chiral": self.show_chiral,
              "calc": shown(self.calc_panel), "acid": shown(self.acid_panel), "lab": shown(self.lab_panel),
              "chair": shown(self.conf_panel), "ptable": shown(self.ptable),
              "3d": shown(self.right_half)}
        for key, state in on.items():
            mark_active(self.action_buttons[key], state)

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
        self.calc_panel = self.acid_panel = self.lab_panel = None

        apply_theme(root)
        root.config(bg=CARD)
        self.tip = tk.Label(root, bg=INK, fg=WHITE, font=UI_FONT, padx=8, pady=4)
        self.tip_job = None
        # app bar: a purple strip, the name, and the SMILES box
        tk.Frame(root, bg=PURPLE, height=3).pack(fill=tk.X)
        header = tk.Frame(root, bg=WHITE, padx=12, pady=6)
        header.pack(fill=tk.X)
        mark = tk.Canvas(header, width=24, height=24, bg=WHITE, highlightthickness=0)
        mark.create_polygon(12, 1, 22, 6.5, 22, 17.5, 12, 23, 2, 17.5, 2, 6.5, fill=PURPLE)
        mark.create_oval(8, 8, 16, 16, outline=GOLD, width=2)
        mark.pack(side=tk.LEFT)
        tk.Label(header, text="Molecule Sketcher", bg=WHITE, fg=INK,
                 font=font(13, "bold")).pack(side=tk.LEFT, padx=(8, 4))
        tk.Label(header, text="version 2", bg=WHITE, fg=GOLD_INK,
                 font=font(9)).pack(side=tk.LEFT, pady=(3, 0))
        self.entry = tk.Entry(header, font=UI_FONT, width=12, relief=tk.FLAT, bd=4, bg=CARD, fg=INK,
                              insertbackground=INK, selectbackground=ACTIVE, selectforeground=INK,
                              highlightthickness=1, highlightbackground=EDGE, highlightcolor=PURPLE)
        tk.Label(header, text="SMILES", bg=WHITE, fg=MUTED,
                 font=font(9, "bold")).pack(side=tk.LEFT, padx=(20, 6))
        for text, command, look in (("Add", self.add_molecule, "TButton"),
                                    ("Load", self.load_smiles, "Primary.TButton")):
            ttk.Button(header, text=text, command=command, style=look, width=6,
                       takefocus=False).pack(side=tk.RIGHT, padx=(6, 0))
        self.entry.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.add_tip(self.entry, "Type a SMILES string, then press Load or Add")
        self.entry.bind("<Return>", lambda _e: self.load_smiles())

        hairline(root, HAIRLINE).pack(fill=tk.X)
        bar = tk.Frame(root, bg=CARD, padx=8, pady=3)
        bar.pack(fill=tk.X)
        hairline(root).pack(fill=tk.X)
        # (name, icon, command, tip), grouped: history, structure, analysis, panels, export
        groups = (
            (("undo", "l 4 9 16 9 20 13 20 18; l 9 4 4 9 9 14", self.undo, "Undo"),
             ("redo", "l 20 9 8 9 4 13 4 18; l 15 4 20 9 15 14", self.redo, "Redo"),
             ("copy", "p 9 8 20 8 20 21 9 21; l 15 4 4 4 4 17", self.copy_selection,
              "Copy the selection (Ctrl+C)"),
             ("paste", "p 5 5 19 5 19 21 5 21; p 9 2 15 2 15 7 9 7; l 8 12 16 12; l 8 16 16 16", self.paste,
              "Paste at the last mouse position (Ctrl+V)"),
             ("clear", "l 6 7 8 21 16 21 18 7; l 3 7 21 7; l 9 7 9 3 15 3 15 7", self.clear, "Clear")),
            (("tidy", "l 4 20 15 9; l 18 2 18 8; l 15 5 21 5", self.optimize_2d, "Tidy the 2D structure"),
             ("optimize", "p 12 2 21 7 21 17 12 22 3 17 3 7; l 3 7 12 12 21 7; l 12 12 12 22",
              self.optimize_3d, "Optimize the 3D structure"),
             ("3d", "p 2 5 22 5 22 19 2 19; l 13 5 13 19", self.toggle_3d, "Show or hide 3D")),
            (("aromatic", "p 12 2 21 7 21 17 12 22 3 17 3 7; o 7 7 17 17", self.toggle_aromaticity,
              "Aromaticity: highlight rings and classify them"),
             ("chiral", "l 12 3 12 21; p 12 3 4 9 12 13; p 12 13 20 17 12 21", self.toggle_chirality,
              "Chirality: find stereocenters and label R/S"),
             ("smiles", "t SMI 8", self.show_smiles,
              "Show the SMILES code of the selected molecule in the SMILES box")),
            (("calc", "p 5 2 19 2 19 22 5 22; l 8 6 16 6; d 7 10 10 13; d 14 10 17 13; d 7 16 10 19; "
              "d 14 16 17 19", self.toggle_calculators, "Chemistry calculators (replaces the 3D side)"),
             ("acid", "l 9 3 15 3; l 10 3 10 9; l 14 3 14 9; l 10 9 4 21; l 14 9 20 21; l 4 21 20 21; l 7 15 17 15",
              self.toggle_acid_base, "Acids and bases (replaces the 3D side)"),
             ("lab", "l 7 2 17 2; l 9 2 9 18 10 21 12 22 14 21 15 18 15 2; l 9 12 15 12; d 11 15 13 17",
              self.toggle_lab, "Lab: bench calculators, graphs, calibration, safety and timers (replaces the 3D side)"),
             ("chair", conformers.icon_spec(), self.toggle_conformers,
              "Chair conformations: ring flip, axial/equatorial and A-values"),
             ("ptable", None, self.toggle_ptable, "Open or close the periodic table panel")),
            (("save2d", "p 3 3 17 3 21 7 21 21 3 21; o 8 11 16 19", lambda: self.save(self.c2d),
              "Save 2D image"),
             ("save3d", "l 12 3 12 15; l 7 10 12 15 17 10; l 4 20 20 20", lambda: self.save(self.c3d),
              "Export 3D image or file")))
        self.action_buttons = {}
        for n, group in enumerate(groups):
            if n:
                hairline(bar, vertical=True).pack(side=tk.LEFT, fill=tk.Y, padx=8, pady=6)
            for key, spec, command, tip in group:
                b = (self.icon_button(bar, spec, command, tip, 32) if spec
                     else self.ptable_icon(bar, command, tip, 32))
                b.pack(side=tk.LEFT, padx=1)
                self.action_buttons[key] = b
        self.icon_button(bar, "o 3 3 21 21; l 12 11 12 17; d 10.7 6 13.3 8.6", lambda: show_review(self.root),
                         "Disclaimer and About", 32).pack(side=tk.RIGHT)
        # the next timer to finish, shown whichever panel is open
        self.timers = TimerBoard(root)
        self.timer_chip = tk.Label(bar, bg=ACTIVE, fg=PURPLE, font=font(9, "bold"), padx=8, pady=3, cursor="hand2")
        self.timer_chip.bind("<Button-1>", lambda _e: self.open_timers())
        self.add_tip(self.timer_chip, "Open the timers")
        self.timers.watchers.append(self.show_timer_chip)
        root.protocol("WM_DELETE_WINDOW", self.close_app)
        if root.tk.call("tk", "windowingsystem") == "aqua":
            root.createcommand("::tk::mac::Quit", self.close_app)

        self.status = tk.Label(root, anchor="w", bg=CARD, fg=MUTED, font=UI_FONT, padx=12, pady=3)
        self.status.pack(side=tk.BOTTOM, fill=tk.X)
        hairline(root).pack(side=tk.BOTTOM, fill=tk.X)
        panes = tk.Frame(root, bg=EDGE)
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
            half.config(highlightthickness=2, highlightbackground="white", highlightcolor="white")
        root.bind_all("<ButtonPress-1>", self.note_click, add="+")
        for mod in ["Control"] + (["Command"] if root.tk.call("tk", "windowingsystem") == "aqua" else []):
            root.bind(f"<{mod}-s>", lambda _e: self.save_selected())
        # drag this bar to change how wide the 2D and 3D sides are
        self.split_fraction = 0.5
        self.divider = grip(panes, True, self.drag_divider)
        self.add_tip(self.divider, "Drag to resize the 2D and 3D sides")
        self.divider.place(relx=0.5, rely=0, relheight=1, anchor="n")
        self.c2d = tk.Canvas(left_half, bg="white", highlightthickness=0, width=50, height=50)
        self.c2d.pack(fill=tk.BOTH, expand=True)
        self.c3d = tk.Canvas(self.right_half, bg=STUDIO[0], highlightthickness=0,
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
            b = self.icon_button(tools, spec, command, tip, 32)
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
                mark_active(b, on)

        self.tool.trace_add("write", highlight)
        highlight()

        atoms = self.card(left_half)
        tk.Label(atoms, text="Atoms", bg=CARD, fg=MUTED,
                 font=font(8, "bold")).pack(fill=tk.X, pady=(0, 2))
        self.el_buttons = {}
        for el in ELEMENTS:
            color = LABEL.get(el, INK)
            b = tk.Label(atoms, text=el, width=3, pady=1, bg=CHIP[el], fg=color, cursor="hand2",
                         font=font(11, "bold"), highlightthickness=1,
                         highlightbackground=CHIP[el], highlightcolor=CHIP[el])
            b.bind("<Button-1>", lambda _e, x=el: self.set_element(x))
            b.pack(pady=2, padx=2)
            self.el_buttons[el] = b
            self.add_tip(b, f"Draw with {el}")
        self.icon_button(atoms, "l 12 13 12 5; l 12 13 5 18; l 12 13 19 18; d 9 2 15 8; d 2 15 8 21; d 16 15 22 21",
                         self.group_menu, "Add a functional group", 32).pack(pady=(3, 0))
        self.ptable_icon(atoms, self.periodic_table, "Open the element picker", 32).pack(pady=(1, 0))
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

            self.icon_button(rings, spec, pick, f"Ring: {n}", 32).pack(side=tk.LEFT, padx=1)
        for n, tip in conformers.KINDS.items():
            def pick_shape(n=n):
                self.ring.set(n)
                self.tool.set("Ring")

            self.icon_button(rings, conformers.ring_icon(n), pick_shape, tip, 32).pack(side=tk.LEFT, padx=1)
        rings.place(in_=self.c2d, x=8, rely=1.0, y=-8, anchor="sw")

        zoom = self.card(left_half)
        self.icon_button(zoom, "l 5 12 19 12", lambda: self.set_zoom(1 / 1.2), "Zoom out",
                         32).pack(side=tk.LEFT)
        self.zoom_label = tk.Label(zoom, text="100%", width=5, bg=CARD, fg=MUTED, font=font(9))
        self.zoom_label.pack(side=tk.LEFT)
        self.icon_button(zoom, "l 5 12 19 12; l 12 5 12 19", lambda: self.set_zoom(1.2),
                         "Zoom in", 32).pack(side=tk.LEFT)
        zoom.place(in_=self.c2d, relx=1.0, rely=1.0, x=-8, y=-8, anchor="se")
        self.palettes = tools, atoms, rings, zoom

        # rotation settings popout, then the 3D button card
        options = self.card(self.right_half)
        options.config(padx=12, pady=10)
        options.columnconfigure(1, weight=1)

        def caption(row, text):
            tk.Label(options, text=text, bg=CARD, fg=MUTED, font=font(9), anchor="w").grid(
                row=row, column=0, sticky="w", padx=(0, 10), pady=4)

        tk.Label(options, text="Rotation", bg=CARD, fg=INK, font=font(11, "bold"), anchor="w").grid(
            row=0, column=0, sticky="w")
        ttk.Button(options, text="All", style="Small.TButton", width=5, takefocus=False,
                   command=lambda: [v.set(True) for v in self.targets]).grid(row=0, column=1, sticky="e")
        caption(1, "Apply to panel")
        ticks = tk.Frame(options, bg=CARD)
        ticks.grid(row=1, column=1, sticky="ew")
        for k, var in enumerate(self.targets):
            ttk.Checkbutton(ticks, text=str(k + 1), variable=var, takefocus=False).pack(
                side=tk.LEFT, padx=(0, 4))
        caption(2, "Degrees")
        self.degrees = tk.Entry(options, width=6, font=UI_FONT, relief=tk.FLAT, bd=3, bg=WHITE, fg=INK,
                                highlightthickness=1, highlightbackground=EDGE, highlightcolor=PURPLE)
        self.degrees.insert(0, "30")
        self.degrees.grid(row=2, column=1, sticky="ew", pady=2)
        caption(3, "Axis")
        ttk.Combobox(options, textvariable=self.axis, values=("X", "Y", "Z", "View"), width=6,
                     state="readonly").grid(row=3, column=1, sticky="ew", pady=2)
        caption(4, "Spin speed")
        pace = tk.Frame(options, bg=CARD)
        pace.grid(row=4, column=1, sticky="ew")
        shown = tk.Label(pace, bg=CARD, fg=INK, font=font(9), width=3, anchor="e")
        shown.pack(side=tk.RIGHT)
        self.speed = WholeScale(pace, label=shown, from_=1, to=12, orient=tk.HORIZONTAL)
        self.speed.set(3)
        self.speed.pack(side=tk.LEFT, fill=tk.X, expand=True)
        ttk.Checkbutton(options, text="Show hydrogens", variable=self.show_h, takefocus=False,
                        command=self.draw_3d).grid(row=5, column=0, columnspan=2, sticky="w", pady=(6, 0))

        def toggle_options():
            if options.winfo_manager():
                options.place_forget()
            else:
                options.place(in_=self.c3d, x=8 + views.winfo_width() + 6, y=8)
                options.lift()
            mark_active(settings, bool(options.winfo_manager()))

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
            b = self.icon_button(views, spec, command, tip, 32)
            b.pack(pady=1)
            if command is toggle_options:
                settings = b
        views.place(in_=self.c3d, x=8, y=8)
        self.select_window("2d")
        self.refresh_actions()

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
        self.arrange_palettes(e.width, e.height)
        self.draw_2d()

    def arrange_palettes(self, width, height):
        """In a short window the bottom cards would cover the side ones, so tuck them in between."""
        tools, atoms, rings, zoom = self.palettes
        left, right = tools.winfo_reqwidth(), atoms.winfo_reqwidth()
        room = width > left + right + rings.winfo_reqwidth() + zoom.winfo_reqwidth() + 50
        low = height - rings.winfo_reqheight() - 24
        rings.place_configure(x=14 + left if room and tools.winfo_reqheight() > low else 8)
        # too narrow for both bottom cards side by side: zoom goes on top of the rings
        narrow = width < rings.winfo_reqwidth() + zoom.winfo_reqwidth() + 24
        zoom.place_configure(x=-14 - right if (room and atoms.winfo_reqheight() > low) or narrow else -8,
                             y=-14 - rings.winfo_reqheight() if narrow else -8)

    # ---------- aromaticity ----------
    def toggle_aromaticity(self):
        self.show_aromatic = not self.show_aromatic
        self.refresh_actions()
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
        self.refresh_actions()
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
        return {"3d": self.right_half, "calc": self.calc_panel, "acid": self.acid_panel, "lab": self.lab_panel}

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
        self.refresh_actions()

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
            cls = {"calc": ChemCalculatorsPanel, "acid": AcidBasePanel, "lab": LabPanel}[name]
            extra = {"calc": {"open_acid_base": self.toggle_acid_base}, "acid": {"source": self},
                     "lab": {"source": self, "board": self.timers}}[name]
            setattr(self, name + "_panel", cls(self.right_half.master, **extra))
        self.show_side(name)

    def toggle_calculators(self):
        self.toggle_panel("calc")

    def toggle_acid_base(self):
        self.toggle_panel("acid")

    def toggle_lab(self):
        self.toggle_panel("lab")

    # ---------- timers ----------
    def show_timer_chip(self):
        timer = self.timers.next_up()
        if timer is None:
            self.timer_chip.pack_forget()
            return
        name = timer.name if len(timer.name) <= 12 else timer.name[:11] + "…"
        name = f"{name}  " if self.root.winfo_width() > 960 else ""  # a small window only has room for the time
        self.timer_chip.config(text=name + clock(timer.left() + 0.999))
        if not self.timer_chip.winfo_manager():
            self.timer_chip.pack(side=tk.RIGHT, padx=8)

    def open_timers(self):
        if self.lab_panel is None or not self.lab_panel.winfo_manager():
            self.toggle_lab()
        self.lab_panel.show_view("timer")

    def close_app(self):
        """Closing stops the timers, so ask first if any are running."""
        busy = self.timers.busy()
        if busy:
            what = f"“{busy[0].name}” is" if len(busy) == 1 else f"{len(busy)} timers are"
            if not messagebox.askyesno("Timers are running", f"{what} still running and will stop if you quit. Quit anyway?"):
                return
        self.root.destroy()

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
                self.status.config(text="Click an element to read about it or draw with it.")
            except ImportError as exc:
                if retry and self.install_package("mendeleev", exc):
                    self.toggle_ptable(retry=False)
                return
            self.ptable.pack_propagate(False)
            self.ptable.config(highlightthickness=2, highlightbackground=CARD, highlightcolor=CARD)
            self.sash = grip(self.root, False, self.resize_ptable)
            self.add_tip(self.sash, "Drag to resize the periodic table")
            self.ptable.config(height=int(self.root.winfo_height() * 0.5))
        self.close_conformers()
        # table goes along the bottom, above the status bar
        self.ptable.pack(side=tk.BOTTOM, fill=tk.X, before=panes)
        self.sash.pack(side=tk.BOTTOM, fill=tk.X, before=panes)
        self.refresh_actions()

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
                  "ptable": self.ptable, "calc": self.calc_panel, "acid": self.acid_panel, "lab": self.lab_panel}
        return {k: f for k, f in frames.items() if f is not None}

    def select_window(self, name):
        self.window_selected = name
        for key, frame in self.window_frames().items():
            normal = {"chair": CARD, "ptable": CARD, "3d": STUDIO[0]}.get(key, "white")
            colour = GOLD if key == name else normal
            frame.config(highlightthickness=2, highlightbackground=colour, highlightcolor=colour)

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
        elif self.window_selected == "lab" and self.lab_panel.winfo_manager() and self.lab_panel.current_plot():
            self.save(self.lab_panel.current_plot())
        else:
            self.save(self.c2d)

    def selected_smiles(self):
        """SMILES of the molecule in the active 3D panel, else of the whole drawing. "" if unreadable."""
        mol, _ = self.stereo()
        if mol is None:
            return ""
        view = self.views[self.active]
        index = next((i for i, a in enumerate(self.atoms) if a is view), None)
        if index is not None:  # the molecule shown in the active 3D panel
            ids = next(f for f in Chem.GetMolFrags(mol) if index in f)
            return Chem.MolFragmentToSmiles(mol, atomsToUse=list(ids))
        return Chem.MolToSmiles(mol)  # nothing picked yet: everything on the canvas

    def show_smiles(self):
        if self.stereo()[0] is None:
            self.status.config(text="Can't read the drawing yet, so there's no SMILES to show.")
            return
        smiles = self.selected_smiles()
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
            self.conf_sash = grip(self.root, False, self.resize_conformers)
            self.add_tip(self.conf_sash, "Drag to resize the chair panel")
            self.conf_panel.config(height=int(self.root.winfo_height() * 0.5))
        self.close_ptable()
        self.conf_panel.pack(side=tk.BOTTOM, fill=tk.X, before=panes)
        self.conf_sash.pack(side=tk.BOTTOM, fill=tk.X, before=panes)
        self.refresh_actions()

    def close_conformers(self):
        if self.conf_panel and self.conf_panel.winfo_manager():
            self.conf_panel.pack_forget()
            self.conf_sash.pack_forget()
            self.refresh_actions()
            if self.window_selected == "chair":
                self.select_window("2d")

    def close_ptable(self):
        if self.ptable and self.ptable.winfo_manager():
            self.ptable.pack_forget()
            self.sash.pack_forget()
            self.refresh_actions()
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

