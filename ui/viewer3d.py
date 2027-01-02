"""The 3D side: building, drawing, rotating and exporting models."""
import math
import tkinter as tk
from tkinter import filedialog
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem import Descriptors
from rdkit.Chem import rdMolDescriptors
from engines import aromaticity
from engines import stereochemistry
from ui.theme import INK
from ui.theme import BALL
from ui.theme import BOND_PX
from ui.theme import PURPLE
from ui.theme import AUTO_H
from ui.theme import UI_FONT
from ui.theme import ACTIVE_EDGE
from ui.theme import EDGE
from ui.theme import MUTED
from ui.theme import STUDIO
from ui.theme import canvas_image
from ui.theme import font

OUTLINE = "#2f2942"  # the rim round atoms and bonds
BACKDROP_STEPS = 24  # enough for the bands not to show, few enough to redraw while spinning


SQUARE_PLANAR = {("Pt", 2), ("Pt", 0), ("Pd", 2), ("Pd", 0), ("Au", 3), ("Au", 1),
                 ("Rh", 1), ("Ir", 1)}


def fix_metals(mol, drawing):
    """Give metal centres a standard shape, ordering ligands as they were drawn."""
    conf = mol.GetConformer()
    table = Chem.GetPeriodicTable()
    for metal in mol.GetAtoms():
        near = [n.GetIdx() for n in metal.GetNeighbors()]
        if metal.GetSymbol() in AUTO_H or not 2 <= len(near) <= 6:
            continue
        centre_id = metal.GetIdx()
        groups = []  # the atoms carried along with each ligand
        for start in near:
            group, todo = {start}, [start]
            while todo:
                for n in mol.GetAtomWithIdx(todo.pop()).GetNeighbors():
                    j = n.GetIdx()
                    if j != centre_id and j not in group:
                        group.add(j)
                        todo.append(j)
            groups.append(group)
        if any(len(set(near) & g) > 1 for g in groups):
            continue  # rings through the metal (chelates) are left as generated

        def drawn_angle(i):
            if i >= len(drawing) or centre_id >= len(drawing):
                return 0.0
            a, c = drawing[i], drawing[centre_id]
            return math.atan2(c["y"] - a["y"], a["x"] - c["x"]) % math.tau

        order = sorted(range(len(near)), key=lambda k: drawn_angle(near[k]))
        first = drawn_angle(near[order[0]])

        def flat(turns):
            return [(math.cos(first + t), math.sin(first + t), 0) for t in turns]

        count = len(near)
        if count == 2:
            shape = flat((0, math.pi))
        elif count == 3:
            shape = flat((0, math.tau / 3, 2 * math.tau / 3))
        elif count == 4 and (metal.GetSymbol(), metal.GetFormalCharge()) in SQUARE_PLANAR:
            shape = flat((0, math.pi / 2, math.pi, 3 * math.pi / 2))
        elif count == 4:
            shape = [(1, 1, 1), (-1, 1, -1), (-1, -1, 1), (1, -1, -1)]
        elif count == 5:
            shape = flat((0, math.tau / 3, 2 * math.tau / 3)) + [(0, 0, 1), (0, 0, -1)]
        else:
            shape = flat((0, math.pi / 2, math.pi, 3 * math.pi / 2)) + [(0, 0, 1), (0, 0, -1)]
        for k, direction in zip(order, shape):
            xyz = conf.GetPositions()
            start = near[k]
            old = xyz[start] - xyz[centre_id]
            old = old / (np.linalg.norm(old) or 1)
            new = np.array(direction, float)
            new /= np.linalg.norm(new)
            axis, cos = np.cross(old, new), float(old @ new)
            if cos < -0.999:  # opposite: turn half way round any perpendicular axis
                p = np.cross(old, [1, 0, 0] if abs(old[0]) < 0.9 else [0, 1, 0])
                p /= np.linalg.norm(p)
                turn_matrix = 2 * np.outer(p, p) - np.eye(3)
            else:
                k_ = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]],
                               [-axis[1], axis[0], 0]])
                turn_matrix = np.eye(3) + k_ + k_ @ k_ / (1 + cos)
            length = (table.GetRcovalent(metal.GetAtomicNum())
                      + table.GetRcovalent(mol.GetAtomWithIdx(start).GetAtomicNum()))
            for i in groups[k]:
                point = xyz[centre_id] + new * length + turn_matrix @ (xyz[i] - xyz[start])
                conf.SetAtomPosition(i, point.tolist())


def turn(axis, degrees):
    c, s = math.cos(math.radians(degrees)), math.sin(math.radians(degrees))
    m = np.eye(3)
    i, j = [(1, 2), (2, 0), (0, 1)]["XYZ".index(axis)]
    m[i, i] = m[j, j] = c
    m[i, j], m[j, i] = -s, s
    return m


class Viewer3DBase:
    def build_3d(self):
        self.job = self.mol3d = None
        message = "Canvas is empty. Click the left panel to add an atom."
        if self.atoms:
            try:
                mol = self.to_mol()
                Chem.SanitizeMol(mol)
                self.apply_stereo(mol)
                m3 = Chem.AddHs(mol)
                params = AllChem.ETKDGv3()
                params.randomSeed = 42
                if AllChem.EmbedMolecule(m3, params) != 0:
                    params.useRandomCoords = True
                    if AllChem.EmbedMolecule(m3, params) != 0:
                        raise ValueError("could not generate 3D coordinates")
                if AllChem.MMFFHasAllMoleculeParams(m3):
                    AllChem.MMFFOptimizeMolecule(m3, maxIters=500)
                elif AllChem.UFFHasAllMoleculeParams(m3):
                    AllChem.UFFOptimizeMolecule(m3, maxIters=500)
                fix_metals(m3, self.atoms)
                Chem.Kekulize(m3, clearAromaticFlags=True)
                self.mol3d = m3
                message = (f"{rdMolDescriptors.CalcMolFormula(mol)}   "
                           f"MW {Descriptors.MolWt(mol):.2f}   {Chem.MolToSmiles(mol)}")
            except Exception as exc:
                message = f"Can't build 3D: {exc}"
        self.status.config(text=message)
        self.draw_3d()

    def export(self):
        if self.job:
            self.root.after_cancel(self.job)
            self.build_3d()
        if self.mol3d is None:
            return
        path = filedialog.asksaveasfilename(defaultextension=".sdf",
                                            initialfile="molecule_3d.sdf")
        if path:
            with Chem.SDWriter(path) as writer:
                writer.write(self.mol3d)

    # ---------- 3D view ----------
    def rotate(self, e):
        ay, ax = (e.x - self.drag[0]) * 0.01, (e.y - self.drag[1]) * 0.01
        self.drag = (e.x, e.y)
        ry = np.array([[math.cos(ay), 0, math.sin(ay)], [0, 1, 0],
                       [-math.sin(ay), 0, math.cos(ay)]])
        rx = np.array([[1, 0, 0], [0, math.cos(ax), -math.sin(ax)],
                       [0, math.sin(ax), math.cos(ax)]])
        self.rot = rx @ ry @ self.rot
        self.draw_3d()

    def scale_3d(self, factor):
        self.zoom = min(4.0, max(0.3, self.zoom * factor))
        self.draw_3d()

    def paint_3d(self, ids, x0, y0, w, h):
        c = self.c3d
        xyz = self.mol3d.GetConformer().GetPositions()
        xyz = xyz - xyz[ids].mean(axis=0)
        radius = np.linalg.norm(xyz[ids], axis=1).max() + 1.0
        scale = min(min(w, h) * 0.45 / radius, 80) * self.zoom
        pts = xyz @ self.rot.T
        screen = np.column_stack([x0 + w / 2 + pts[:, 0] * scale,
                                  y0 + h / 2 - pts[:, 1] * scale])
        els = [a.GetSymbol() for a in self.mol3d.GetAtoms()]
        visible = {i for i in ids if els[i] != "H" or self.show_h.get()}

        items = []  # (depth, kind, data), painted back to front
        for b in self.mol3d.GetBonds():
            u, v = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            if self.style.get() != "Spacefill" and u in visible and v in visible and not self.wedge_3d(items, u, v, pts, screen, scale):
                mid = (screen[u] + screen[v]) / 2
                for i, j in ((u, v), (v, u)):
                    depth = pts[i, 2] * 0.75 + pts[j, 2] * 0.25
                    d = screen[v] - screen[u]
                    normal = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1)
                    order = max(1, min(3, int(b.GetBondTypeAsDouble())))
                    for k in range(order):
                        shift = normal * (k - (order - 1) / 2) * scale * 0.17
                        items.append((depth, "bond", (screen[i] + shift, mid + shift,
                                                      els[i], order)))
        items += [(pts[i, 2], "atom", i) for i in visible]

        self.extra_3d(items, pts, screen, scale, visible)

        for _, kind, data in sorted(items, key=lambda item: item[0]):
            if kind == "extra":
                data()
            elif kind == "bond":
                s, t, el, order = data
                c.create_line(*s, *t, width=self.bond_width(scale, order) + 2, fill=OUTLINE)
                c.create_line(*s, *t, width=self.bond_width(scale, order),
                              fill=BALL.get(el, "#9ca3af"), capstyle=tk.ROUND)
            else:
                x, y = screen[data]
                r = self.atom_radius(els[data], scale)
                if not r:
                    continue
                c.create_oval(x - r, y - r, x + r, y + r,
                              fill=BALL.get(els[data], "#9ca3af"), outline=OUTLINE, width=1)
                c.create_oval(x - r * 0.55, y - r * 0.6, x - r * 0.1, y - r * 0.15,
                              fill="white", outline="")
                if els[data] not in BALL:  # name metals and other elements
                    c.create_text(x, y, text=els[data], font=font(11, "bold"))


class Viewer3DTools(Viewer3DBase):
    def build_3d(self):
        self.info = ([dict(a) for a in self.atoms], dict(self.wedges))
        super().build_3d()
        if self.mol3d is None or len(self.atoms) < 2:
            return
        # turn the model to match the drawing, so "up" wedges face the viewer
        model = self.mol3d.GetConformer().GetPositions()
        heavy = model[:len(self.atoms)] - model[:len(self.atoms)].mean(axis=0)
        flat = np.array([[a["x"], -a["y"], 0] for a in self.atoms], float)
        flat -= flat.mean(axis=0)
        u, _, vt = np.linalg.svd(heavy.T @ flat)
        fix = np.diag([1, 1, np.sign(np.linalg.det(u @ vt)) or 1])
        self.rot = (u @ fix @ vt).T
        self.draw_3d()

    def wedge_3d(self, items, u, v, pts, screen, scale):
        wedges = self.info[1]
        key = next((k for k in ((u, v), (v, u)) if k in wedges), None)
        if key is None:
            return False
        a, b = screen[key[0]], screen[key[1]]
        d = b - a
        n = np.array([-d[1], d[0]]) / (np.linalg.norm(d) or 1) * scale * 0.16
        up = wedges[key] == "up"

        def paint():
            if up:
                self.c3d.create_polygon(*a, *(b + n), *(b - n), fill="#b45309",
                                        outline=OUTLINE, width=1)
            else:
                for k in range(1, 9):
                    t = k / 9
                    self.c3d.create_line(*(a + d * t + n * t), *(a + d * t - n * t),
                                         fill="#b45309", width=2)

        items.append(((pts[u, 2] + pts[v, 2]) / 2, "extra", paint))
        return True

    def extra_3d(self, items, pts, screen, scale, visible):
        c = self.c3d
        xyz = self.mol3d.GetConformer().GetPositions()

        def dot(point, color):
            x, y = point
            r = max(2.5, scale * 0.07)
            c.create_oval(x - r, y - r, x + r, y + r, fill=color, outline="")

        if getattr(self, "show_chiral", False):  # dashed ring floating round each stereocenter
            for center in self.stereo()[1]:
                i = center["atom"]
                if i not in visible:
                    continue
                color = stereochemistry.COLORS[center["label"]]

                def ring(p=screen[i], color=color, label=center["label"]):
                    r = scale * 0.62
                    c.create_oval(p[0] - r, p[1] - r, p[0] + r, p[1] + r, outline=color,
                                  width=3, dash=(6, 4))
                    bx, by = p[0] + r * 0.75, p[1] - r * 0.75
                    c.create_oval(bx - 10, by - 10, bx + 10, by + 10, fill="white",
                                  outline=color, width=2)
                    c.create_text(bx, by, text=label, fill=color, font=font(11, "bold"))

                items.append((pts[i, 2] + 0.8, "extra", ring))  # drawn in front of the atom

        for i, a in enumerate(self.info[0]):
            if i not in visible:
                continue
            text = a.get("delta", "")
            q = a.get("q", 0)
            if q:
                text = (str(abs(q)) if abs(q) > 1 else "") + ("+" if q > 0 else "−") + text
            if text:
                spot = screen[i] + np.array([0.42, -0.42]) * scale
                items.append((pts[i, 2] + 0.4, "extra", lambda spot=spot, text=text:
                              c.create_text(*spot, text=text, fill=PURPLE,
                                            font=font(16, "bold"))))
            lone, rad = a.get("lp", 0), a.get("rad", 0)
            total = lone + rad
            if not total:
                continue
            # point electrons away from the bonded neighbours
            near = [xyz[n.GetIdx()] - xyz[i]
                    for n in self.mol3d.GetAtomWithIdx(i).GetNeighbors()]
            near = [d / np.linalg.norm(d) for d in near]
            axis = -np.sum(near, axis=0) if near else np.array([0.0, 0.0, 1.0])
            if np.linalg.norm(axis) < 0.3:  # flat or linear surroundings
                axis = np.cross(near[0], near[1] if len(near) > 2 else [0.3, 0.5, 0.8])
            axis = axis / np.linalg.norm(axis)
            side = np.cross(axis, [0.0, 0.0, 1.0] if abs(axis[2]) < 0.9 else [0.0, 1.0, 0.0])
            side /= np.linalg.norm(side)
            other = np.cross(axis, side)
            for k in range(total):
                turn = math.tau * k / total
                spread = 0 if total == 1 else 0.9
                d = axis + spread * (math.cos(turn) * side + math.sin(turn) * other)
                d = self.rot @ (d / np.linalg.norm(d))
                base = screen[i] + np.array([d[0], -d[1]]) * scale * 0.62
                across = np.array([d[1], d[0]])
                across = across / (np.linalg.norm(across) or 1) * scale * 0.11
                depth = pts[i, 2] + d[2] * 0.62
                if k < lone:
                    for p in (base + across, base - across):
                        items.append((depth, "extra", lambda p=p: dot(p, "#0e7490")))
                else:
                    items.append((depth, "extra", lambda p=base: dot(p, "#be185d")))


class Viewer3DStudio(Viewer3DTools):
    # ---------- display ----------
    def atom_radius(self, el, scale):
        style = self.style.get()
        if style == "Spacefill":
            table = Chem.GetPeriodicTable()
            return table.GetRvdw(table.GetAtomicNumber(el)) * scale * 0.85
        if style == "Stick":
            return scale * 0.11
        if style == "Line":
            return 0
        return scale * (0.2 if el == "H" else 0.33)

    def bond_width(self, scale, order):
        if self.style.get() == "Line":
            return 2
        thick = 0.22 if self.style.get() == "Stick" else 0.16
        return max(2, scale * (thick if order == 1 else 0.09))

    def backdrop(self, x0, y0, wide, tall):
        """Soft top-to-bottom studio shade behind one panel. Plain rectangles, so the picture and
        GIF exports show it too."""
        top, bottom = ([int(shade[i:i + 2], 16) for i in (1, 3, 5)] for shade in STUDIO)
        for n in range(BACKDROP_STEPS):
            t = n / (BACKDROP_STEPS - 1)
            fill = "#%02x%02x%02x" % tuple(round(a + (b - a) * t) for a, b in zip(top, bottom))
            self.c3d.create_rectangle(x0, y0 + tall * n / BACKDROP_STEPS, x0 + wide,
                                      y0 + tall * (n + 1) / BACKDROP_STEPS, fill=fill, outline="")

    def draw_3d(self):
        c = self.c3d
        c.delete("all")
        w, h = c.winfo_width(), c.winfo_height()
        columns, rows = 2 if self.split > 1 else 1, 2 if self.split > 2 else 1
        for k in range(columns * rows):
            self.backdrop((k % columns) * w / columns, (k // columns) * h / rows, w / columns, h / rows)
        if not self.recording:
            c.create_text(w - 10, h - 8, fill=MUTED, font=font(8), anchor="se",
                          text="Drag to rotate, scroll to zoom")
        if self.mol3d is None:
            return
        frags = [list(f) for f in Chem.GetMolFrags(self.mol3d)]
        chosen = []
        for k in range(self.split):
            i = next((i for i, a in enumerate(self.atoms) if a is self.views[k]), None)
            chosen.append(next((f for f in frags if i in f), None))
        for k in range(self.split):  # fill unpicked panels with unused molecules
            if chosen[k] is None:
                chosen[k] = next((f for f in reversed(frags) if f not in chosen), None)
        self.shown = chosen
        wide = w / (2 if self.split > 1 else 1)
        tall = h / (2 if self.split > 2 else 1)
        for k, ids in enumerate(chosen):
            x0, y0 = (k % 2) * wide, (k // 2) * tall
            if ids is None:
                c.create_text(x0 + wide / 2, y0 + tall / 2, fill=MUTED, font=UI_FONT,
                              text="Click a molecule in 2D")
            else:
                self.rot = self.rots[k]
                self.paint_3d(ids, x0, y0, wide, tall)
                name = c.create_text(x0 + wide / 2, y0 + tall - 28, anchor="s",
                                     width=max(80, wide - 24), fill=INK, justify=tk.CENTER,
                                     text=self.namer.name_for(self.mol3d, ids),
                                     font=font(12, "bold"))
                notes = []  # analysis lines that sit just above the name
                if self.show_chiral:
                    mol, centers = self.stereo()
                    notes.append(stereochemistry.summary(mol, centers, ids) if mol else "")
                if self.show_aromatic:
                    notes.append(aromaticity.summary(self.rings(), ids))
                if notes:
                    c.create_text(x0 + wide / 2, c.bbox(name)[1] - 3 if c.bbox(name)
                                  else y0 + tall - 28, anchor="s", width=max(80, wide - 24),
                                  text="\n".join(notes), fill=MUTED, justify=tk.CENTER,
                                  font=UI_FONT)
            if self.split > 1 and not self.recording:
                c.create_text(x0 + wide - 14, y0 + 14, text=str(k + 1),
                              fill=PURPLE if k == self.active else MUTED, font=font(9, "bold"))
        if self.split > 1 and not self.recording:  # plus-shaped dividers and the active panel
            c.create_line(wide, 0, wide, h, fill=EDGE, width=1)
            if self.split > 2:
                c.create_line(0, tall, w, tall, fill=EDGE, width=1)
            x0, y0 = (self.active % 2) * wide, (self.active // 2) * tall
            c.create_rectangle(x0 + 3, y0 + 3, x0 + wide - 3, y0 + tall - 3, outline=ACTIVE_EDGE)

    def set_panels(self, count):
        self.split, self.active = count, count - 1
        self.status.config(text="Click a 3D panel, then click a molecule in 2D to show it there."
                           if count > 1 else "Single 3D view.")
        self.draw_3d()

    def pick_panel(self, e):
        if self.split > 1:
            column = int(e.x > self.c3d.winfo_width() / 2)
            row = int(self.split > 2 and e.y > self.c3d.winfo_height() / 2)
            if row * 2 + column < self.split:
                self.active = row * 2 + column
                self.draw_3d()

    # ---------- 3D ----------
    def arrange(self):
        """Turn each molecule to match the drawing and place it where it was drawn."""
        conf = self.mol3d.GetConformer()
        xyz = conf.GetPositions()
        flat = np.array([[a["x"], -a["y"], 0] for a in self.atoms]) * (1.5 / BOND_PX)
        flat -= flat.mean(axis=0)
        for frag in Chem.GetMolFrags(self.mol3d):
            ids = list(frag)
            heavy = [i for i in ids if i < len(self.atoms)]
            centre = xyz[heavy].mean(axis=0)
            u, _, vt = np.linalg.svd((xyz[heavy] - centre).T @ (flat[heavy] - flat[heavy].mean(axis=0)))
            fix = np.diag([1, 1, np.sign(np.linalg.det(u @ vt)) or 1])
            moved = (xyz[ids] - centre) @ u @ fix @ vt + flat[heavy].mean(axis=0)
            for i, point in zip(ids, moved):
                conf.SetAtomPosition(i, point.tolist())
        self.rots = [np.eye(3) for _ in range(4)]
        self.draw_3d()

    def build_3d(self):
        super().build_3d()
        if self.mol3d is not None:
            self.arrange()

    def optimize_3d(self):
        if not self.atoms:
            return
        self.status.config(text="Searching 20 conformers…")
        self.root.update_idletasks()
        try:
            mol = self.to_mol()
            Chem.SanitizeMol(mol)
            self.apply_stereo(mol)
            mol = Chem.AddHs(mol)
            mol.RemoveAllConformers()
            ids = AllChem.EmbedMultipleConfs(mol, 20, randomSeed=7)
            mmff = AllChem.MMFFHasAllMoleculeParams(mol)
            fn = AllChem.MMFFOptimizeMoleculeConfs if mmff else AllChem.UFFOptimizeMoleculeConfs
            usable = mmff or AllChem.UFFHasAllMoleculeParams(mol)
            energies = [e for _, e in fn(mol, maxIters=1000)] if usable else [0.0] * len(ids)
            best = Chem.Mol(mol, False, int(ids[int(np.argmin(energies))]))
            fix_metals(best, self.atoms)
            Chem.Kekulize(best, clearAromaticFlags=True)
        except Exception as exc:
            self.status.config(text=f"Optimization failed: {exc}")
            return
        self.mol3d = best
        self.arrange()
        self.status.config(text="Showing the lowest-energy conformer found.")

    def chosen_panels(self):
        if self.split == 1:
            return [0]
        return [k for k in range(self.split) if self.targets[k].get()]

    def transform(self, change):
        """Apply change(rotation) to every ticked panel."""
        picked = self.chosen_panels()
        if not picked:
            self.status.config(text="Tick at least one panel number.")
        for k in picked:
            self.rots[k] = change(self.rots[k])
        self.draw_3d()

    def set_view(self, matrix):
        self.transform(lambda _r: np.array(matrix, float))

    def rotate(self, e):  # mouse drag
        ay, ax = (e.x - self.drag[0]) * 0.57, (e.y - self.drag[1]) * 0.57
        self.drag = (e.x, e.y)
        self.transform(lambda r: turn("X", ax) @ turn("Y", ay) @ r)

    def flatten(self):
        """Face each ticked molecule's best-fit plane towards the viewer."""
        if self.mol3d is None:
            return
        xyz = self.mol3d.GetConformer().GetPositions()
        for k in self.chosen_panels():
            if k < len(self.shown) and self.shown[k]:
                pts = xyz[self.shown[k]]
                vt = np.linalg.svd(pts - pts.mean(axis=0))[2]
                vt[2] *= np.sign(np.linalg.det(vt))
                self.rots[k] = vt
        self.draw_3d()

    def spin_step(self, degrees):
        axis = self.axis.get()
        if axis == "View":
            self.transform(lambda r: turn("Z", degrees) @ r)
        else:
            self.transform(lambda r: r @ turn(axis, degrees))

    def rotate_by(self):
        try:
            self.spin_step(float(self.degrees.get()))
        except ValueError:
            self.status.config(text="Enter a number of degrees.")

    def toggle_spin(self):
        self.spinning = not self.spinning

        def tick():
            if self.spinning:
                self.spin_step(self.speed.get())
                self.root.after(40, tick)
        tick()

    def gif_frame(self):
        image = canvas_image(self.c3d, 1)
        if self.split == 1:
            return image
        from PIL import Image
        wide = image.width // 2
        tall = image.height // (2 if self.split > 2 else 1)
        tiles = [image.crop(((k % 2) * wide, (k // 2) * tall,
                             (k % 2 + 1) * wide, (k // 2 + 1) * tall))
                 for k in self.chosen_panels()]
        cols = min(2, len(tiles))
        frame = Image.new("RGB", (cols * wide, math.ceil(len(tiles) / cols) * tall),
                          self.c3d.cget("bg"))
        for n, tile in enumerate(tiles):
            frame.paste(tile, ((n % cols) * wide, (n // cols) * tall))
        return frame

    def save_gif(self):
        if self.mol3d is None or not self.chosen_panels():
            self.status.config(text="Nothing to record. Draw a molecule and tick a panel.")
            return
        path = filedialog.asksaveasfilename(defaultextension=".gif", initialfile="spin.gif")
        if path:
            self.record_gif(path)

    def record_gif(self, path):
        if self.mol3d is None or not self.chosen_panels():
            self.status.config(text="Nothing to record. Draw a molecule and tick a panel.")
            return
        self.spinning = False
        start = list(self.rots)
        self.recording = True  # leave dividers and panel numbers out
        self.draw_3d()
        try:
            frames = []
            for _ in range(36):
                frames.append(self.gif_frame())
                self.spin_step(10)
            frames[0].save(path, save_all=True, append_images=frames[1:], loop=0,
                           duration=max(20, 300 // self.speed.get()))
            self.status.config(text=f"Saved {path}")
        except Exception as exc:
            self.status.config(text=f"GIF failed: {exc}")
        self.recording = False
        self.rots = start
        self.draw_3d()
