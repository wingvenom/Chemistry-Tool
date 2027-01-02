"""The 2D side: drawing and editing molecules."""
import math
from types import SimpleNamespace
import tkinter as tk
from tkinter import filedialog
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from engines import aromaticity
from engines import stereochemistry
from ui.panels import conformers
from ui.theme import INK
from ui.theme import LABEL
from ui.theme import BOND_PX
from ui.theme import UI_FONT
from ui.theme import ACTIVE_EDGE
from ui.theme import HALO
from ui.theme import HALO_SOFT
from ui.theme import font

ATOM_FONT = font(14, "bold")


class Editor2DBase:
    def set_bond(self, order):
        if self.sel_bond is None:
            self.status.config(text="Click a bond first, then choose its type.")
        elif self.bonds[self.sel_bond][2] != order:
            self.push_undo()
            self.bonds[self.sel_bond][2] = order
            self.changed()

    def find_bond(self, x, y):
        best, found = 8.0, None
        for k, (u, v, _) in enumerate(self.bonds):
            a, b = self.atoms[u], self.atoms[v]
            dx, dy = b["x"] - a["x"], b["y"] - a["y"]
            t = ((x - a["x"]) * dx + (y - a["y"]) * dy) / (dx * dx + dy * dy or 1)
            t = max(0, min(1, t))
            dist = math.hypot(x - a["x"] - t * dx, y - a["y"] - t * dy)
            if dist <= best:
                best, found = dist, k
        return found

    # ---------- 2D editing ----------
    def find_atom(self, x, y):
        near = [(math.hypot(a["x"] - x, a["y"] - y), i) for i, a in enumerate(self.atoms)]
        return min(near)[1] if near and min(near)[0] <= 14 else None

    def motion(self, e):
        hit = self.find_atom(e.x, e.y)
        if hit != self.hover:
            self.hover = hit
            self.draw_2d()

    def left_click(self, e):
        self.c2d.focus_set()
        hit, sel = self.find_atom(e.x, e.y), self.selected
        bond = self.find_bond(e.x, e.y) if hit is None else None
        if bond is not None:
            self.sel_bond, self.selected = bond, None
            self.status.config(text="Bond selected. Pick a type or press 1, 2 or 3.")
            self.draw_2d()
            return
        self.sel_bond = None
        if hit is not None and sel is None:
            self.selected = hit
            self.draw_2d()
            return
        if hit is not None and hit == sel:
            self.selected = None
            if self.atoms[hit]["el"] == self.element:
                self.draw_2d()
                return
            self.push_undo()
            self.atoms[hit].update(el=self.element, q=0)
        elif hit is not None:
            self.push_undo()
            for bond in self.bonds:
                if {bond[0], bond[1]} == {sel, hit}:
                    bond[2] = bond[2] % 3 + 1
                    break
            else:
                self.bonds.append([sel, hit, 1])
            self.selected = hit
        else:
            self.push_undo()
            x, y = e.x, e.y
            if sel is not None:
                a = self.atoms[sel]
                step = math.pi / 6
                angle = round(math.atan2(y - a["y"], x - a["x"]) / step) * step
                x = a["x"] + BOND_PX * math.cos(angle)
                y = a["y"] + BOND_PX * math.sin(angle)
                self.bonds.append([sel, len(self.atoms), 1])
            self.atoms.append({"x": x, "y": y, "el": self.element, "q": 0})
            self.selected = len(self.atoms) - 1
        self.changed()

    def right_click(self, e):
        hit = self.find_atom(e.x, e.y)
        if hit is None:
            bond = self.find_bond(e.x, e.y)
            self.selected = self.sel_bond = None
            if bond is None:
                self.draw_2d()
                return
            self.push_undo()
            self.bonds.pop(bond)
            self.changed()
            return
        self.push_undo()
        self.atoms.pop(hit)
        self.bonds = [[u - (u > hit), v - (v > hit), o]
                      for u, v, o in self.bonds if hit not in (u, v)]
        self.selected = self.hover = self.sel_bond = None
        self.changed()

    def label_gap(self, i, dx, dy):
        """How far a bond leaving atom i towards (dx, dy) stays clear of the atom's letters."""
        text = self.labels.get(i)
        if not text:
            return 0
        wide = self.c2d.tk.call("font", "measure", ATOM_FONT, text) / 2 + 3
        length = math.hypot(dx, dy) or 1
        ux, uy = abs(dx) / length, abs(dy) / length
        edge = min(wide / ux if ux > 0.01 else math.inf, 11 / uy if uy > 0.01 else math.inf)
        return min(edge, length * 0.42)  # two long labels must leave some bond between them

    def draw_2d(self):
        c = self.c2d
        c.delete("all")
        mol = self.to_mol()
        mol.UpdatePropertyCache(strict=False)
        rings = [set(r) for r in Chem.GetSymmSSSR(mol)]

        for i, color in ((self.hover, HALO_SOFT), (self.selected, HALO)):
            if i is not None:
                a = self.atoms[i]
                c.create_oval(a["x"] - 13, a["y"] - 13, a["x"] + 13, a["y"] + 13,
                              fill=color, outline="")

        if self.sel_bond is not None:
            u, v, _ = self.bonds[self.sel_bond]
            c.create_line(self.atoms[u]["x"], self.atoms[u]["y"],
                          self.atoms[v]["x"], self.atoms[v]["y"],
                          width=15, fill=HALO, capstyle=tk.ROUND)

        labels = {}
        for i, (a, atom) in enumerate(zip(self.atoms, mol.GetAtoms())):
            q = a.get("q", 0)
            if a["el"] == "C" and atom.GetDegree() and not q:
                continue  # skeletal style: hide bonded carbons
            n = atom.GetTotalNumHs()
            text = a["el"] + ("H" if n else "") + (str(n) if n > 1 else "")
            if q:
                text += (str(abs(q)) if abs(q) > 1 else "") + ("+" if q > 0 else "-")
            labels[i] = text
        self.labels = labels  # the wedge overlay needs to know where atom labels sit

        for u, v, order in self.bonds:
            p = np.array([self.atoms[u]["x"], self.atoms[u]["y"]], float)
            q = np.array([self.atoms[v]["x"], self.atoms[v]["y"]], float)
            d = q - p
            length = np.linalg.norm(d) or 1.0
            d /= length
            n = np.array([-d[1], d[0]])
            p2 = p + d * self.label_gap(u, *(q - p))
            q2 = q - d * self.label_gap(v, *(q - p))
            lines = [(0, 0)] if order == 1 else [(-3, 0), (3, 0)]
            if order == 3:
                lines = [(-5, 0), (0, 0), (5, 0)]
            ring = next((r for r in rings if u in r and v in r), None)
            if order == 2 and ring:  # shorter second line inside the ring
                centre = np.mean([[self.atoms[i]["x"], self.atoms[i]["y"]] for i in ring], axis=0)
                side = 1 if np.dot(centre - (p + q) / 2, n) > 0 else -1
                lines = [(0, 0), (7 * side, length * 0.14)]
            for off, trim in lines:
                s, t = p2 + n * off + d * trim, q2 + n * off - d * trim
                c.create_line(*s, *t, width=2, fill=INK, capstyle=tk.ROUND)

        for i, text in labels.items():
            a = self.atoms[i]
            c.create_text(a["x"], a["y"], text=text, fill=LABEL.get(a["el"], INK),
                          font=ATOM_FONT)


class Editor2DTools(Editor2DBase):
    def delete(self, doomed):
        if not doomed:
            return
        self.push_undo()
        keep = [i for i in range(len(self.atoms)) if i not in doomed]
        new = {old: k for k, old in enumerate(keep)}
        self.atoms = [self.atoms[i] for i in keep]
        self.bonds = [[new[u], new[v], o] for u, v, o in self.bonds if u in new and v in new]
        self.wedges = {(new[u], new[v]): d for (u, v), d in self.wedges.items()
                       if u in new and v in new}
        self.selected = self.hover = self.sel_bond = None
        self.picked = set()
        self.changed()

    def right_click(self, e):
        for i, n in enumerate(self.notes):
            if n["kind"] == "Arrow":
                cx, cy = self.arrow_control(n["x"], n["y"], n["x2"], n["y2"], self.arrow_bend(n))
                mx = (n["x"] + 2 * cx + n["x2"]) / 4
                my = (n["y"] + 2 * cy + n["y2"]) / 4
                if math.hypot(mx - e.x, my - e.y) < 14:
                    self.push_undo()
                    self.notes.pop(i)
                    self.draw_2d()
                    return
        hit = self.find_atom(e.x, e.y)
        if hit is not None:
            self.delete({hit})
            return
        for i, n in enumerate(self.notes):
            if math.hypot(n["x"] - e.x, n["y"] - e.y) < 30:
                self.push_undo()
                self.notes.pop(i)
                self.draw_2d()
                return
        super().right_click(e)

    def left_click(self, e):
        tool = self.tool.get()
        self.c2d.focus_set()
        self.start = self.last = (e.x, e.y)
        self.moved = False
        hit = self.find_atom(e.x, e.y)
        if tool == "Draw":
            super().left_click(e)
        elif tool == "Erase":
            self.right_click(e)
        elif tool == "Select":
            self.sel_bond = None if hit is not None else self.find_bond(e.x, e.y)
            self.selected = None
            if hit is not None and hit not in self.picked:
                self.picked = {hit}
            elif hit is None:
                self.picked = set()
            self.draw_2d()
        elif tool == "Ring":
            self.add_ring(e.x, e.y, hit)
        elif tool in ("+ charge", "- charge", "Radical", "Lone pair", "δ+", "δ-") and hit is not None:
            self.push_undo()
            a = self.atoms[hit]
            if "charge" in tool:
                a["q"] = a.get("q", 0) + (1 if tool[0] == "+" else -1)
            elif tool == "Radical":
                a["rad"] = (a.get("rad", 0) + 1) % 3
            elif tool == "Lone pair":
                a["lp"] = (a.get("lp", 0) + 1) % 5
            else:
                a["delta"] = "" if a.get("delta") == tool else tool
            self.changed()
        elif tool.startswith("Wedge") and hit is None:
            k = self.find_bond(e.x, e.y)
            if k is None or self.bonds[k][2] != 1:
                return
            u, v, _ = self.bonds[k]
            self.push_undo()
            style = "up" if tool == "Wedge up" else "down"
            old = next((key for key in ((u, v), (v, u)) if key in self.wedges), None)
            key = (u, v)
            if old:
                same = self.wedges.pop(old) == style
                key = old[::-1] if same else old
            self.wedges[key] = style
            self.changed()

    def insert_image(self):
        path = filedialog.askopenfilename(
            filetypes=[("Images", "*.png *.jpg *.jpeg *.gif *.bmp")])
        if not path:
            return
        try:
            from PIL import Image
            with Image.open(path) as picture:
                width, height = picture.size
        except Exception as exc:
            self.status.config(text=f"Couldn't open that image: {exc}")
            return
        scale = min(1, 300 / width, 300 / height)
        self.push_undo()
        self.notes.append({"kind": "Image", "path": path, "x": 40, "y": 40,
                           "x2": 40 + width * scale, "y2": 40 + height * scale})
        self.tool.set("Select")
        self.status.config(text="Drag the image to move it, or its bottom-right corner to resize.")
        self.draw_2d()

    def draw_picture(self, n):
        from PIL import Image, ImageTk
        size = (max(1, round((n["x2"] - n["x"]) * self.view_zoom)), max(1, round((n["y2"] - n["y"]) * self.view_zoom)))
        key = (n["path"], size)
        if key not in self.photos:
            try:
                with Image.open(n["path"]) as source:
                    picture = source.convert("RGBA").resize(size)
            except OSError:
                self.status.config(text=f"Image file is missing: {n['path']}")
                return
            self.photos[key] = (picture, ImageTk.PhotoImage(picture))
        picture, photo = self.photos[key]
        item = self.c2d.create_image(n["x"], n["y"], image=photo, anchor="nw")
        if not hasattr(self.c2d, "pictures"):
            self.c2d.pictures = {}
        self.c2d.pictures[item] = (picture, size)
        self.c2d.tag_lower(item)  # keep molecules drawn on top

    def drag_2d(self, e):
        if self.tool.get() == "Draw":
            if self.pressed and math.hypot(e.x - self.pressed.x, e.y - self.pressed.y) > 10:
                _, begin, target, end = self.bond_end(self.pressed.x, self.pressed.y, e)
                self.draw_2d()
                self.c2d.create_line(*begin, *end, fill="#3b6cf6", width=2)
                if target is None:
                    self.c2d.create_text(*end, text=self.element, font=ATOM_FONT,
                                         fill=LABEL.get(self.element, INK))
            return
        if self.tool.get().startswith("bond") and self.start:
            _, begin, _, end = self.bond_end(*self.start, e)
            self.draw_2d()
            order = int(self.tool.get()[-1])
            dx, dy = end[0] - begin[0], end[1] - begin[1]
            length = math.hypot(dx, dy) or 1
            for k in range(order):
                shift = (k - (order - 1) / 2) * 5
                ox, oy = -dy / length * shift, dx / length * shift
                self.c2d.create_line(begin[0] + ox, begin[1] + oy, end[0] + ox, end[1] + oy,
                                     fill="#3b6cf6", width=2)
            return
        if self.picture:
            n = self.picture
            if not self.moved:
                self.push_undo()
            dx, dy = e.x - self.last[0], e.y - self.last[1]
            if self.resizing:  # keep the proportions
                wide, tall = n["x2"] - n["x"], n["y2"] - n["y"]
                factor = max(20 / wide, (wide + dx) / wide)
                n["x2"], n["y2"] = n["x"] + wide * factor, n["y"] + tall * factor
            else:
                for key, d in (("x", dx), ("y", dy), ("x2", dx), ("y2", dy)):
                    n[key] += d
            self.moved, self.last = True, (e.x, e.y)
            self.draw_2d()
            return
        if self.start is None:
            return
        tool = self.tool.get()
        dx, dy = e.x - self.last[0], e.y - self.last[1]
        if tool == "Pan" or (tool == "Select" and self.picked):
            if tool == "Select" and not self.moved:
                self.push_undo()
            move = self.atoms + self.notes if tool == "Pan" else [self.atoms[i] for i in self.picked]
            for item in move:
                for key, d in (("x", dx), ("y", dy), ("x2", dx), ("y2", dy)):
                    if key in item:
                        item[key] += d
            self.draw_2d()
        elif tool == "Erase":
            self.right_click(e)
        else:
            self.draw_2d()
            if tool == "Select":
                self.c2d.create_rectangle(*self.start, e.x, e.y, dash=(4, 3))
            elif tool == "Chain":
                self.preview_chain(*self.start, e.x, e.y)
            elif tool == "Arrow":
                self.draw_arrow(*self.snap(*self.start), *self.snap(e.x, e.y), e.state & 1)
            elif tool.startswith("Wedge"):
                hit = self.find_atom(*self.start)
                if hit is not None:
                    a = self.atoms[hit]
                    self.c2d.create_line(a["x"], a["y"], *self.wedge_end(hit, e), dash=(4, 3))
            elif tool == "Brackets" or "orbital" in tool:
                self.c2d.create_line(*self.start, e.x, e.y, dash=(4, 3))
        self.moved = True
        self.last = (e.x, e.y)

    def release(self, e):
        if self.start is None:
            return
        tool, (x, y) = self.tool.get(), self.start
        self.start = None
        if tool == "Select" and not self.picked and self.moved:
            self.picked = {i for i, a in enumerate(self.atoms)
                           if min(x, e.x) <= a["x"] <= max(x, e.x)
                           and min(y, e.y) <= a["y"] <= max(y, e.y)}
            self.draw_2d()
        elif tool == "Select" and self.moved:
            self.changed()
        elif tool.startswith("Wedge") and self.find_atom(x, y) is not None:
            hit = self.find_atom(x, y)
            end = self.wedge_end(hit, e)
            self.push_undo()
            new = self.add_atom(*end)
            self.bonds.append([hit, new, 1])
            self.wedges[(hit, new)] = "up" if tool == "Wedge up" else "down"
            self.changed()
        elif tool == "Arrow":
            end = self.snap(e.x, e.y)
            if math.hypot(e.x - x, e.y - y) > 6:  # dragged
                first = self.snap(x, y)
            elif self.arrow_from is None:  # first click
                if end != (e.x, e.y):
                    self.arrow_from = end
                    self.status.config(text="Now click where the arrow should end.")
                self.draw_2d()
                return
            else:
                first = self.arrow_from
            self.arrow_from = None
            (x1, y1), (x2, y2) = first, end
            if first == end:
                self.draw_2d()
                return
            self.push_undo()
            self.notes.append({"kind": "Arrow", "x": x1, "y": y1, "x2": x2, "y2": y2,
                               "flip": e.state & 1, "bend": -0.6 if e.state & 1 else 0.6,
                               "color": self.arrow_color.get(), "width": self.arrow_width.get()})
            self.draw_2d()
        elif tool == "Chain" and self.moved:
            self.add_chain(x, y, e.x, e.y)
        elif tool == "Brackets" or "orbital" in tool:
            self.push_undo()
            x2, y2 = (e.x, e.y) if self.moved else (x + (90 if tool == "Brackets" else 70 if ("bonding" in tool or "–" in tool) else 0),
                                                    y + (60 if tool == "Brackets" else 0 if ("bonding" in tool or "–" in tool) else -36))
            self.notes.append({"kind": tool, "x": x, "y": y, "x2": x2, "y2": y2})
            self.draw_2d()

    def add_atom(self, x, y):
        self.atoms.append({"x": x, "y": y, "el": "C"})
        return len(self.atoms) - 1

    def chain_points(self, x, y, x2, y2):
        hit = self.find_atom(x, y)
        if hit is not None:
            x, y = self.atoms[hit]["x"], self.atoms[hit]["y"]
        angle = math.atan2(y2 - y, x2 - x)
        count = max(1, min(30, round(math.hypot(x2 - x, y2 - y) / (BOND_PX * 0.866))))
        points = [(x, y)]
        for k in range(count):
            turn = angle + (-1) ** k * math.pi / 6
            x, y = x + BOND_PX * math.cos(turn), y + BOND_PX * math.sin(turn)
            points.append((x, y))
        return hit, points

    def preview_chain(self, x, y, x2, y2):
        hit, points = self.chain_points(x, y, x2, y2)
        self.c2d.create_line(*[n for pt in points for n in pt], width=2, fill="#3b6cf6")
        for px, py in points[1:]:
            self.c2d.create_oval(px - 3, py - 3, px + 3, py + 3, fill="#3b6cf6", outline="")
        added = len(points) - (1 if hit is not None else 0)
        self.c2d.create_text(x2 + 14, y2 - 14, anchor="w", fill="#1d4ed8",
                             font=font(13, "bold"), text=f"+{added} C")

    def add_chain(self, x, y, x2, y2):
        hit, points = self.chain_points(x, y, x2, y2)
        self.push_undo()
        prev = hit if hit is not None else self.add_atom(*points[0])
        for point in points[1:]:
            i = self.add_atom(*point)
            self.bonds.append([prev, i, 1])
            prev = i
        self.changed()

    def wedge_end(self, hit, e):
        a = self.atoms[hit]
        if self.moved and math.hypot(e.x - a["x"], e.y - a["y"]) > 14:
            angle = math.atan2(e.y - a["y"], e.x - a["x"])
        else:  # point into the widest gap between existing bonds
            used = sorted(math.atan2(self.atoms[j]["y"] - a["y"], self.atoms[j]["x"] - a["x"])
                          for u, v, _ in self.bonds if hit in (u, v)
                          for j in (u, v) if j != hit)
            angle = -math.pi / 6
            if used:
                gaps = [((used[(i + 1) % len(used)] - t) % math.tau or math.tau, t)
                        for i, t in enumerate(used)]
                gap, begin = max(gaps)
                angle = begin + gap / 2
        return a["x"] + BOND_PX * math.cos(angle), a["y"] + BOND_PX * math.sin(angle)

    def snap(self, x, y):
        """Snap an arrow end to a lone pair, atom or bond middle."""
        targets = []
        for a in self.atoms:
            for px, py in ((0, -15), (15, 0), (0, 15), (-15, 0))[:a.get("lp", 0)]:
                targets.append((a["x"] + px, a["y"] + py))
            targets.append((a["x"], a["y"]))
        for u, v, _ in self.bonds:
            a, b = self.atoms[u], self.atoms[v]
            targets.append(((a["x"] + b["x"]) / 2, (a["y"] + b["y"]) / 2))
        best = min(targets, key=lambda t: math.hypot(t[0] - x, t[1] - y), default=(x, y))
        return best if math.hypot(best[0] - x, best[1] - y) <= 20 else (x, y)

    def arrow_bend(self, n):
        """How far and to which side an arrow bulges (old arrows only stored a flip flag)."""
        bend = float(n["bend"]) if "bend" in n else (-0.6 if n.get("flip") else 0.6)
        return bend, float(n.get("shift", 0.0))

    def arrow_mid(self, n):
        """The point halfway along the curve, where the drag handle sits."""
        cx, cy = self.arrow_control(n["x"], n["y"], n["x2"], n["y2"], self.arrow_bend(n))
        return (n["x"] + 2 * cx + n["x2"]) / 4, (n["y"] + 2 * cy + n["y2"]) / 4

    def arrow_handle_at(self, x, y):
        for n in reversed(self.notes):
            if n["kind"] == "Arrow" and math.hypot(*(a - b for a, b in zip(self.arrow_mid(n), (x, y)))) < 11:
                return n

    def arrow_control(self, x, y, x2, y2, flip):
        if isinstance(flip, tuple):  # (bulge across the line, slide along the line)
            k, s = flip
        else:
            k, s = (flip if isinstance(flip, float) else (-0.6 if flip else 0.6)), 0.0
        return ((x + x2) / 2 + (y2 - y) * k + (x2 - x) * s,
                (y + y2) / 2 - (x2 - x) * k + (y2 - y) * s)

    def draw_arrow(self, x, y, x2, y2, flip, color=None, width=None):
        color = color or self.arrow_color.get()
        width = width or self.arrow_width.get()
        cx, cy = self.arrow_control(x, y, x2, y2, flip)
        pts = []
        for i in range(21):  # stop slightly short at both ends
            t = 0.08 + 0.84 * i / 20
            pts += [(1 - t) ** 2 * x + 2 * t * (1 - t) * cx + t * t * x2,
                    (1 - t) ** 2 * y + 2 * t * (1 - t) * cy + t * t * y2]
        self.c2d.create_line(*pts, width=width, fill=color, arrow=tk.LAST,
                             arrowshape=(8 + width * 1.5, 10 + width * 2, 3 + width * 1.2))

    def add_conformer(self, x, y):
        self.push_undo()
        atoms, bonds = conformers.editor_shape(self.ring.get(), BOND_PX)
        base = len(self.atoms)
        for ax, ay, fx, fy, face in atoms:
            i = self.add_atom(x + ax, y + ay)
            self.atoms[i].update(fx=x + fx, fy=y + fy)  # the same atom seen from above, for R/S
            if face:
                self.atoms[i]["face"] = face
        for i, j in bonds:
            self.bonds.append([base + i, base + j, 1])
        self.changed()

    def add_ring(self, x, y, hit):
        if self.ring.get() in conformers.KINDS:
            self.add_conformer(x, y)
            return
        self.push_undo()
        benzene = self.ring.get() == "Benzene"
        n = 6 if benzene else int(self.ring.get())
        r = BOND_PX / (2 * math.sin(math.pi / n))
        start = -math.pi / 2
        if hit is not None:  # grow away from the existing neighbours
            a = self.atoms[hit]
            near = [self.atoms[v if u == hit else u] for u, v, _ in self.bonds if hit in (u, v)]
            out = math.atan2(sum(a["y"] - b["y"] for b in near),
                             sum(a["x"] - b["x"] for b in near)) if near else 0
            x, y, start = a["x"] + r * math.cos(out), a["y"] + r * math.sin(out), out + math.pi
        ids = [hit if k == 0 and hit is not None else
               self.add_atom(x + r * math.cos(start + 2 * math.pi * k / n),
                             y + r * math.sin(start + 2 * math.pi * k / n)) for k in range(n)]
        for k in range(n):
            self.bonds.append([ids[k], ids[(k + 1) % n], 2 if benzene and k % 2 else 1])
        self.changed()

    def draw_2d(self):
        super().draw_2d()
        c = self.c2d
        for (u, v), style in self.wedges.items():
            if not any({a, b} == {u, v} and o == 1 for a, b, o in self.bonds):
                continue
            a, b = self.atoms[u], self.atoms[v]
            dx, dy = b["x"] - a["x"], b["y"] - a["y"]
            length = math.hypot(dx, dy) or 1
            nx, ny = -dy / length * 6, dx / length * 6
            # stop short of atom labels so the wedge never runs under the letters
            t0, t1 = self.label_gap(u, dx, dy) / length, 1 - self.label_gap(v, dx, dy) / length
            if t1 <= t0:
                continue
            c.create_line(a["x"] + dx * t0, a["y"] + dy * t0, a["x"] + dx * t1,
                          a["y"] + dy * t1, fill="white", width=4)
            if style == "up":
                c.create_polygon(a["x"] + dx * t0 + nx * t0, a["y"] + dy * t0 + ny * t0,
                                 a["x"] + dx * t1 + nx * t1, a["y"] + dy * t1 + ny * t1,
                                 a["x"] + dx * t1 - nx * t1, a["y"] + dy * t1 - ny * t1,
                                 a["x"] + dx * t0 - nx * t0, a["y"] + dy * t0 - ny * t0, fill=INK)
            else:
                for k in range(7):
                    t = t0 + (t1 - t0) * (k + 0.5) / 7
                    x, y = a["x"] + dx * t, a["y"] + dy * t
                    c.create_line(x + nx * t, y + ny * t, x - nx * t, y - ny * t, width=2)
        for i, a in enumerate(self.atoms):
            x, y = a["x"], a["y"]
            if i in self.picked:
                # a tinted halo under the drawing, so bonds and letters stay readable on top
                c.tag_lower(c.create_oval(x - 12, y - 12, x + 12, y + 12, fill=HALO,
                                          outline=ACTIVE_EDGE, width=1))
            spots = [(0, -15)] * bool(a.get("rad")) + [(-4, -15)] * (a.get("rad") == 2)
            for k in range(a.get("lp", 0)):
                px, py = ((0, -15), (15, 0), (0, 15), (-15, 0))[k]
                spots += [(px + abs(py) / 5, py + abs(px) / 5), (px - abs(py) / 5, py - abs(px) / 5)]
            for px, py in spots:
                c.create_oval(x + px - 2, y + py - 2, x + px + 2, y + py + 2, fill=INK)
            if a.get("delta"):
                c.create_text(x + 16, y - 16, text=a["delta"], fill="#7c3aed", font=UI_FONT)
        for n in self.notes:
            x, y, x2, y2 = n["x"], n["y"], n["x2"], n["y2"]
            if n["kind"] == "Arrow":
                self.draw_arrow(x, y, x2, y2, self.arrow_bend(n), n.get("color"), n.get("width"))
                if n is self.arrow_drag or n is self.arrow_hover:  # grab this dot to reshape it
                    hx, hy = self.arrow_mid(n)
                    self.c2d.create_oval(hx - 5, hy - 5, hx + 5, hy + 5, fill="white",
                                         outline=n.get("color") or self.arrow_color.get(), width=2)
                continue
            if n["kind"] == "Image":
                self.draw_picture(n)
                continue
            if n["kind"] == "Pen":
                self.draw_stroke(n)
                continue
            if n["kind"] == "Text":
                if n is not self.editing:
                    c.create_text(x, y, text=n["text"], fill=INK, anchor="nw",
                                  width=x2 - x, font=font(14))
                continue
            if n["kind"] == "Brackets":
                for bx, tick in ((min(x, x2), 8), (max(x, x2), -8)):
                    c.create_line(bx + tick, y, bx, y, bx, y2, bx + tick, y2, width=2)
                c.create_text(max(x, x2) + 10, max(y, y2), text="n", font=font(14, "italic"))
                continue
            self.draw_orbital(n["kind"], x, y, x2 - x, y2 - y)

    def motion(self, e):
        super().motion(e)
        near = (self.arrow_handle_at(e.x, e.y) if self.tool.get() in ("Arrow", "Select")
                and not self.arrow_drag else None)
        if near is self.arrow_skip:
            near = None
        elif near is None:
            self.arrow_skip = None
        if near is not self.arrow_hover:
            self.arrow_hover = near
            self.c2d.config(cursor="fleur" if near else "")
            self.draw_2d()
        if self.tool.get() != "Arrow":
            self.arrow_from = None
            return
        self.draw_2d()
        end = self.snap(e.x, e.y)
        if self.arrow_from:
            self.draw_arrow(*self.arrow_from, *end, e.state & 1)
        for pt in (self.arrow_from, end if end != (e.x, e.y) else None):
            if pt:
                self.c2d.create_oval(pt[0] - 7, pt[1] - 7, pt[0] + 7, pt[1] + 7,
                                     outline="#c026d3", width=2)


class Editor2DStudio(Editor2DTools):
    # ---------- bond drawing ----------
    def pick_bond(self, order):
        if self.sel_bond is not None:  # also change a bond that is already selected
            self.set_bond(order)
        self.tool.set(f"bond{order}")

    def bond_end(self, x, y, e):
        """Where a dragged bond ends: an existing atom, or a snapped new position."""
        start = self.find_atom(x, y)
        if start is not None:
            x, y = self.atoms[start]["x"], self.atoms[start]["y"]
        dragged = math.hypot(e.x - x, e.y - y) > 10
        target = self.find_atom(e.x, e.y) if dragged else None
        if target is not None and target != start:
            return start, (x, y), target, (self.atoms[target]["x"], self.atoms[target]["y"])
        if not dragged and start is not None:
            return start, (x, y), None, self.wedge_end(start, e)
        angle = math.atan2(e.y - y, e.x - x) if dragged else -math.pi / 6
        angle = round(angle / (math.pi / 6)) * (math.pi / 6)
        return start, (x, y), None, (x + BOND_PX * math.cos(angle), y + BOND_PX * math.sin(angle))

    def add_element_bond(self, x, y, e):
        start, begin, target, end = self.bond_end(x, y, e)
        self.push_undo()
        if start is None:
            start = self.add_atom(*begin)
        if target is None:
            target = self.add_atom(*end)
            self.atoms[target]["el"] = self.element
        if not any({a, b} == {start, target} for a, b, _ in self.bonds):
            self.bonds.append([start, target, 1])
        self.selected = self.sel_bond = None
        self.views[self.active] = self.atoms[target]
        self.changed()

    def add_bond(self, x, y, e, order):
        start, begin, target, end = self.bond_end(x, y, e)
        self.push_undo()
        if start is None:
            start = self.add_atom(*begin)
        if target is None:
            target = self.add_atom(*end)
        for bond in self.bonds:
            if {bond[0], bond[1]} == {start, target}:
                bond[2] = order
                break
        else:
            self.bonds.append([start, target, order])
        self.views[self.active] = self.atoms[target]
        self.changed()

    # ---------- 2D zoom (the drawing keeps its own coordinates) ----------
    def set_zoom(self, factor):
        self.view_zoom = min(3.0, max(0.4, self.view_zoom * factor))
        self.zoom_label.config(text=f"{self.view_zoom:.0%}")
        self.draw_2d()

    def apply_zoom(self):
        c, z = self.c2d, self.view_zoom
        if z == 1:
            return
        cx, cy = c.winfo_width() / 2, c.winfo_height() / 2
        for item in c.find_all():
            if "zoomed" in c.gettags(item):
                continue
            c.addtag_withtag("zoomed", item)
            c.scale(item, cx, cy, z, z)
            kind = c.type(item)
            if kind == "text":
                words = c.itemcget(item, "font").split()
                size = next((abs(int(t)) for t in words if t.lstrip("-").isdigit()), 11)
                looks = [t for t in words if t in ("bold", "italic")]
                c.itemconfig(item, font=font(max(5, round(size * z)), *looks))
                c.itemconfig(item, width=float(c.itemcget(item, "width")) * z)
            elif kind not in ("image", "window"):
                c.itemconfig(item, width=float(c.itemcget(item, "width")) * z)

    def zoomed(self, handler):
        """Convert mouse positions back to drawing coordinates."""
        def run(e):
            cx, cy = self.c2d.winfo_width() / 2, self.c2d.winfo_height() / 2
            z = self.view_zoom
            handler(SimpleNamespace(x=cx + (e.x - cx) / z, y=cy + (e.y - cy) / z,
                                    state=e.state))
            self.apply_zoom()
        return run

    def anchor(self, x, y):
        """Which atoms an arrow end touches: one atom, or two for a bond."""
        spots = [((i,), a["x"], a["y"]) for i, a in enumerate(self.atoms)]
        spots += [((u, v), (self.atoms[u]["x"] + self.atoms[v]["x"]) / 2,
                   (self.atoms[u]["y"] + self.atoms[v]["y"]) / 2) for u, v, _ in self.bonds]
        best = min(spots, key=lambda t: math.hypot(t[1] - x, t[2] - y), default=None)
        if best and math.hypot(best[1] - x, best[2] - y) <= 22:
            return best[0]

    # ---------- editing ----------
    def left_click(self, e):
        if e.state & 4:  # holding Ctrl: drag to pan, whichever tool is active
            self.panning, self.last = True, (e.x, e.y)
            self.c2d.config(cursor="fleur")
            return
        hit = self.find_atom(e.x, e.y)
        self.commit_text()
        if self.tool.get() in ("Arrow", "Select") and self.arrow_from is None:
            grabbed = self.arrow_handle_at(e.x, e.y)
            if grabbed:  # drag the middle of an existing arrow to reshape it
                self.push_undo()
                self.arrow_drag = grabbed
                return
        if self.tool.get() == "Select" and hit is None:
            self.picture = next((n for n in reversed(self.notes) if n["kind"] == "Image"
                                 and n["x"] <= e.x <= n["x2"] and n["y"] <= e.y <= n["y2"]), None)
            if self.picture:
                n = self.picture
                self.resizing = e.x > n["x2"] - 16 and e.y > n["y2"] - 16
                self.last, self.moved, self.start = (e.x, e.y), False, None
                return
        if self.tool.get() == "Pen":
            self.push_undo()
            # points are offsets from the start, so panning moves the whole stroke
            self.stroke = {"kind": "Pen", "x": e.x, "y": e.y, "x2": e.x, "y2": e.y,
                           "points": [[0, 0]], "color": self.pen_color.get(),
                           "width": self.pen_width.get()}
            self.notes.append(self.stroke)
            self.draw_2d()
            return
        if self.tool.get() == "Draw" and not self.plain_click:
            self.pressed = e
            return
        if self.tool.get().startswith("bond"):
            order = int(self.tool.get()[-1])
            found = self.find_bond(e.x, e.y) if hit is None else None
            if found is not None:  # clicking a bond changes its type
                self.sel_bond = found
                self.set_bond(order)
                self.sel_bond = None
                self.draw_2d()
                return
            self.start = self.last = (e.x, e.y)
            self.moved = False
            return
        if self.tool.get() == "Text":
            self.start = self.last = (e.x, e.y)
            self.moved = False
            self.grabbed = next((n for n in reversed(self.notes) if n["kind"] == "Text"
                                 and n["x"] <= e.x <= n["x2"] and n["y"] <= e.y <= n["y"] + 40), None)
            return
        elif self.tool.get() == "Select" and e.state & 1 and hit is not None:
            group = {hit}
            for _ in self.atoms:
                group |= {j for u, v, _ in self.bonds if u in group or v in group for j in (u, v)}
            self.picked |= group
            self.draw_2d()
            self.draw_3d()
        else:
            super().left_click(e)
        bond = self.sel_bond
        i = hit if hit is not None else self.selected
        if i is None and bond is not None:
            i = self.bonds[bond][0]
        if i is not None and i < len(self.atoms):
            self.views[self.active] = self.atoms[i]
            self.draw_3d()

    def draw_stroke(self, n):
        pts = [v for dx, dy in n["points"] for v in (n["x"] + dx, n["y"] + dy)]
        if len(pts) == 2:  # a single click leaves a dot
            pts += [pts[0] + 0.5, pts[1]]
        self.c2d.create_line(*pts, fill=n["color"], width=n["width"],
                             capstyle=tk.ROUND, joinstyle=tk.ROUND)

    def drag_2d(self, e):
        if self.panning:
            dx, dy = e.x - self.last[0], e.y - self.last[1]
            for item in self.atoms + self.notes:
                for key, d in (("x", dx), ("y", dy), ("x2", dx), ("y2", dy)):
                    if key in item:
                        item[key] += d
            self.last = (e.x, e.y)
            self.draw_2d()
            return
        if self.arrow_drag:
            n = self.arrow_drag
            mx, my = (n["x"] + n["x2"]) / 2, (n["y"] + n["y2"]) / 2
            dx, dy = n["x2"] - n["x"], n["y2"] - n["y"]  # along the arrow
            qx, qy = dy, -dx  # across the arrow
            size = (dx * dx + dy * dy) or 1
            # put the middle of the curve under the mouse: up/down bends it, left/right slides it
            n["bend"] = max(-4.0, min(4.0, 2 * ((e.x - mx) * qx + (e.y - my) * qy) / size))
            n["shift"] = max(-1.5, min(1.5, 2 * ((e.x - mx) * dx + (e.y - my) * dy) / size))
            self.draw_2d()
            return
        if self.tool.get() == "Pen" and self.stroke:
            n = self.stroke
            n["points"].append([e.x - n["x"], e.y - n["y"]])
            self.draw_2d()
            return
        if self.tool.get() != "Text" or self.start is None:
            return super().drag_2d(e)
        if not self.moved and math.hypot(e.x - self.start[0], e.y - self.start[1]) < 5:
            return
        if self.grabbed:  # move an existing box
            if not self.moved:
                self.push_undo()
            dx, dy = e.x - self.last[0], e.y - self.last[1]
            for key, d in (("x", dx), ("y", dy), ("x2", dx), ("y2", dy)):
                self.grabbed[key] += d
            self.draw_2d()
        else:  # size a new box
            self.draw_2d()
            self.c2d.create_rectangle(*self.start, e.x, e.y, dash=(4, 3))
        self.moved, self.last = True, (e.x, e.y)

    def release(self, e):
        if self.panning:
            self.panning = False
            self.c2d.config(cursor="")
            return
        if self.arrow_drag:
            self.arrow_skip, self.arrow_drag, self.arrow_hover = self.arrow_drag, None, None
            self.changed()  # the dot stays hidden until the mouse leaves it
            return
        if self.pressed:
            first, self.pressed = self.pressed, None
            if math.hypot(e.x - first.x, e.y - first.y) > 10:
                self.add_element_bond(first.x, first.y, e)
            else:
                self.plain_click = True
                self.left_click(first)
                self.plain_click = False
                self.start = None
            return
        if self.tool.get().startswith("bond"):
            if self.start:
                (x, y), self.start = self.start, None
                self.add_bond(x, y, e, int(self.tool.get()[-1]))
            return
        if self.picture:
            self.picture = None
            return
        if self.tool.get() == "Pen":
            self.stroke = None
            return
        if self.tool.get() == "Text" and self.start:
            (x, y), self.start = self.start, None
            if self.grabbed:
                if not self.moved:
                    self.open_text(self.grabbed)
            else:
                wide = abs(e.x - x) if self.moved else 180
                left = min(x, e.x) if self.moved else x
                top = min(y, e.y) if self.moved else y
                self.open_text({"kind": "Text", "x": left, "y": top, "x2": left + max(wide, 60),
                                "y2": top, "text": ""})
            return
        super().release(e)
        if self.tool.get() == "Select" and self.picked:
            self.views[self.active] = self.atoms[max(self.picked)]
        self.draw_3d()

    def open_text(self, note):
        self.editing = note
        self.editor = tk.Text(self.c2d, font=font(14), wrap="word", height=3,
                              relief=tk.FLAT, bd=0, undo=True, fg=INK, highlightthickness=1,
                              highlightbackground=ACTIVE_EDGE, highlightcolor=ACTIVE_EDGE)
        self.editor.insert("1.0", note["text"])
        self.editor.bind("<Escape>", lambda _e: self.commit_text())
        self.draw_2d()
        self.editor.focus_set()

    def commit_text(self):
        if not self.editor:
            return
        note, text = self.editing, self.editor.get("1.0", "end-1c").strip()
        self.editor.destroy()
        self.editor = self.editing = None
        if text != note["text"]:
            self.push_undo()
            if note not in self.notes:
                self.notes.append(note)
            note["text"] = text
            if not text:
                self.notes.remove(note)
        self.draw_2d()

    def draw_2d(self):
        super().draw_2d()
        if getattr(self, "editor", None):
            n = self.editing
            self.c2d.create_window(n["x"], n["y"], window=self.editor, anchor="nw",
                                   width=n["x2"] - n["x"])
        if getattr(self, "show_aromatic", False):
            self.draw_aromaticity()
        if getattr(self, "show_chiral", False):
            self.draw_chirality()
        self.apply_zoom()

    def draw_chirality(self):
        c = self.c2d
        for center in self.stereo()[1]:
            a = self.atoms[center["atom"]]
            color = stereochemistry.COLORS[center["label"]]
            x, y = a["x"] + 17, a["y"] - 17
            c.create_oval(a["x"] - 15, a["y"] - 15, a["x"] + 15, a["y"] + 15, outline=color,
                          width=2, dash=(3, 2) if center["label"] == "?" else ())
            c.create_oval(x - 9, y - 9, x + 9, y + 9, fill="white", outline=color, width=2)
            c.create_text(x, y, text=center["label"], fill=color, font=font(11, "bold"))

    def draw_aromaticity(self):
        c = self.c2d
        for number, ring in enumerate(self.rings(), 1):
            points = [(self.atoms[i]["x"], self.atoms[i]["y"]) for i in ring["atoms"]]
            shape = c.create_polygon(*[v for p in points for v in p], outline="",
                                     fill=aromaticity.COLORS[ring["kind"]])
            c.tag_lower(shape)  # behind the bonds
            x, y = (sum(v) / len(points) for v in zip(*points))
            c.create_text(x, y, text=f"{number}\n{ring['kind'].replace('-aromatic', '')}",
                          justify=tk.CENTER, fill=INK, font=font(8, "bold"))

    def draw_orbital(self, kind, x, y, dx, dy):
        c, name = self.c2d, kind.replace(" orbital", "")
        blue, shade = "#2563eb", "#bfd4ff"

        def lobe(x, y, ax, ay, fill):
            pts = []
            for i in range(32):
                a = math.tau * i / 32
                t = (1 - math.cos(a)) / 2
                wide = 0.36 * math.sin(a) * (0.45 + 0.55 * t)
                pts += [x + ax * t - ay * wide, y + ay * t + ax * wide]
            c.create_polygon(pts, fill=fill, outline=blue, width=2)

        def oval(u, v, along, across, fill, line=blue):
            # centre (u, v) and radii are in units of the drag vector
            pts = []
            for i in range(32):
                a = math.tau * i / 32
                s, t = u + along * math.cos(a), v + across * math.sin(a)
                pts += [x + dx * s - dy * t, y + dy * s + dx * t]
            c.create_polygon(pts, fill=fill, outline=line, width=2)

        def tear(u0, v0, du, dv, fill, line=blue, wf=0.36):
            # teardrop lobe: narrow end on the nucleus at (u0, v0), pointing along (du, dv)
            pts = []
            for i in range(32):
                a = math.tau * i / 32
                t = (1 - math.cos(a)) / 2
                w = wf * math.sin(a) * (0.45 + 0.55 * t)
                s, r = u0 + du * t - dv * w, v0 + dv * t + du * w
                pts += [x + dx * s - dy * r, y + dy * s + dx * r]
            c.create_polygon(pts, fill=fill, outline=line, width=2)

        pink, pink_line, soft, soft_line = "#f6a6a6", "#d9605f", "#a7bdeb", "#4b6fc4"
        if "–" in name:  # sigma overlap of two different orbitals, drag from nucleus to nucleus
            def draw_one(kind, u, toward):
                if kind == "s":
                    oval(u, 0, 0.5, 0.5, shade)
                elif kind == "spⁿ":  # big lobe at the partner, small back lobe
                    tear(u, 0, toward * 0.65, 0, shade)
                    tear(u, 0, -toward * 0.26, 0, "white", wf=0.4)
                elif kind == "pz":
                    tear(u, 0, toward * 0.58, 0, shade)
                    tear(u, 0, -toward * 0.58, 0, "white")
                elif kind == "dz²":  # two lobes on the axis with a ring round the middle
                    tear(u, 0, toward * 0.55, 0, shade)
                    tear(u, 0, -toward * 0.55, 0, shade)
                    oval(u, 0, 0.05, 0.2, "")
                else:  # dx²−y²: lobes on the axis and across it
                    tear(u, 0, toward * 0.5, 0, shade)
                    tear(u, 0, -toward * 0.5, 0, shade)
                    tear(u, 0, 0, 0.5, "white")
                    tear(u, 0, 0, -0.5, "white")

            left, right = name.replace(" σ", "").split("–")
            draw_one(left, 0, 1)
            draw_one(right, 1, -1)
            c.create_text(x + dx / 2, y + dy / 2 + max(math.hypot(dx, dy), 40) * 0.75,
                          text=f"{left} – {right}", fill=INK, font=UI_FONT)
            for px, py in ((x, y), (x + dx, y + dy)):
                c.create_oval(px - 3, py - 3, px + 3, py + 3, fill=INK)
        elif name.startswith("d"):
            size = max(math.hypot(dx, dy), 40)
            # oblique axes: x towards the viewer, y to the right, z up
            axes = {"x": (-0.6, 0.5), "y": (1, 0), "z": (0, -1)}
            for label, (ax, ay) in axes.items():
                ex, ey = ax * size * 1.3, ay * size * 1.3
                c.create_line(x - ex, y - ey, x + ex, y + ey, dash=(3, 3), fill="#7b8794")
                c.create_text(x + ex * 1.12, y + ey * 1.12, text=label, fill=INK, font=UI_FONT)

            def arm(vx, vy, phase, k=1.0):
                lobe(x, y, vx * size * k, vy * size * k, shade if phase > 0 else "white")

            if name == "dz²":
                arm(0, -1, 1)
                arm(0, 1, 1)
                ring = []
                for i in range(32):
                    a = math.tau * i / 32
                    ring += [x + size * 0.55 * math.cos(a), y + size * 0.2 * math.sin(a)]
                c.create_polygon(ring, fill="", outline=blue, width=4)
            elif name == "dx²−y²":
                for axis, phase in (("x", 1), ("y", -1)):
                    for sign in (1, -1):
                        arm(sign * axes[axis][0], sign * axes[axis][1], phase)
            else:  # dxy, dxz, dyz: lobes sit between the two named axes
                first, second = axes[name[1]], axes[name[2]]
                for i in (1, -1):
                    for j in (1, -1):
                        arm((i * first[0] + j * second[0]) * 0.75,
                            (i * first[1] + j * second[1]) * 0.75, i * j)
            c.create_text(x, y + size * 1.55, text=name, fill=INK, font=UI_FONT)
        elif name == "s":
            r = math.hypot(dx, dy)
            c.create_oval(x - r, y - r, x + r, y + r, outline=blue, fill=shade, width=2)
        elif name == "p":
            lobe(x, y, dx, dy, shade)
            lobe(x, y, -dx, -dy, "white")
        elif name.startswith("sp"):
            angles = {"sp": (0, 180), "sp2": (0, 120, 240), "sp3": (0, 109.5, 225, 260)}[name]
            for k, deg in enumerate(angles):
                a = math.radians(deg)
                size = 0.7 if name == "sp3" and k > 1 else 1  # out-of-plane pair
                ax = (dx * math.cos(a) - dy * math.sin(a)) * size
                ay = (dx * math.sin(a) + dy * math.cos(a)) * size
                lobe(x, y, ax, ay, shade)
        else:
            if name == "σ bonding":
                oval(0.5, 0, 0.5, 0.22, pink, pink_line)  # big in-phase lobe between the nuclei
                tear(0, 0, -0.24, 0, soft, soft_line, 0.4)  # small opposite-phase back lobes
                tear(1, 0, 0.24, 0, soft, soft_line, 0.4)
            elif name == "σ* antibonding":
                tear(0, 0, -0.7, 0, pink, pink_line)  # big lobes point away, with a node between
                tear(0, 0, 0.3, 0, soft, soft_line, 0.4)
                tear(1, 0, 0.7, 0, soft, soft_line)
                tear(1, 0, -0.3, 0, pink, pink_line, 0.4)
            elif name == "π bonding":
                oval(0.5, -0.32, 0.72, 0.24, shade)
                oval(0.5, 0.32, 0.72, 0.24, "white")
            else:  # π* antibonding
                for u in (0, 1):
                    for v in (-0.34, 0.34):
                        oval(u, v, 0.27, 0.3, shade if (u == 0) == (v < 0) else "white")
            if "*" in name:  # nodal plane
                c.create_line(x + dx / 2 + dy * 0.6, y + dy / 2 - dx * 0.6,
                              x + dx / 2 - dy * 0.6, y + dy / 2 + dx * 0.6, dash=(5, 4))
            for px, py in ((x, y), (x + dx, y + dy)):
                c.create_oval(px - 3, py - 3, px + 3, py + 3, fill=INK)

    def right_click(self, e):
        if self.find_atom(e.x, e.y) is None and self.find_bond(e.x, e.y) is None:
            for n in reversed(self.notes):
                if (n["kind"] == "Image" and n["x"] <= e.x <= n["x2"]
                        and n["y"] <= e.y <= n["y2"]):
                    self.push_undo()
                    self.notes.remove(n)
                    self.draw_2d()
                    return
        for n in reversed(self.notes):
            if n["kind"] == "Pen" and any(
                    math.hypot(n["x"] + dx - e.x, n["y"] + dy - e.y) < 8
                    for dx, dy in n["points"]):
                self.push_undo()
                self.notes.remove(n)
                self.draw_2d()
                return
        super().right_click(e)
        self.draw_3d()

    def optimize_2d(self):
        if not self.atoms:
            return
        try:
            mol = self.to_mol()
            Chem.SanitizeMol(mol)
            self.apply_stereo(mol)
            rdDepictor.Compute2DCoords(mol)
            Chem.WedgeMolBonds(mol, mol.GetConformer())
        except Exception as exc:
            self.status.config(text=f"Can't tidy this drawing: {exc}")
            return
        arrows = [(n, self.anchor(n["x"], n["y"]), self.anchor(n["x2"], n["y2"]))
                  for n in self.notes if n["kind"] == "Arrow"]
        self.push_undo()
        xy = mol.GetConformer().GetPositions()[:, :2] * [1, -1] * (BOND_PX / 1.5)
        old = np.array([[a["x"], a["y"]] for a in self.atoms])
        xy += old.mean(axis=0) - xy.mean(axis=0)
        for a, (x, y) in zip(self.atoms, xy):
            a["x"], a["y"] = float(x), float(y)
        styles = {Chem.BondDir.BEGINWEDGE: "up", Chem.BondDir.BEGINDASH: "down"}
        self.wedges = {(b.GetBeginAtomIdx(), b.GetEndAtomIdx()): styles[b.GetBondDir()]
                       for b in mol.GetBonds() if b.GetBondDir() in styles}
        for note, a, b in arrows:
            for ids, kx, ky in ((a, "x", "y"), (b, "x2", "y2")):
                if ids:
                    note[kx], note[ky] = (float(v) for v in xy[list(ids)].mean(axis=0))
        self.changed()
