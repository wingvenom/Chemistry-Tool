"""Copy/paste, dragging the selection, and the functional-group menu for the 2D drawer."""
import math
import tkinter as tk

from engines import groups
from ui.theme import BOND_PX


class Editor2DExtras:
    """Mixed in ahead of the other editor classes; call setup_extras() once they exist."""

    def setup_extras(self):
        self.clipboard, self.pointer, self.group, self.grab = ([], [], {}), None, None, None
        for mod in ("Control", "Command"):
            for key, action in (("c", self.copy_selection), ("v", self.paste)):
                try:  # Command only exists on a Mac
                    self.shortcut(f"<{mod}-{key}>", action)
                except tk.TclError:
                    pass
        self.c2d.bind("<Motion>", self.track_pointer, add="+")
        self.c2d.bind("<Leave>", lambda _e: setattr(self, "pointer", None), add="+")

    def track_pointer(self, e):
        cx, cy, z = self.c2d.winfo_width() / 2, self.c2d.winfo_height() / 2, self.view_zoom
        self.pointer = (cx + (e.x - cx) / z, cy + (e.y - cy) / z)

    # ---------- copy and paste ----------
    def selection(self):
        """Atoms picked with Select, or else the highlighted bond or atom."""
        if self.picked:
            return sorted(i for i in self.picked if i < len(self.atoms))
        if self.sel_bond is not None and self.sel_bond < len(self.bonds):
            return sorted(self.bonds[self.sel_bond][:2])
        if self.selected is not None and self.selected < len(self.atoms):
            return [self.selected]
        return []

    def copy_selection(self):
        ids = self.selection()
        if not ids:
            self.status.config(text="Nothing selected. Use Select: drag a box, or Shift-click a molecule.")
            return
        new = {old: k for k, old in enumerate(ids)}
        self.clipboard = (
            [dict(self.atoms[i]) for i in ids],
            [[new[u], new[v], o] for u, v, o in self.bonds if u in new and v in new],
            {(new[u], new[v]): style for (u, v), style in self.wedges.items() if u in new and v in new})
        self.status.config(text=f"Copied {len(ids)} atom(s). Press Ctrl+V to paste at the mouse.")

    def paste(self):
        atoms, bonds, wedges = self.clipboard
        if not atoms:
            self.status.config(text="Copy something first.")
            return
        cx = sum(a["x"] for a in atoms) / len(atoms)
        cy = sum(a["y"] for a in atoms) / len(atoms)
        x, y = self.pointer or (cx + 40, cy + 40)
        self.push_undo()
        base = len(self.atoms)
        for atom in atoms:
            copy = dict(atom)
            for key in ("x", "fx"):
                if key in copy:
                    copy[key] += x - cx
            for key in ("y", "fy"):
                if key in copy:
                    copy[key] += y - cy
            self.atoms.append(copy)
        self.bonds += [[base + u, base + v, o] for u, v, o in bonds]
        self.wedges.update({(base + u, base + v): style for (u, v), style in wedges.items()})
        # leave the new copy selected so it can be dragged straight away
        self.tool.set("Select")
        self.picked = set(range(base, len(self.atoms)))
        self.selected = self.sel_bond = None
        self.changed()

    # ---------- functional groups ----------
    def group_menu(self):
        self.popup([(name, lambda n=name: self.pick_group(n)) for name in groups.ADD_MENU])

    def pick_group(self, name):
        self.group = name
        self.tool.set("Group")
        self.status.config(text=f"{name}: click an atom to attach it, or empty space to place it.")

    def add_group(self, x, y, hit):
        """Bond the chosen group to atom `hit`, pointing away from its neighbours."""
        angle = -math.pi / 6
        if hit is not None:
            a = self.atoms[hit]
            used = sorted(math.atan2(self.atoms[j]["y"] - a["y"], self.atoms[j]["x"] - a["x"])
                          for u, v, _ in self.bonds if hit in (u, v) for j in (u, v) if j != hit)
            if used:  # the middle of the widest gap
                gap, start = max(((used[(k + 1) % len(used)] - t) % math.tau or math.tau, t)
                                 for k, t in enumerate(used))
                angle = start + gap / 2
            angle = round(angle / (math.pi / 6)) * (math.pi / 6)
            x, y = a["x"] + BOND_PX * math.cos(angle), a["y"] + BOND_PX * math.sin(angle)
        atoms, bonds = groups.place(self.group, x, y, angle, BOND_PX)
        self.push_undo()
        base = len(self.atoms)
        self.atoms += atoms
        self.bonds += [[base + u, base + v, o] for u, v, o in bonds]
        if hit is not None:
            self.bonds.append([hit, base, 1])
        self.changed()

    # ---------- clicking and dragging ----------
    def left_click(self, e):
        self.grab = None
        if e.state & 4:  # Ctrl still pans
            return super().left_click(e)
        tool = self.tool.get()
        if tool == "Group":
            self.commit_text()
            self.c2d.focus_set()
            self.start = None
            self.add_group(e.x, e.y, self.find_atom(e.x, e.y))
        elif tool == "Select":
            self.select_press(e)
        else:
            super().left_click(e)

    def select_press(self, e):
        """The editor picks as usual; also note what a drag from here should move."""
        before, hit = set(self.picked), self.find_atom(e.x, e.y)
        self.start = None
        super().left_click(e)
        if hit is not None:
            if e.state & 1:  # Shift picked the molecule: let the same press drag it
                self.start = self.last = (e.x, e.y)
                self.moved = False
        elif self.start is not None:  # not on an arrow or a picture
            if self.inside(before, e.x, e.y):
                self.grab = before
            else:
                bond = self.find_bond(e.x, e.y)
                if bond is not None:
                    self.grab = self.molecule(self.bonds[bond][0])

    def inside(self, ids, x, y):
        atoms = [self.atoms[i] for i in ids if i < len(self.atoms)]
        return (len(atoms) > 1
                and min(a["x"] for a in atoms) - 12 <= x <= max(a["x"] for a in atoms) + 12
                and min(a["y"] for a in atoms) - 12 <= y <= max(a["y"] for a in atoms) + 12)

    def molecule(self, atom):
        """Every atom joined to this one."""
        found, todo = {atom}, [atom]
        while todo:
            i = todo.pop()
            for u, v, _ in self.bonds:
                for j, k in ((u, v), (v, u)):
                    if j == i and k not in found:
                        found.add(k)
                        todo.append(k)
        return found

    def drag_2d(self, e):
        if self.grab and self.start is not None:
            if math.hypot(e.x - self.start[0], e.y - self.start[1]) < 4:
                return  # still just a click
            self.picked, self.grab, self.sel_bond = self.grab, None, None
        super().drag_2d(e)
