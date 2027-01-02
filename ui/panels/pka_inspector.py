"""Live pKa inspector: a zoomable view of whatever is drawn on the 2D side."""
import math
import tkinter as tk
from tkinter import ttk

from engines import acid_base_engine as engine
from ui.panels.widgets import Debounce
from ui.theme import BAR, CARD, EDGE, HALO, INK, LABEL, MUTED, NOTE, PURPLE, UI_FONT, font

ACID, BASE, OTHER = "#c0262d", "#1d4ed8", "#9aa0aa"
LEAST = "#15803d"
ZOOM_MIN, ZOOM_MAX = 0.4, 5.0
# what each inspector is about
MODES = {
    "pka": {"kind": "acid", "ring": ACID, "word": "acidic", "most": "MOST ACIDIC",
            "least": "LEAST ACIDIC", "unit": "pKa", "none": "no acidic H",
            "legend": ("Red ring: most acidic proton (lowest pKa)", "Grey dot: another acidic site",
                       "Red dashed box: the most acidic molecule",
                       "Green dashed box: the least acidic molecule")},
    "pkb": {"kind": "base", "ring": BASE, "word": "basic", "most": "MOST BASIC",
            "least": "LEAST BASIC", "unit": "pKb", "none": "no basic site",
            "legend": ("Blue ring: most basic site (lowest pKb)", "Grey dot: another basic site",
                       "Blue dashed box: the most basic molecule",
                       "Green dashed box: the least basic molecule")},
    # the reaction between two of the molecules
    "eq": {"legend": (("Red ring and box: the acid, and the H it gives up", ACID),
                      ("Blue ring and box: the base, and where it takes the H", BASE),
                      ("Thick rings: the reaction goes to the right", INK))},
}


def number(site):
    """The value shown for a site: pKa for an acid, pKb for a base."""
    return f"{site.pka if site.kind == 'acid' else site.pkb:.3g}"




class LocalModel:
    """Stand-in for the 2D editor when the panel is opened on its own."""

    def __init__(self):
        self.atoms, self.bonds, self.listeners = [], [], []

    def subscribe(self, callback):
        self.listeners.append(callback)
        return lambda: callback in self.listeners and self.listeners.remove(callback)

    def changed(self):
        for callback in list(self.listeners):
            callback()


class PkaInspector(tk.Frame):
    def __init__(self, parent, source=None, mode="pka"):
        """source: the 2D editor (anything with atoms, bonds and subscribe)."""
        super().__init__(parent, bg="white", width=100, height=100)
        self.grid_propagate(False)
        self.model = source if source is not None else LocalModel()
        self.mode = mode
        self.view_height = 0
        self.molecules, self.selected = [], None      # selected = (atom dict or None, atom index)
        self.zoom, self.pan = 1.0, [0.0, 0.0]          # on top of fit-to-window
        self.scale, self.size = 1.0, 1.0               # drawing and symbol scale
        self.press, self.positions = None, []
        self.legend_on = tk.BooleanVar(self, True)
        self._build()
        self.live = Debounce(self, self.refresh, delay=60)
        self.unsubscribe = self.model.subscribe(self.live)
        self.bind("<Destroy>", self._destroyed, add="+")
        self.refresh()

    # ---------- layout ----------
    def _build(self):
        self.columnconfigure(0, weight=1)
        self.rowconfigure(0, weight=1)
        view = tk.Canvas(self, bg="white", highlightthickness=0, width=50, height=50)
        bar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=view.yview)
        view.config(yscrollcommand=bar.set)
        view.grid(row=0, column=0, sticky="nsew")
        bar.grid(row=0, column=1, sticky="ns")
        body = tk.Frame(view, bg="white", padx=10, pady=6)
        window = view.create_window(0, 0, window=body, anchor="nw")
        body.columnconfigure(0, weight=1)
        body.bind("<Configure>", lambda _e: view.config(scrollregion=view.bbox("all")))

        def resize(e):
            view.itemconfig(window, width=e.width)
            self.view_height = e.height
            self.fit_height()
            for label in (self.info, self.equilibrium, self.flags, self.hint, self.ranking):
                label.config(wraplength=max(220, e.width - 50))

        view.bind("<Configure>", resize)
        wheel = lambda e: view.yview_scroll(-1 if e.num == 4 or e.delta > 0 else 1, "units")
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.bind("<Enter>", lambda _e, s=seq: self.bind_all(s, wheel), add="+")
        # hand the wheel back to the panel, so the calculators still scroll afterwards
        self.bind("<Leave>", lambda _e: self.master.event_generate("<Enter>"), add="+")

        tools = tk.Frame(body, bg=BAR, padx=3, pady=3)
        tools.grid(sticky="ew")
        for text, command in (("−", lambda: self.zoom_by(1 / 1.25)), ("+", lambda: self.zoom_by(1.25)),
                              ("Fit", self.reset_view)):
            tk.Button(tools, text=text, command=command, relief=tk.FLAT, bd=0, highlightthickness=0, bg=CARD, fg=PURPLE,
                      font=UI_FONT, width=3).pack(side=tk.LEFT, padx=(0, 4))
        self.zoom_label = tk.Label(tools, text="100%", bg=BAR, fg=INK, font=UI_FONT, width=5)
        self.zoom_label.pack(side=tk.LEFT)
        tk.Label(tools, text="Scroll to zoom, drag to move", bg=BAR, fg=MUTED).pack(side=tk.LEFT, padx=6)
        tk.Checkbutton(tools, text="Legend", variable=self.legend_on, command=self.show_legend,
                       bg=BAR, fg=INK, activebackground=BAR, highlightthickness=0).pack(side=tk.RIGHT)

        self.canvas = tk.Canvas(body, bg="white", height=420, width=50, highlightthickness=1,
                                highlightbackground=EDGE, cursor="fleur")
        self.canvas.grid(sticky="ew", pady=(4, 0))
        self.canvas.bind("<Button-1>", self.on_press)
        self.canvas.bind("<B1-Motion>", self.on_drag)
        self.canvas.bind("<ButtonRelease-1>", self.on_release)
        self.canvas.bind("<Configure>", lambda _e: self.redraw())
        self.canvas.bind("<Enter>", lambda _e: self.refresh())  # picks up moves made by panning in 2D
        # "break" keeps the wheel from also scrolling the page
        self.canvas.bind("<MouseWheel>", lambda e: self.zoom_by(1.15 if e.delta > 0 else 1 / 1.15, e.x, e.y) or "break")
        self.canvas.bind("<Button-4>", lambda e: self.zoom_by(1.15, e.x, e.y) or "break")
        self.canvas.bind("<Button-5>", lambda e: self.zoom_by(1 / 1.15, e.x, e.y) or "break")

        self.ranking = tk.Label(body, bg="#fdeceb", fg=INK, justify=tk.LEFT, anchor="w",
                                font=UI_FONT, padx=8, pady=6)
        self.ranking.grid(sticky="ew", pady=(4, 0))

        self.legend = tk.Frame(body, bg=CARD, padx=8, pady=3)
        self.legend.grid(sticky="ew")
        self.build_legend()

        self.equilibrium = tk.Label(body, bg=CARD, fg=PURPLE, justify=tk.LEFT, anchor="w",
                                    font=font(11, "bold"), padx=8, pady=6)
        self.equilibrium.grid(sticky="ew")
        self.info = tk.Label(body, bg=NOTE, fg=INK, justify=tk.LEFT, anchor="w",
                             font=UI_FONT, padx=8, pady=6)
        self.info.grid(sticky="ew", pady=4)
        self.flags = tk.Label(body, bg="white", fg=ACID, justify=tk.LEFT, anchor="w", font=UI_FONT)
        self.flags.grid(sticky="ew")
        self.hint = tk.Label(body, bg="white", fg=MUTED, justify=tk.LEFT, anchor="w",
                             text="All pKa values are heuristic estimates for the functional group "
                                  "in water, not experimental values for this molecule.")
        self.hint.grid(sticky="ew", pady=(4, 0))
        self.show_mode()

    def build_legend(self):
        for child in self.legend.winfo_children():
            child.destroy()
        info = MODES[self.mode]
        rows = info["legend"] if self.mode == "eq" else zip(info["legend"], (info["ring"], OTHER,
                                                                             info["ring"], LEAST))
        for row, (text, color) in enumerate(rows):
            tk.Label(self.legend, text="●", fg=color, bg=CARD).grid(row=row, column=0)
            tk.Label(self.legend, text=text, fg=INK, bg=CARD, anchor="w").grid(row=row, column=1, sticky="w")

    def set_mode(self, mode):
        """"pka" looks at acidity, "pkb" at basicity, "eq" at the reaction between two."""
        if mode != self.mode:
            self.mode = mode
            self.build_legend()
            self.show_mode()
            self.redraw()
            self.describe()

    def show_mode(self):
        """The reaction belongs to the equilibrium tab only."""
        if self.mode != "eq":
            self.equilibrium.grid_remove()
        self.fit_height()

    def fit_height(self):
        """The drawing gets most of the room, less on the equilibrium tab so the answer shows."""
        tall = self.view_height
        self.canvas.config(height=max(220, int(tall * 0.45)) if self.mode == "eq"
                           else max(460, int(tall * 0.8)))

    def show_legend(self):
        self.legend.grid() if self.legend_on.get() else self.legend.grid_remove()

    def _destroyed(self, event):
        if event.widget is self and self.unsubscribe:
            self.unsubscribe()
            self.unsubscribe = None
            if self.live.job:
                try:
                    self.after_cancel(self.live.job)
                except tk.TclError:
                    pass

    # ---------- state ----------
    def refresh(self):
        """Read the drawing again and redraw everything."""
        if not self.winfo_exists():
            return
        try:
            self.molecules = engine.analyze(self.model.atoms, self.model.bonds)
        except Exception as exc:  # half-finished edits must never take the window down
            self.molecules = [engine.Molecule([], error=f"Can't read this drawing: {exc}")]
        if self.selected is not None:
            atom = self.selected[0]
            index = next((i for i, a in enumerate(self.model.atoms) if a is atom), None)
            self.selected = None if index is None else (atom, index)
        self.redraw()
        self.describe()

    def molecule_of(self, atom_index):
        return next((m for m in self.molecules if atom_index in m.atoms), None)

    def numbered(self):
        """Molecules numbered as you'd read the drawing: top to bottom, then left to right."""
        atoms = self.model.atoms
        real = [m for m in self.molecules if not m.spectator and m.atoms]
        span = lambda m, k: (min(atoms[i][k] for i in m.atoms), max(atoms[i][k] for i in m.atoms))
        rows = []  # [lowest edge, molecules] for each group that overlaps vertically
        for m in sorted(real, key=lambda m: span(m, "y")[0]):
            top, bottom = span(m, "y")
            if rows and top <= rows[-1][0]:
                rows[-1][0] = max(rows[-1][0], bottom)
                rows[-1][1].append(m)
            else:
                rows.append([bottom, [m]])
        return [m for _, row in rows for m in sorted(row, key=lambda m: span(m, "x")[0])]

    def number_of(self, molecule):
        return next(n for n, m in enumerate(self.numbered(), 1) if m is molecule)

    def ranked(self):
        rank = engine.rank_by_acidity if self.mode == "pka" else engine.rank_by_basicity
        order = self.numbered()
        # sorting is stable, so equal estimates stay in drawing order
        return rank([m for m in order]) if order else []

    def value(self, molecule):
        return (molecule.most_acidic if self.mode == "pka" else molecule.most_basic).pka

    def extremes(self):
        """(most, least): exactly one molecule each, or (None, None) with fewer than two."""
        ranked = self.ranked()
        return (ranked[0], ranked[-1]) if len(ranked) > 1 else (None, None)

    def tied(self, molecule):
        """Other molecules with the very same estimate."""
        return [m for m in self.ranked() if m is not molecule and self.value(m) == self.value(molecule)]

    def describe_ranking(self):
        if self.mode == "eq" or len(self.numbered()) < 2:
            self.ranking.grid_remove()
            return
        info, ranked = MODES[self.mode], self.ranked()
        most, least = self.extremes()
        lines = []
        for m, word in ((most, "Most"), (least, "Least")):
            if m is None:
                continue
            equal = self.tied(m)
            note = (" (same estimate as Molecule " + ", ".join(str(self.number_of(o)) for o in equal)
                    + ": too close to call)") if equal else ""
            lines.append(f"{word} {info['word']}: Molecule {self.number_of(m)}{note}")
        if most:
            lines.append(f"Ranked by each molecule's lowest {info['unit']}:")
        elif ranked:
            lines.append(f"Only one of these has {'an acidic H' if self.mode == 'pka' else 'a basic site'}.")
        else:
            lines.append(f"None of these molecules has {'an acidic H' if self.mode == 'pka' else 'a basic site'}.")
        for place, m in enumerate(ranked, 1):
            site = m.most_acidic if self.mode == "pka" else m.most_basic
            lines.append(f"  {place}. Molecule {self.number_of(m)}  {m.name}: "
                         f"{info['unit']} ≈ {number(site)} ({site.group})")
        lines += [f"  –  Molecule {self.number_of(m)}  {m.name or ''}: "
                  + ("could not be read" if m.error else info["none"])
                  for m in self.numbered() if m not in ranked]
        self.ranking.config(text="\n".join(lines), bg="#fdeceb" if self.mode == "pka" else "#e8eefc")
        self.ranking.grid()

    def roles(self):
        """(acid molecule, base molecule): the pairing that transfers H+ most favourably."""
        usable = [m for m in self.molecules if not m.spectator and not m.error]
        pair = engine.best_pair(usable)
        return (usable[pair[0]], usable[pair[1]]) if pair else (None, None)

    def describe_molecule(self, molecule):
        """Both values for one molecule, for the equilibrium tab."""
        acid, base = molecule.most_acidic, molecule.most_basic
        return ["  Gives up H: " + (f"{acid.group}, pKa ≈ {number(acid)}" if acid else "no acidic H"),
                "  Takes H: " + (f"{base.group}, pKb ≈ {number(base)}" if base else "no basic site")]

    # ---------- text ----------
    @staticmethod
    def site_text(site):
        word = {"typical": "", "rough": ", rough", "low": ", low confidence"}[site.confidence]
        if site.kind == "acid":
            head = f"Acidic H, {site.group}: pKa ≈ {site.pka:.3g}"
            change = f"about {site.percent_changed():.3g}% deprotonated at pH 7.4"
        else:
            head = (f"Basic site, {site.group}: pKb ≈ {site.pkb:.3g} "
                    f"(conjugate-acid pKa ≈ {site.pka:.3g})")
            change = f"about {site.percent_changed():.3g}% protonated at pH 7.4"
        return f"{head}\n   (estimate{word}; {change})"

    def describe(self):
        real = self.numbered()
        self.describe_ranking()
        if not self.model.atoms:
            self.info.config(text="Draw two molecules on the 2D side." if self.mode == "eq"
                             else "Draw a molecule on the 2D side.")
            self.equilibrium.grid_remove()
            self.flags.config(text="")
            return
        lines, flags = [], []
        molecule = self.molecule_of(self.selected[1]) if self.selected else None
        if molecule is None and len(real) == 1:
            molecule = real[0]
        if self.selected and self.mode != "eq":
            here = [s for s in molecule.sites if s.atom == self.selected[1]]
            wanted = [s for s in here if s.kind == MODES[self.mode]["kind"]]
            lines += [self.site_text(s) for s in wanted]
            if not wanted:
                other = "pKb" if self.mode == "pka" else "pKa"
                lines.append(f"That atom is not {'an acidic' if self.mode == 'pka' else 'a basic'} site."
                             + (f" Open the {other} inspector for it." if here else ""))
        shown = [molecule] if molecule and self.mode != "eq" else real
        for m in shown:
            prefix = f"Molecule {self.number_of(m)}: " if len(real) > 1 and not m.spectator else ""
            if m.error:
                flags.append(m.error)
                continue
            lines.append(prefix + (m.name or "molecule"))
            if self.mode == "eq":
                lines += self.describe_molecule(m)
            else:
                site = m.most_acidic if self.mode == "pka" else m.most_basic
                word, unit = MODES[self.mode]["word"], MODES[self.mode]["unit"]
                lines.append(f"  Most {word} site: {site.group}, {unit} ≈ {number(site)}" if site
                             else f"  No {word} site found.")
            flags += [f"⚠ {f}" for f in m.flags]
        flags += [f"⚠ {f}" for m in self.molecules if m.spectator for f in m.flags]
        self.info.config(text="\n".join(lines) or "Nothing to inspect yet.")
        self.flags.config(text="\n".join(dict.fromkeys(flags)))

        acid, base = self.roles()
        result = engine.predict(acid, base) if acid and base else None
        if result is None:
            text = ("Draw a second molecule to see which way they react." if len(real) < 2 else
                    "No equilibrium: the acid needs an acidic H and the base a basic site.")
        else:
            direction = {"products": "→ lies to the right", "reactants": "← lies to the left",
                         "neither": "⇌ mixed"}[result.side]
            text = (f"Acid: {acid.name}    Base: {base.name}\n"
                    f"HA + B ⇌ A⁻ + BH⁺   {direction}\n"
                    f"ΔpKa = {result.base.pka:g} − ({result.acid.pka:g}) = {result.delta:+.1f}, "
                    f"so Keq is about 10^{result.log_k}\n{result.text}")
            text += "".join(f"\n{note}" for note in result.notes)
        self.equilibrium.config(text=text)
        if self.mode == "eq":
            self.equilibrium.grid()

    # ---------- view ----------
    def canvas_size(self):
        width, height = self.canvas.winfo_width(), self.canvas.winfo_height()
        return (width if width > 50 else 400), (height if height > 50 else int(self.canvas["height"]))

    def fit(self):
        """Screen positions: fitted to the canvas, then the user's zoom and drag."""
        width, height = self.canvas_size()
        atoms = self.model.atoms
        if not atoms:
            return []
        xs, ys = [a["x"] for a in atoms], [a["y"] for a in atoms]
        base = min(2.0, (width - 130) / max(max(xs) - min(xs), 1), (height - 110) / max(max(ys) - min(ys), 1))
        self.scale = max(base, 0.05) * self.zoom
        self.size = max(0.6, min(self.scale, 3.0))  # text and rings grow with the zoom
        mid_x, mid_y = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        return [((x - mid_x) * self.scale + width / 2 + self.pan[0],
                 (y - mid_y) * self.scale + height / 2 + self.pan[1]) for x, y in zip(xs, ys)]

    def zoom_by(self, factor, x=None, y=None):
        """Zoom in or out, keeping the point under the mouse (or the centre) still."""
        width, height = self.canvas_size()
        x, y = width / 2 if x is None else x, height / 2 if y is None else y
        new = max(ZOOM_MIN, min(ZOOM_MAX, self.zoom * factor))
        ratio = new / self.zoom
        self.pan = [(x - width / 2) * (1 - ratio) + self.pan[0] * ratio,
                    (y - height / 2) * (1 - ratio) + self.pan[1] * ratio]
        self.zoom = new
        self.redraw()

    def reset_view(self):
        self.zoom, self.pan = 1.0, [0.0, 0.0]
        self.redraw()

    def font(self, points):
        return font(max(7, round(points * self.size)), "bold")

    def labels(self):
        try:
            mol = engine.build_mol(self.model.atoms, self.model.bonds)
            mol.UpdatePropertyCache(strict=False)
        except Exception:
            return {i: a["el"] for i, a in enumerate(self.model.atoms)}
        labels = {}
        for i, atom in enumerate(mol.GetAtoms()):
            element, q = atom.GetSymbol(), atom.GetFormalCharge()
            if element == "C" and atom.GetDegree() and not q:
                continue
            n = atom.GetTotalNumHs()
            text = element + ("H" if n else "") + (str(n) if n > 1 else "")
            if q:
                text += (str(abs(q)) if abs(q) > 1 else "") + ("+" if q > 0 else "−")
            labels[i] = text
        return labels

    def redraw(self):
        c = self.canvas
        c.delete("all")
        self.zoom_label.config(text=f"{self.zoom:.0%}")
        self.positions = p = self.fit()
        if not p or len(p) != len(self.model.atoms):
            width, height = self.canvas_size()
            c.create_text(width / 2, height / 2, fill=MUTED, font=UI_FONT,
                          text="Empty. Draw a molecule on the 2D side.")
            return
        k = self.size
        labels = self.labels()
        if self.selected:
            x, y = p[self.selected[1]]
            c.create_oval(x - 14 * k, y - 14 * k, x + 14 * k, y + 14 * k, fill=HALO, outline="")
        for u, v, order in self.model.bonds:
            (x1, y1), (x2, y2) = p[u], p[v]
            length = math.hypot(x2 - x1, y2 - y1) or 1
            ux, uy = (x2 - x1) / length, (y2 - y1) / length
            a, b = 11 * k if u in labels else 0, 11 * k if v in labels else 0
            for off in {1: (0,), 2: (-3, 3), 3: (-5, 0, 5)}.get(order, (0,)):
                off *= k
                c.create_line(x1 + ux * a - uy * off, y1 + uy * a + ux * off,
                              x2 - ux * b - uy * off, y2 - uy * b + ux * off, fill=INK, width=max(1, round(2 * k)))
        for i, text in labels.items():
            c.create_text(*p[i], text=text, fill=LABEL.get(self.model.atoms[i]["el"], INK),
                          font=self.font(13))
        self.draw_badges(p)

    def draw_badges(self, p):
        c = self.canvas
        acid_mol, base_mol = self.roles()
        result = engine.predict(acid_mol, base_mol) if acid_mol and base_mol else None
        stronger = set()
        if result and result.side == "products":
            stronger = {("acid", result.acid.atom), ("base", result.base.atom)}
        for m in self.molecules:
            if m.error:
                for i in m.atoms:
                    x, y = p[i]
                    r = 13 * self.size
                    c.create_oval(x - r, y - r, x + r, y + r, outline="#d99a00", dash=(3, 2), tags="error")
                continue
            if self.mode == "eq":  # only the two sites that react
                for role, molecule in (("acid", acid_mol), ("base", base_mol)):
                    if m is molecule:
                        s = m.most_acidic if role == "acid" else m.most_basic
                        if s:
                            self.draw_ring(p, s, 4 if (s.kind, s.atom) in stronger else 2)
                continue
            kind = MODES[self.mode]["kind"]
            best = m.most_acidic if kind == "acid" else m.most_basic
            for s in m.sites:
                if s.kind != kind:
                    continue  # each inspector draws only its own sites
                if s is not best and (s.pka, s.group) == (best.pka, best.group):
                    continue  # an equivalent position: one ring says it
                if s is not best:
                    x, y = p[s.atom]
                    shift = -11 if s.kind == "acid" else 11
                    k = self.size
                    c.create_oval(x + (shift - 3) * k, y - 15 * k, x + (shift + 3) * k, y - 9 * k,
                                  fill=OTHER, outline="", tags="other")
                    continue
                self.draw_ring(p, s, 2)
        real = self.numbered()
        if len(real) < 2:
            return
        k = self.size
        for place, m in enumerate(real, 1):
            xs, ys = [p[i][0] for i in m.atoms], [p[i][1] for i in m.atoms]
            left, right = min(xs) - 24 * k, max(xs) + 24 * k
            top, bottom = min(ys) - 40 * k, max(ys) + 28 * k
            title, color = f"Molecule {place}", PURPLE
            if self.mode == "eq":
                marks = [(acid_mol, "ACID", ACID, "acid-box"), (base_mol, "BASE", BASE, "base-box")]
            else:
                (most, least), info = self.extremes(), MODES[self.mode]
                marks = [(most, info["most"], info["ring"], "winner"), (least, info["least"], LEAST, "least")]
            for found, word, edge, tag in marks:
                if m is found:
                    c.create_rectangle(left, top, right, bottom, outline=edge, width=2, dash=(6, 4), tags=tag)
                    tie = " (tie)" if self.mode != "eq" and self.tied(m) else ""
                    title, color = f"{title} · {word}{tie}", edge
            c.create_text((left + right) / 2, top - 8, text=title, fill=color,
                          font=font(10, "bold"), tags="slot")

    def draw_ring(self, p, site, width):
        x, y = p[site.atom]
        color, radius = ACID if site.kind == "acid" else BASE, 15 * self.size
        self.canvas.create_oval(x - radius, y - radius, x + radius, y + radius, outline=color,
                                width=width, tags=site.kind)
        unit = "pKa" if site.kind == "acid" else "pKb"
        self.canvas.create_text(x, y - 27 * self.size, text=f"{unit} {number(site)}", fill=color,
                                font=self.font(9), tags=site.kind)

    # ---------- mouse ----------
    def atom_at(self, x, y):
        near = [(math.hypot(px - x, py - y), i) for i, (px, py) in enumerate(self.positions)]
        return min(near)[1] if near and min(near)[0] <= 15 * self.size else None

    def bond_at(self, x, y):
        for k, (u, v, _) in enumerate(self.model.bonds):
            (x1, y1), (x2, y2) = self.positions[u], self.positions[v]
            dx, dy = x2 - x1, y2 - y1
            t = max(0, min(1, ((x - x1) * dx + (y - y1) * dy) / (dx * dx + dy * dy or 1)))
            if math.hypot(x - x1 - t * dx, y - y1 - t * dy) <= 8 * self.size:
                return k
        return None

    def on_press(self, e):
        if len(self.positions) != len(self.model.atoms):
            self.refresh()
        self.press = {"from": (e.x, e.y), "pan": tuple(self.pan), "moved": False}

    def on_drag(self, e):
        if not self.press:
            return
        dx, dy = e.x - self.press["from"][0], e.y - self.press["from"][1]
        if self.press["moved"] or math.hypot(dx, dy) > 4:
            self.press["moved"] = True
            self.pan = [self.press["pan"][0] + dx, self.press["pan"][1] + dy]
            self.redraw()

    def on_release(self, e):
        press, self.press = self.press, None
        if not press or press["moved"]:
            return
        hit = self.atom_at(e.x, e.y)
        if hit is None and (k := self.bond_at(e.x, e.y)) is not None:
            hit = self.model.bonds[k][0]
        self.selected = None if hit is None else (self.model.atoms[hit], hit)
        self.redraw()
        self.describe()
