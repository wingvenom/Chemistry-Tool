"""The electrons and ionic radii of one element, shown beside the periodic table. Chemistry lives in engines/atoms.py."""
import math
import tkinter as tk
from tkinter import font as tkfont
from tkinter import ttk

from engines import atoms
from engines.element_data import RADII_SOURCE, radius_words
from ui.panels.widgets import hug
from ui.theme import ACTIVE, CARD, EDGE, GOLD_INK, HOVER, INK, LINK, MUTED, PURPLE, WHITE, font
from ui.widgets.flow import Choices, Page


class EdgeTab(tk.Canvas):
    """A tab standing on its side at the edge of a panel."""

    def __init__(self, parent, text, command, short=""):
        """short: what it says when there isn't room for the whole text."""
        super().__init__(parent, width=30, height=50, bg=HOVER, highlightthickness=1, highlightbackground=EDGE, cursor="hand2")
        self.texts, self.on = (text, short or text), False
        self.faces = [tkfont.Font(self, font=font(size, "bold")) for size in (10, 9, 8)]
        self.bind("<Button-1>", lambda _e: command())
        self.bind("<Configure>", lambda _e: self.draw())

    def set(self, on):
        self.on = on
        self.draw()

    def draw(self):
        self.delete("all")
        self.config(bg=PURPLE if self.on else HOVER)
        choices = [(f"{text}  {'▾' if self.on else '▴'}", face) for text in self.texts for face in self.faces]
        words, face = next((c for c in choices if c[1].measure(c[0]) <= self.winfo_height() - 8), choices[-1])
        self.create_text(self.winfo_width() / 2, self.winfo_height() / 2, angle=90, fill=WHITE if self.on else PURPLE, text=words, font=face)


class ElectronView(tk.Frame):
    """Charge buttons on top, then one of four pages: shells, orbitals, Z_eff and ionic radii."""

    PAGES = ("Shells", "Orbitals", "Z_eff", "Ionic radii")

    def __init__(self, parent, width=390):
        super().__init__(parent, bg=WHITE, width=width, highlightthickness=1, highlightbackground=EDGE)
        self.pack_propagate(False)
        self.element, self.charge, self.every, self.found = None, 0, False, None
        head = tk.Frame(self, bg=WHITE, padx=12, pady=4)
        head.pack(fill=tk.X)
        self.name = tk.Label(head, bg=WHITE, fg=INK, font=font(12, "bold"))
        self.name.pack(side=tk.LEFT)
        row = tk.Frame(head, bg=WHITE)
        row.pack(side=tk.RIGHT)
        tk.Label(row, text="Charge", bg=WHITE, fg=MUTED, font=font(9)).pack(side=tk.LEFT, padx=(0, 6))
        self.less = ttk.Button(row, text="−", width=2, style="Small.TButton", takefocus=False, command=lambda: self.step(-1))
        self.more = ttk.Button(row, text="+", width=2, style="Small.TButton", takefocus=False, command=lambda: self.step(1))
        self.ion = tk.Label(row, bg=WHITE, fg=PURPLE, width=6, font=font(12, "bold"))
        for widget in (self.less, self.ion, self.more):
            widget.pack(side=tk.LEFT)
        self.short = tk.Label(self, bg=WHITE, fg=PURPLE, anchor="w", font=font(12, "bold"), padx=12)
        self.short.pack(fill=tk.X)
        holder = tk.Frame(self, bg=WHITE, padx=12, pady=4)
        holder.pack(fill=tk.X)
        self.pick = Choices(holder, self.PAGES, command=self.turn)
        self.pick.pack(fill=tk.X)
        self.page = Page(self)
        self.page.pack(fill=tk.BOTH, expand=True)
        self.page.bind("<Leave>", lambda _e: [self.unbind_all(s) for s in ("<MouseWheel>", "<Button-4>", "<Button-5>")], add="+")
        self.sheets = {name: tk.Frame(self.page.body, bg=WHITE) for name in self.PAGES}
        for sheet in self.sheets.values():
            sheet.columnconfigure(0, weight=1)

        def line(page, fg=INK, size=10, weight="normal"):
            label = hug(tk.Label(self.sheets[page], bg=WHITE, fg=fg, anchor="w", justify=tk.LEFT, font=font(size, weight)))
            label.grid(sticky="ew", pady=(0, 2))
            return label

        self.rings = tk.Canvas(self.sheets["Shells"], bg=WHITE, highlightthickness=0, height=210, width=50)
        self.rings.grid(sticky="ew")
        self.rings.bind("<Configure>", lambda _e: self.draw_shells())
        self.counts = line("Shells")
        self.ring_note = line("Shells", MUTED, 9)
        self.ring_note.config(text="A count of the electrons in each shell, not a picture of how they move. The outermost shell is purple.")

        self.full = line("Orbitals", MUTED, 9)
        self.canvas = tk.Canvas(self.sheets["Orbitals"], bg=WHITE, highlightthickness=0, height=40, width=50)
        self.canvas.grid(sticky="ew", pady=(4, 0))
        self.canvas.bind("<Configure>", lambda _e: self.draw_boxes())
        self.inner = tk.Label(self.sheets["Orbitals"], bg=WHITE, fg=LINK, cursor="hand2", anchor="w", font=font(9, "underline"))
        self.inner.grid(sticky="w")
        self.inner.bind("<Button-1>", lambda _e: self.show_inner())
        self.facts = line("Orbitals")
        self.notes = line("Orbitals", MUTED, 9)
        credit = line("Orbitals", MUTED, 8)
        credit.config(text=f"Configurations: {atoms.CONFIG_SOURCE}. Free atoms and ions, in the gas phase.")

        self.zeff = line("Z_eff", PURPLE, 11, "bold")
        self.working = line("Z_eff", INK, 10)
        line("Z_eff", MUTED, 9).config(text="Slater's rules give a rough estimate of the nuclear charge an electron feels once the "
                                            "others shield it. Colour the table by “Z_eff (estimate)” to see the trend for neutral atoms.")

        self.radii = tk.Frame(self.sheets["Ionic radii"], bg=WHITE)
        self.radii.grid(sticky="ew")
        self.radii.columnconfigure(2, weight=1)
        line("Ionic radii", MUTED, 9).config(text=f"The charge chosen above is highlighted. ★ marks the value the table is coloured by. "
                                                  f"Source: {RADII_SOURCE}.")
        self.turn()

    # ---------- what is shown ----------
    def set_element(self, element):
        if self.element is not element:
            self.element, self.charge = element, 0
            self.refresh()

    def step(self, change):
        low, high = atoms.charge_limits(self.element["z"])
        self.charge = min(high, max(low, self.charge + change))
        self.refresh()

    def turn(self):
        for name, sheet in self.sheets.items():
            sheet.grid(row=0, column=0, sticky="ew") if name == self.pick.get() else sheet.grid_remove()
        self.page.view.yview_moveto(0)

    def show_inner(self):
        self.every = not self.every
        self.draw_boxes()

    def refresh(self):
        symbol = self.element["symbol"]
        found = self.found = atoms.electrons(symbol, self.charge)
        low, high = atoms.charge_limits(found.z)
        self.less.state(["disabled" if self.charge <= low else "!disabled"])
        self.more.state(["disabled" if self.charge >= high else "!disabled"])
        self.name.config(text=self.element["name"])
        self.ion.config(text=atoms.ion_name(symbol, self.charge))
        self.short.config(text=atoms.pretty(found.short))
        self.full.config(text=atoms.pretty(found.full))
        self.counts.config(text=f"Valence electrons: {found.valence}\nUnpaired electrons: {found.unpaired} ({found.magnetism})")
        if found.config:
            (n, l), m, spin, which = atoms.last_electron(found)
            self.facts.config(text=f"Unpaired electrons: {found.unpaired} ({found.magnetism})\n" + (
                f"Last electron ({atoms.name_of((n, l))}): n = {n}, l = {l}, mₗ = {m:+d}, mₛ = {'+' if spin > 0 else '−'}½"
                .replace("-", "−").replace("+0", "0")))
            self.notes.config(text="\n".join((f"“Last” means {which}, counting mₗ up from −l.", *found.notes)))
            outer = max(found.config)
            worth, _shield, steps = atoms.slater(found, outer)
            self.zeff.config(text=f"Z_eff ≈ {worth:.2f} for a {atoms.name_of(outer)} electron")
            words, inner = list(steps), (outer[0] - 1, 2)
            if outer[1] < 2 and found.config.get(inner):
                worth, _shield, steps = atoms.slater(found, inner)
                words += ["", f"For a {atoms.name_of(inner)} electron, Z_eff ≈ {worth:.2f}:", *steps]
            self.working.config(text="\n".join(words))
        else:
            self.facts.config(text="")
            self.notes.config(text="Only the bare nucleus is left.")
            self.zeff.config(text="No electrons are left.")
            self.working.config(text="")
        self.list_radii()
        self.draw_shells()
        self.draw_boxes()

    def list_radii(self):
        for child in self.radii.winfo_children():
            child.destroy()
        rows = self.element["radii"]
        if not rows:
            tk.Label(self.radii, text="N/A: no ionic radius is listed.", bg=WHITE, fg=INK, font=font(10)).grid(sticky="w")
        starred = False
        for n, radius in enumerate(rows):
            charge, place, _spin, size, _estimate = radius
            here = charge == self.charge
            usual = not starred and (charge, size) == (self.element["ionic_charge"], self.element["ionic"])
            starred = starred or usual
            look = dict(bg=ACTIVE if here else CARD if n % 2 else WHITE, anchor="w", pady=3)
            weight = "bold" if here else "normal"
            tk.Label(self.radii, text=atoms.ion_name(self.element["symbol"], charge), fg=PURPLE, font=font(10, "bold"), padx=6, **look).grid(
                row=n, column=0, sticky="nsew")
            tk.Label(self.radii, text=f"{size:g} pm", fg=INK, font=font(10, weight), padx=6, **look).grid(row=n, column=1, sticky="nsew")
            hug(tk.Label(self.radii, text=radius_words(radius) + ("  ★" if usual else ""), fg=MUTED, font=font(9), justify=tk.LEFT,
                         padx=6, **look)).grid(row=n, column=2, sticky="nsew")

    # ---------- pictures ----------
    def draw_shells(self):
        """One ring per shell. Shells that the ion has emptied stay as dashed rings."""
        c = self.rings
        c.delete("all")
        width, height = c.winfo_width(), c.winfo_height()
        if self.found is None or width < 150:
            return
        filled = atoms.shells(self.found)
        total = max(len(filled), len(atoms.shells(atoms.electrons(self.element["symbol"]))))
        nucleus, room = 17, height / 2 - 6
        gap = min(26, (room - nucleus) / total)
        x, y = nucleus + gap * total + 8, height / 2
        outer = max((n for n, count in enumerate(filled, 1) if count), default=0)
        for n in range(1, total + 1):
            count, r = filled[n - 1] if n <= len(filled) else 0, nucleus + gap * n
            colour = PURPLE if n == outer else MUTED
            c.create_oval(x - r, y - r, x + r, y + r, outline=EDGE if count else MUTED, **({} if count else {"dash": (3, 3)}))
            for k in range(count):
                angle = 2 * math.pi * k / count - math.pi / 2
                a, b, dot = x + r * math.cos(angle), y + r * math.sin(angle), 4 if n == outer else 2.5 if count > 18 else 3
                c.create_oval(a - dot, b - dot, a + dot, b + dot, fill=colour, outline="")
            words = f"n = {n}:  {count} electron{'' if count == 1 else 's'}" if count else f"n = {n}:  emptied"
            c.create_text(x + nucleus + gap * total + 16, y + (n - (total + 1) / 2) * 20, text=words, anchor="w", fill=colour,
                          font=font(9, "bold" if n == outer else "normal"))
        c.create_oval(x - nucleus, y - nucleus, x + nucleus, y + nucleus, fill=GOLD_INK, outline="")
        c.create_text(x, y, text=f"{self.found.z}+", fill=WHITE, font=font(9, "bold"))

    def shown(self):
        """The subshells to draw, lowest first: those outside the noble-gas core unless all are asked for."""
        config = self.found.config
        if self.every:
            return sorted(config, key=atoms.ORDER.index)
        core = atoms.core_of(self.found)
        return sorted((s for s in config if s not in core), key=atoms.ORDER.index)

    def draw_boxes(self):
        c = self.canvas
        c.delete("all")
        width = c.winfo_width()
        if self.found is None or width < 60:
            return
        config, side, x, y = self.found.config, 17, 2, 2
        for subshell in self.shown():
            count = 2 * subshell[1] + 1
            wide = max(count * side, 24) + 9
            if x > 2 and x + wide > width:
                x, y = 2, y + 38
            for i, arrows in enumerate(atoms.boxes(subshell, config[subshell])):
                left = x + i * side
                c.create_rectangle(left, y, left + side, y + 20, outline=PURPLE, fill=WHITE)
                for k, spin in enumerate(arrows):
                    middle = left + side * (0.5 if len(arrows) == 1 else 0.3 + 0.4 * k)
                    ends = (y + 17, y + 4) if spin == "↑" else (y + 4, y + 17)
                    c.create_line(middle, ends[0], middle, ends[1], fill=INK, arrow=tk.LAST, arrowshape=(4, 5, 2))
            c.create_text(x + count * side / 2, y + 28, text=atoms.name_of(subshell), fill=MUTED, font=font(8))
            x += wide
        height = y + 38 if self.shown() else 1
        if int(c.cget("height")) != height:
            c.config(height=height)
        if self.every or len(config) > len(self.shown()):
            self.inner.config(text="Show outer orbitals only" if self.every else "Show the inner orbitals too")
            self.inner.grid()
        else:
            self.inner.grid_remove()
