"""Interactive periodic table panel. Element data is in engines/element_data.py."""
import io
import json
import threading
import tkinter as tk
import urllib.parse
import urllib.request
import webbrowser
from tkinter import ttk

from engines import atoms
from engines.element_data import IE2_SOURCE, load_elements
from ui.theme import (CARD, EDGE, GOLD, INK, LINK, MUTED, PURPLE, SERIF, UI_FONT, WHITE, apply_theme,
                      font, hairline)
from ui.widgets.electron_view import EdgeTab, ElectronView
from ui.widgets.isotope_view import IsotopeView

SERIES = {"Alkali metals": "#f2d08f", "Alkaline earth metals": "#f1ea8c",
          "Lanthanoids": "#ddd59c", "Actinoids": "#efb6cb", "Transition metals": "#f4bba8",
          "Post-transition metals": "#b4dbe5", "Metalloids": "#a9d6c0",
          "Reactive nonmetals": "#bde8a0", "Noble gases": "#dcbcea", "Unknown": "#e2e2e2"}


def category(z):
    """Grouping used by the common reference table."""
    groups = (("Alkali metals", (3, 11, 19, 37, 55, 87)),
              ("Alkaline earth metals", (4, 12, 20, 38, 56, 88)),
              ("Lanthanoids", range(57, 72)), ("Actinoids", range(89, 104)),
              ("Post-transition metals", (13, 31, 49, 50, 81, 82, 83, 84)),
              ("Metalloids", (5, 14, 32, 33, 51, 52, 85)),
              ("Reactive nonmetals", (1, 6, 7, 8, 9, 15, 16, 17, 34, 35, 53)),
              ("Noble gases", (2, 10, 18, 36, 54, 86)), ("Unknown", range(109, 119)))
    return next((name for name, members in groups if z in members), "Transition metals")


TEMP = {"°C": lambda k: k - 273.15, "°F": lambda k: k * 9 / 5 - 459.67, "K": lambda k: k}
LENGTH = {"pm": 1, "Å": 0.01, "nm": 0.001}
PRESSURE = {"MPa": 1, "GPa": 0.001}
ELECTRON = {"eV": 1, "kJ/mol": 96.48533}
GPA = {"GPa": 1, "MPa": 1000}
PARTS = {"%": 0.0001, "ppm": 1, "mg/kg": 1}
# label: {type: (data key, {unit: factor})}, in sidebar order
ROWS = {
    "Melting point": {"": ("melt", TEMP)},
    "Boiling point": {"": ("boil", TEMP)},
    "Discovered": {"": ("year", {"": 1})},
    "Conductivity": {"thermal": ("thermal", {"W/mK": 1}),
                     "electric": ("electric", {"MS/m": 1, "S/m": 1e6})},
    "Heat": {"specific": ("specific", {"J/kgK": 1, "J/gK": 0.001}),
             "molar": ("molar", {"J/molK": 1}),
             "vaporization": ("vapor", {"kJ/mol": 1, "eV": 0.010364}),
             "fusion": ("fusion", {"kJ/mol": 1, "eV": 0.010364})},
    "Radius": {"calculated": ("calculated", LENGTH), "empirical": ("radius", LENGTH),
               "covalent": ("covalent", LENGTH), "van der Waals": ("vdw", LENGTH)},
    "Ionization": {"first": ("ie", ELECTRON), "second": ("ie2", ELECTRON)},
    "Weight": {"": ("weight", {"u": 1})},
    "Hardness": {"Brinell": ("brinell", PRESSURE), "Mohs": ("mohs", {"": 1}),
                 "Vickers": ("vickers", PRESSURE)},
    "Modulus": {"bulk": ("bulk", GPA), "Young": ("young", GPA), "shear": ("shear", GPA)},
    "Sound speed": {"": ("sound", {"km/s": 0.001, "m/s": 1})},
    "Density": {"STP": ("density", {"g/cm³": 1, "kg/m³": 1000})},
    "Abundance": {"crust": ("crust", PARTS), "ocean": ("sea", PARTS)},
}


UNITS = {"Electronegativity": "(Pauling)", "Atomic radius": "(pm)",
         "Ionization energy": "(eV)", "Density": "(g/cm³)", "Melting point": "(K)",
         "Boiling point": "(K)", "Electron affinity": "(eV)", "Discovery year": "",
         "2nd ionization": "(eV)", "Ionic radius": "(pm, usual ion)", "Z_eff (estimate)": "(outermost electron)"}
HEAT = {"Category": None, "Electronegativity": "en", "Atomic radius": "radius",
        "Ionization energy": "ie", "Density": "density", "Melting point": "melt",
        "Boiling point": "boil", "Electron affinity": "ea", "Discovery year": "year",
        "2nd ionization": "ie2", "Ionic radius": "ionic", "Z_eff (estimate)": "zeff"}


def charge_text(charge):
    """2 -> "2+", -1 -> "1−"."""
    return f"{abs(charge)}{'+' if charge > 0 else '−'}"


def position(el):
    z = el["z"]
    if 57 <= z <= 71:
        return 8.3, z - 54
    if 89 <= z <= 103:
        return 9.3, z - 86
    return el["period"], el["group"]


class PeriodicPanel(tk.Frame):
    def __init__(self, parent, on_use):
        super().__init__(parent, bg=CARD)
        apply_theme(self)
        self.on_use = on_use
        self.data = load_elements()
        for el in self.data:
            el["zeff"] = atoms.outer_zeff(el["symbol"])
        self.current = self.data[5]
        self.focus_series = None
        self.expanded, self.size = None, 40
        self.temp = tk.DoubleVar(self, 273.15)
        self.color_by = tk.StringVar(self, "Category")
        self.search = tk.StringVar(self)

        self.electrons, self.isotopes = ElectronView(self), IsotopeView(self)  # each opened by its tab
        rail = tk.Frame(self, bg=CARD)  # one strip, shared by the tabs
        rail.pack(side=tk.RIGHT, fill=tk.Y, padx=(0, 6), pady=6)
        self.views = {self.electrons: EdgeTab(rail, "Electrons and ions", self.toggle_electrons, "Electrons"),
                      self.isotopes: EdgeTab(rail, "Isotopes", self.toggle_isotopes)}
        for n, (tab, share) in enumerate(zip(self.views.values(), (3, 2))):
            rail.rowconfigure(n, weight=share, uniform="tab")
            tab.grid(row=n, sticky="ns", pady=(4 if n else 0, 0))
        left = self.left = tk.Frame(self, bg=CARD, width=380)  # fits the longest value of every element
        left.pack(side=tk.LEFT, fill=tk.Y, padx=(8, 4), pady=6)
        left.pack_propagate(False)
        self.tile = tk.Canvas(left, height=112, width=200, bg=CARD, highlightthickness=0)
        self.tile.pack()
        actions = tk.Frame(left, bg=CARD)
        actions.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Button(actions, text="Draw with this element", style="Primary.TButton", takefocus=False,
                   command=lambda: self.on_use(self.current["symbol"])).pack(fill=tk.X, pady=(6, 0))
        self.build_sidebar(left)

        right = self.right = tk.Frame(self, bg=CARD)
        right.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        top = tk.Frame(right, bg=CARD)
        top.pack(fill=tk.X, pady=(6, 4), padx=(4, 8))

        find, heat = tk.Frame(top, bg=CARD), tk.Frame(top, bg=CARD)
        find.grid(row=0, column=0, sticky="w")
        top.columnconfigure(1, weight=1)

        def arrange(e):
            """The temperature controls share the row when they fit, or else go underneath."""
            roomy = e.width > find.winfo_reqwidth() + heat.winfo_reqwidth() + 80
            heat.grid(row=0 if roomy else 1, column=1 if roomy else 0, columnspan=1 if roomy else 2,
                      sticky="ew", pady=0 if roomy else (4, 0))

        top.bind("<Configure>", arrange)

        def word(parent, text, side, **space):
            tk.Label(parent, text=text, bg=CARD, fg=MUTED, font=font(9)).pack(side=side, **space)

        word(find, "Search", tk.LEFT)
        box_look = dict(font=UI_FONT, relief=tk.FLAT, bd=3, bg=WHITE, fg=INK, highlightthickness=1,
                        highlightbackground=EDGE, highlightcolor=PURPLE)
        tk.Entry(find, textvariable=self.search, width=14, **box_look).pack(side=tk.LEFT, padx=(6, 12))
        word(find, "Colour by", tk.LEFT)
        scheme = ttk.Combobox(find, textvariable=self.color_by, values=list(HEAT), state="readonly", width=17)
        scheme.pack(side=tk.LEFT, padx=(6, 12))
        scheme.bind("<<ComboboxSelected>>", lambda _e: (scheme.selection_clear(), self.draw()))
        self.units = {}
        for unit in ("K", "°F", "°C"):
            word(heat, unit, tk.RIGHT, padx=(3, 8 if unit != "K" else 0))
            entry = tk.Entry(heat, width=5, justify=tk.RIGHT, **box_look)
            entry.pack(side=tk.RIGHT)
            entry.bind("<Return>", lambda _e, u=unit: self.typed(u))
            self.units[unit] = entry
        ttk.Button(heat, text="+", width=2, style="Small.TButton", takefocus=False,
                   command=lambda: self.set_temp(self.temp.get() + 25)).pack(side=tk.RIGHT, padx=(6, 12))
        ttk.Scale(heat, from_=0, to=6000, orient=tk.HORIZONTAL, variable=self.temp,
                  command=lambda v: self.set_temp(round(float(v)))).pack(
            side=tk.RIGHT, fill=tk.X, expand=True)
        ttk.Button(heat, text="−", width=2, style="Small.TButton", takefocus=False,
                   command=lambda: self.set_temp(self.temp.get() - 25)).pack(side=tk.RIGHT, padx=(6, 6))
        word(heat, "Temp", tk.RIGHT)
        self.canvas = tk.Canvas(right, bg="white", highlightthickness=1, highlightbackground=EDGE,
                                highlightcolor=EDGE, height=50, width=50)
        self.canvas.pack(fill=tk.BOTH, expand=True, pady=(0, 6), padx=(4, 8))
        self.canvas.bind("<Configure>", lambda _e: self.draw())
        self.search.trace_add("write", lambda *_: self.draw())
        self.set_temp(273.15)
        self.show()
        self.bind("<Configure>", lambda e: self.arrange_sides() if e.widget is self else None, add="+")

    # ---------- what the tabs open beside the table ----------
    ROOMY = 1400  # pixels that fit the sidebar, the table and one of the views

    def toggle_electrons(self):
        self.toggle_view(self.electrons)

    def toggle_isotopes(self):
        self.toggle_view(self.isotopes)

    def toggle_view(self, view):
        """Open one view in place of the other, or close it if it is the one that is open."""
        opening = not view.winfo_manager()
        for other in self.views:
            other.pack_forget()
        if opening:
            view.set_element(self.current)
            view.pack(side=tk.RIGHT, fill=tk.Y, padx=(0, 4), pady=6, before=self.left if self.left.winfo_manager() else self.right)
        for other, tab in self.views.items():
            tab.set(opening and other is view)
        self.arrange_sides()

    def arrange_sides(self):
        """In a narrow window an open view takes the sidebar's place, so that the table keeps its size."""
        wanted = not any(view.winfo_manager() for view in self.views) or self.winfo_width() >= self.ROOMY
        if wanted and not self.left.winfo_manager():
            self.left.pack(side=tk.LEFT, fill=tk.Y, padx=(8, 4), pady=6, before=self.right)
        elif not wanted and self.left.winfo_manager():
            self.left.pack_forget()

    # ---------- temperature ----------
    def set_temp(self, kelvin):
        kelvin = min(6000, max(0, kelvin))
        self.temp.set(kelvin)
        values = {"°C": kelvin - 273.15, "°F": kelvin * 9 / 5 - 459.67, "K": kelvin}
        for unit, entry in self.units.items():
            entry.delete(0, tk.END)
            entry.insert(0, f"{values[unit]:.0f}")
        self.draw()
        self.show()

    def typed(self, unit):
        try:
            v = float(self.units[unit].get())
        except ValueError:
            return
        self.set_temp({"°C": v + 273.15, "°F": (v + 459.67) * 5 / 9, "K": v}[unit])

    def state(self, el):
        t, melt, boil = self.temp.get(), el["melt"], el["boil"]
        if boil and t >= boil:
            return "Gas", "#c62828"
        if melt and t < melt:
            return "Solid", "#111111"
        if melt and boil:
            return "Liquid", "#1d4ed8"
        return "Unknown", "#8a8a8a"

    # ---------- table ----------
    def draw(self):
        c = self.canvas
        c.delete("all")
        size = max(20, min(c.winfo_width() / 18.6, c.winfo_height() / 7.95))  # square cells
        self.size = size
        label = self.color_by.get()
        key = HEAT[label]
        values = [e[key] for e in self.data if key and e[key] is not None]
        low, high = (min(values), max(values)) if values else (0, 1)
        query = self.search.get().strip().lower()
        number = font(-max(10, int(size * 0.26)), "bold")
        for group in range(1, 19):
            c.create_text(size * (group + 0.05), size * 0.32, text=str(group), fill=MUTED,
                          font=number)
        for period in range(1, 8):
            c.create_text(size * 0.27, size * (period + 0.1), text=str(period), fill=MUTED,
                          font=number)

        def cell(el, row, col, prefix=""):
            x, y = size * (col - 0.45), size * (row - 0.4)
            if key is None:
                fill = SERIES[el["series"]]
            elif el[key] is None:
                fill = "#e5e5e5"
            else:  # white to medium purple, so black text stays readable
                t = (el[key] - low) / ((high - low) or 1)
                fill = "#%02x%02x%02x" % tuple(int(255 + (end - 255) * t) for end in (165, 135, 215))
            match = (not query or el["name"].lower().startswith(query)
                     or el["symbol"].lower() == query or str(el["z"]) == query)
            if not match or (self.focus_series and el["series"] != self.focus_series):
                fill = "#f4f4f4"
            tag = f"{prefix}z{el['z']}"
            picked = el is self.current
            c.create_rectangle(x, y, x + size - 1, y + size - 1, fill=fill, tags=tag,
                               outline=PURPLE if picked else WHITE, width=2 if picked else 1)

            def write(dy, text, scale, weight="normal", color="#111111"):
                c.create_text(x + size / 2, y + size * dy, text=text, tags=tag, fill=color,
                              font=font(-max(7, int(size * scale)), weight))

            c.create_text(x + 3, y + 1, text=el["z"], anchor="nw", tags=tag,
                          font=font(-max(8, int(size * 0.2))))
            write(0.4, el["symbol"], 0.36, "bold", self.state(el)[1])
            name_scale = min(0.17, 1.5 / len(el["name"]))  # long names shrink to fit
            write(0.67, el["name"], name_scale)
            if key is None:
                write(0.86, f"{el['weight']:.5g}", 0.15)
            else:
                value = el[key]
                text = "N/A" if value is None else str(value) if key == "year" else f"{value:.4g}"
                if value is not None and key == "ionic":
                    text += f"  {charge_text(el['ionic_charge'])}"
                elif value is not None and key == "ie2" and el["ie2_estimate"]:
                    text = f"≈{text}"
                write(0.86, text, 0.17, "bold")
            c.tag_bind(tag, "<Button-1>", lambda _e, el=el: self.pick(el))

        inner = (range(57, 72), range(89, 104))
        for el in self.data:
            if not any(el["z"] in group for group in inner):
                row, col = position(el)
                cell(el, row, col)
        self.draw_legend(size, size)
        if key:
            c.create_text(size * 9, size * 7.75, font=font(10, "bold"), fill=PURPLE,
                          text=f"Showing: {label} {UNITS[label]}")

        # the lanthanoid and actinoid rows open from the two empty squares
        for k, (name, text) in enumerate((("Lanthanoids", "57–71"), ("Actinoids", "89–103"))):
            x, y = size * 2.55, size * (5.6 + k)
            tag = f"open{k}"
            c.create_rectangle(x, y, x + size - 1, y + size - 1, fill=SERIES[name], tags=tag,
                               outline=PURPLE, width=2 if self.expanded == k else 1)
            c.create_text(x + size / 2, y + size / 2, text=f"{text}\n{'▲' if self.expanded == k else '▼'}",
                          justify=tk.CENTER, tags=tag, font=font(-max(8, int(size * 0.21)), "bold"))
            c.tag_bind(tag, "<Button-1>", lambda _e, k=k: self.expand(k))
        if self.expanded is not None:
            row = 4.55 + self.expanded  # floats just above the square that opened it
            left, top = size * 3.45, size * (row - 0.4)
            c.create_rectangle(left, top, left + size * 15 + 6, top + size + 6, fill="white",
                               outline=PURPLE, width=2)
            for n, z in enumerate(inner[self.expanded]):
                cell(self.data[z - 1], row + 3 / size, 3.9 + n + 3 / size, "pop")

    def expand(self, which):
        self.expanded = None if self.expanded == which else which
        self.draw()

    def draw_legend(self, cw, ch):
        c = self.canvas
        px = max(8, int(min(cw, ch) * 0.19))  # pixel font sizes, so text never outgrows its box
        small = font(-px)
        bold = font(-(px + 1), "bold")

        def box(col, row, tall, name, label, vertical=True):
            x, y = cw * (col - 0.4), ch * (row - 0.4)
            wide = cw * 0.9
            tag = "cat" + name.replace(" ", "_")
            c.create_rectangle(x, y, x + wide, y + ch * tall, fill=SERIES[name],
                               outline=PURPLE if self.focus_series == name else WHITE,
                               width=2 if self.focus_series == name else 1, tags=tag)
            c.create_text(x + wide / 2, y + ch * tall / 2, text=label, angle=90 if vertical else 0,
                          font=small, justify=tk.CENTER, tags=tag)
            c.tag_bind(tag, "<Button-1>", lambda _e: self.focus_on(name))

        for col, wide, text in ((5, 5, "Metals"), (11, 2, "Nonmetals")):
            x, y, end = cw * (col - 0.4), ch * 0.8, cw * (col - 0.5 + wide) - 2
            c.create_line(x, y + ch * 0.25, x, y, end, y, end, y + ch * 0.25, fill=EDGE, width=1)
            c.create_text((x + end) / 2, y + ch * 0.15, text=text, font=bold, fill=MUTED)
        box(5, 1.55, 1.9, "Alkali metals", "Alkali\nmetals")
        box(6, 1.55, 1.9, "Alkaline earth metals", "Alkaline\nearth metals")
        box(7, 1.55, 0.9, "Lanthanoids", "Lantha-\nnoids", False)
        box(7, 2.55, 0.9, "Actinoids", "Actin-\noids", False)
        box(8, 1.55, 1.9, "Transition metals", "Transition\nmetals")
        box(9, 1.55, 1.9, "Post-transition metals", "Post-transition\nmetals")
        box(10, 1.35, 2.1, "Metalloids", "Metalloids")
        box(11, 1.55, 1.9, "Reactive nonmetals", "Reactive\nnonmetals")
        box(12, 1.55, 1.9, "Noble gases", "Noble gases")
        # solid / liquid / gas / unknown key, kept clear of beryllium and magnesium (which end at 2.55)
        for k, (symbol, text, color) in enumerate((
                ("C", "Solid", "#111111"), ("Hg", "Liquid", "#1d4ed8"),
                ("H", "Gas", "#c62828"), ("Rf", "Unknown", "#8a8a8a"))):
            x, y = cw * 2.75, ch * (0.7 + 0.62 * k)
            c.create_rectangle(x, y, x + cw * 0.55, y + ch * 0.5, outline=color)
            c.create_text(x + cw * 0.275, y + ch * 0.25, text=symbol, fill=color, font=bold)
            c.create_text(x + cw * 0.68, y + ch * 0.25, text=text, fill=color, font=small, anchor="w")

    def focus_on(self, series):
        self.focus_series = None if self.focus_series == series else series
        self.draw()

    def pick(self, el):
        self.current = el
        self.draw()
        self.show()

    # ---------- sidebar ----------
    def build_sidebar(self, parent):
        view = tk.Canvas(parent, bg="white", highlightthickness=0, height=50, width=50)
        bar = ttk.Scrollbar(parent, orient=tk.VERTICAL, command=view.yview)
        view.config(yscrollcommand=bar.set)
        bar.pack(side=tk.RIGHT, fill=tk.Y)
        view.pack(fill=tk.BOTH, expand=True)
        body = tk.Frame(view, bg="white")
        window = view.create_window(0, 0, window=body, anchor="nw")
        view.bind("<Configure>", lambda e: view.itemconfig(window, width=e.width))
        body.bind("<Configure>", lambda _e: view.config(scrollregion=view.bbox("all")))

        def wheel(e):
            view.yview_scroll(-1 if e.num == 4 or e.delta > 0 else 1, "units")

        events = ("<MouseWheel>", "<Button-4>", "<Button-5>")
        parent.bind("<Enter>", lambda _e: [view.bind_all(n, wheel) for n in events])
        parent.bind("<Leave>", lambda _e: [view.unbind_all(n) for n in events])

        def row(label):
            shade = CARD if len(body.winfo_children()) % 2 else WHITE
            frame = tk.Frame(body, bg=shade, padx=5, pady=4)
            frame.pack(fill=tk.X)
            # columns: name, type, value (right-aligned), unit; the last is the same width in every row
            frame.columnconfigure(2, weight=1)
            frame.columnconfigure(3, minsize=74)
            tk.Label(frame, text=label, bg=shade, fg=MUTED, font=font(9)).grid(row=0, column=0, sticky="w")
            return frame, shade

        def drop(frame, values, column, width):
            box = ttk.Combobox(frame, values=list(values), state="readonly", width=width)
            box.current(0)
            box.grid(row=0, column=column, sticky="ew" if column == 3 else "w", padx=(6, 0))
            box.bind("<<ComboboxSelected>>", lambda _e: self.show())
            box.unbind_class("TCombobox", "<MouseWheel>")  # scrolling must not change it
            return box

        def value(frame, shade, span=1):
            label = tk.Label(frame, bg=shade, fg=INK, font=UI_FONT, padx=0)
            label.grid(row=0, column=2, columnspan=span, sticky="e", padx=(6, 0))
            return label

        self.series_value = value(*row("Series"), span=2)
        frame, shade = row("Write-up")
        tk.Label(frame, text="Wikipedia", bg=shade, fg=MUTED, font=font(9)).grid(row=0, column=3, sticky="e")
        self.link = tk.Label(frame, bg=shade, fg=LINK, cursor="hand2", font=font(10, "underline"))
        self.link.grid(row=0, column=2, sticky="e")
        self.link.bind("<Button-1>", lambda _e: self.open_article())

        frame, shade = row("State at")
        self.state_value = value(frame, shade, span=2)
        typed = tk.Frame(frame, bg=shade)
        typed.grid(row=0, column=1, sticky="w")
        self.state_temp = tk.Entry(typed, width=6, justify=tk.RIGHT, font=UI_FONT, relief=tk.FLAT, bd=3,
                                   bg=WHITE, fg=INK, highlightthickness=1, highlightbackground=EDGE,
                                   highlightcolor=PURPLE)
        self.state_temp.grid(row=0, column=0, padx=(6, 0))
        self.state_unit = drop(typed, TEMP, 1, 3)
        self.state_temp.bind("<Return>", lambda _e: self.typed_state())

        self.fields = []
        for name, kinds in ROWS.items():
            frame, shade = row(name)
            first = next(iter(kinds))
            kind = drop(frame, kinds, 1, max(map(len, kinds)) - 1) if first else None
            units = list(next(iter(kinds.values()))[1])
            unit = drop(frame, units, 3, 6) if units != [""] else None
            label = value(frame, shade)
            self.fields.append((kinds, kind, unit, label))
            if kind:  # a new type brings its own units
                kind.bind("<<ComboboxSelected>>", lambda _e, f=self.fields[-1]: self.new_type(f))

        tk.Label(body, text=f"≈ marks an estimate. Source: {IE2_SOURCE}.", bg="white", fg=MUTED, justify=tk.LEFT, anchor="w",
                 wraplength=340, padx=5, pady=4, font=font(8)).pack(fill=tk.X)

    def new_type(self, field):
        kinds, kind, unit, _label = field
        if unit:
            units = list(kinds[kind.get()][1])
            unit.config(values=units)
            unit.current(0)
        self.show()

    def typed_state(self):
        try:
            v = float(self.state_temp.get())
        except ValueError:
            return
        self.set_temp({"°C": v + 273.15, "°F": (v + 459.67) * 5 / 9, "K": v}[self.state_unit.get()])

    def show(self):
        el = self.current
        tile = self.tile
        tile.delete("all")
        tile.create_rectangle(8, 3, 192, 109, fill=SERIES[el["series"]], outline="")
        tile.create_text(18, 8, text=el["z"], anchor="nw", font=font(14))
        tile.create_text(18, 28, text=el["symbol"], anchor="nw", font=font(30, "bold"),
                         fill=self.state(el)[1])
        tile.create_text(18, 72, text=el["name"], anchor="nw", font=font(12, "bold"))
        tile.create_text(18, 90, text=f"{el['weight']:.6g}", anchor="nw", font=font(10))
        for k, count in enumerate(el["shells"]):
            tile.create_text(183, 13 + 14 * k, text=count, anchor="e", font=font(10))

        for view in self.views:
            if view.winfo_manager():  # a closed one catches up when it is opened
                view.set_element(el)
        self.series_value.config(text=el["series"])
        self.link.config(text=el["name"])
        self.state_value.config(text=self.state(el)[0])
        self.state_temp.delete(0, tk.END)
        self.state_temp.insert(0, f"{TEMP[self.state_unit.get()](self.temp.get()):.0f}")
        for kinds, kind, unit, label in self.fields:
            key, units = kinds[kind.get() if kind else ""]
            raw = el[key]
            if raw is None:
                label.config(text="N/A")
                continue
            chosen = unit.get() if unit else ""
            factor = units[chosen]
            result = factor(raw) if callable(factor) else raw * factor
            text = str(result) if key == "year" else f"{result:,.5g}"
            if key == "ie2" and el["ie2_estimate"]:
                text = f"≈ {text}"
            label.config(text=text)

    # ---------- article popup ----------
    def open_article(self):
        root = self.winfo_toplevel()
        name = self.current["name"]
        title = f"{name} (element)" if name == "Mercury" else name
        page = "https://en.wikipedia.org/wiki/" + urllib.parse.quote(title.replace(" ", "_"))
        card = tk.Frame(root, bg="white", highlightthickness=1, highlightbackground=PURPLE,
                        highlightcolor=PURPLE)
        card.place(relx=0.5, rely=0.5, relwidth=0.66, relheight=0.8, anchor="center")
        card.lift()

        def close(_e=None):
            card.grab_release()
            card.destroy()

        def click(e):
            # while the popup has the grab, clicks anywhere else arrive here
            inside = (0 <= e.x_root - card.winfo_rootx() < card.winfo_width()
                      and 0 <= e.y_root - card.winfo_rooty() < card.winfo_height())
            if not inside:
                close()

        card.bind("<Button-1>", click)
        root.bind("<Escape>", lambda _e: card.winfo_exists() and close())
        card.update()
        card.grab_set()
        tk.Frame(card, bg=PURPLE, height=3).pack(fill=tk.X)
        head = tk.Frame(card, bg="white")
        head.pack(fill=tk.X, padx=20, pady=(12, 10))
        tk.Label(head, text=name, bg="white", fg=INK, font=font(20, family=SERIF)).pack(side=tk.LEFT)
        tk.Label(head, text="from Wikipedia", bg="white", fg=MUTED, font=font(9)).pack(
            side=tk.LEFT, padx=10, pady=(8, 0))
        ttk.Button(head, text="✕", width=2, style="Small.TButton", takefocus=False,
                   command=close).pack(side=tk.RIGHT, fill=tk.Y)
        ttk.Button(head, text="Open in browser", takefocus=False,
                   command=lambda: webbrowser.open(page)).pack(side=tk.RIGHT, padx=8)
        hairline(card, GOLD).pack(fill=tk.X, padx=20)
        scroll = ttk.Scrollbar(card, orient=tk.VERTICAL)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        text = tk.Text(card, wrap="word", bg="white", fg=INK, relief=tk.FLAT, padx=22, pady=12,
                       font=font(11), spacing2=3, spacing3=9, highlightthickness=0, yscrollcommand=scroll.set)
        text.pack(fill=tk.BOTH, expand=True)
        scroll.config(command=text.yview)
        text.tag_configure("head", font=font(15, family=SERIF), foreground=PURPLE, spacing1=10)
        text.insert(tk.END, "Loading article…")
        result = {}

        def fetch():  # runs in the background so the app stays responsive
            def get(url):
                request = urllib.request.Request(url, headers={"User-Agent": "MolSketcher/1.0"})
                with urllib.request.urlopen(request, timeout=15) as reply:
                    return reply.read()
            try:
                query = urllib.parse.urlencode({
                    "action": "query", "format": "json", "formatversion": 2, "redirects": 1,
                    "prop": "extracts|pageimages", "explaintext": 1, "pithumbsize": 320,
                    "titles": title})
                found = json.loads(get("https://en.wikipedia.org/w/api.php?" + query))
                article = found["query"]["pages"][0]
                result["text"] = article["extract"]
                try:
                    result["image"] = get(article["thumbnail"]["source"])
                except Exception:
                    pass
            except Exception as exc:
                result["error"] = str(exc)
            result["done"] = True

        timer = []

        def stop(e):  # closing the popup, or the whole app, must not leave poll() scheduled
            if e.widget is card and timer:
                card.after_cancel(timer.pop())

        card.bind("<Destroy>", stop)

        def poll():
            timer.clear()
            if not card.winfo_exists():
                return
            if not result.get("done"):
                timer.append(card.after(100, poll))
                return
            text.delete("1.0", tk.END)
            if "error" in result:
                text.insert(tk.END, f"Couldn't load the article: {result['error']}")
            else:
                try:
                    from PIL import Image, ImageTk
                    text.photo = ImageTk.PhotoImage(Image.open(io.BytesIO(result["image"])))
                    text.image_create(tk.END, image=text.photo)
                    text.insert(tk.END, "\n")
                except Exception:
                    pass  # the picture is optional
                for line in result["text"].splitlines():
                    if line.startswith("="):
                        text.insert(tk.END, line.strip("= ") + "\n", "head")
                    elif line.strip():
                        text.insert(tk.END, line + "\n")
                text.insert(tk.END, "\nText from Wikipedia, licensed CC BY-SA.")
            text.config(state=tk.DISABLED)

        threading.Thread(target=fetch, daemon=True).start()
        poll()


# Compressed element data
