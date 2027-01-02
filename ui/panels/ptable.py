"""Interactive periodic table panel. Element data (from mendeleev and pymatgen) is built in."""
import base64
import io
import json
import threading
import tkinter as tk
import urllib.parse
import urllib.request
import webbrowser
import zlib
from tkinter import ttk

from ui.theme import (CARD, EDGE, GOLD, INK, LINK, MUTED, PURPLE, SERIF, UI_FONT, WHITE, apply_theme,
                      font, hairline)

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
         "Boiling point": "(K)", "Electron affinity": "(eV)", "Discovery year": ""}
HEAT = {"Category": None, "Electronegativity": "en", "Atomic radius": "radius",
        "Ionization energy": "ie", "Density": "density", "Melting point": "melt",
        "Boiling point": "boil", "Electron affinity": "ea", "Discovery year": "year"}


def load_elements():
    return json.loads(zlib.decompress(base64.b85decode(DATA)))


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
        self.current = self.data[5]
        self.focus_series = None
        self.expanded, self.size = None, 40
        self.temp = tk.DoubleVar(self, 273.15)
        self.color_by = tk.StringVar(self, "Category")
        self.search = tk.StringVar(self)

        left = tk.Frame(self, bg=CARD, width=380)  # fits the longest value of every element
        left.pack(side=tk.LEFT, fill=tk.Y, padx=(8, 4), pady=6)
        left.pack_propagate(False)
        self.tile = tk.Canvas(left, height=112, width=200, bg=CARD, highlightthickness=0)
        self.tile.pack()
        actions = tk.Frame(left, bg=CARD)
        actions.pack(side=tk.BOTTOM, fill=tk.X)
        ttk.Button(actions, text="Draw with this element", style="Primary.TButton", takefocus=False,
                   command=lambda: self.on_use(self.current["symbol"])).pack(fill=tk.X, pady=(6, 0))
        self.build_sidebar(left)

        right = tk.Frame(self, bg=CARD)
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

        self.isotope_link = tk.Label(body, bg="white", fg=LINK, cursor="hand2", anchor="w",
                                     padx=5, pady=6, font=font(10, "underline"))
        self.isotope_link.pack(fill=tk.X)
        self.isotope_list = tk.Label(body, bg="white", fg=INK, justify=tk.LEFT, anchor="w",
                                     padx=18)
        self.isotopes_open = False
        self.isotope_link.bind("<Button-1>", lambda _e: self.toggle_isotopes())

    def new_type(self, field):
        kinds, kind, unit, _label = field
        if unit:
            units = list(kinds[kind.get()][1])
            unit.config(values=units)
            unit.current(0)
        self.show()

    def toggle_isotopes(self):
        self.isotopes_open = not self.isotopes_open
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
            label.config(text=str(result) if key == "year" else f"{result:,.5g}")

        arrow = "▾" if self.isotopes_open else "▸"
        self.isotope_link.config(text=f"{arrow} Isotopes ({len(el['isotopes'])})")
        if not self.isotopes_open:
            self.isotope_list.pack_forget()
            return
        lines = []
        for mass, abundance, half_life, unit, radioactive in el["isotopes"]:
            if abundance:
                note = f"{abundance:.3g}% natural"
            elif radioactive and half_life:
                note = f"half-life {half_life:.3g} {unit or ''}"
            else:
                note = "radioactive" if radioactive else "stable"
            lines.append(f"{el['symbol']}-{mass}: {note}")
        self.isotope_list.config(text="\n".join(lines))
        self.isotope_list.pack(fill=tk.X)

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
DATA = (
    'c-qXpU6W<EaV7d!9DHt_021GNlQ^>MuqZPm&fKvT^H3y9Vuz}`82#ZH&W-!uFMz#~NFX!!sU|5~esGvZpHrt!ZLF0a'
    'D_8#M|NZR$e)dcI>a+Jhy!rb1>9b#c_D`R^`t0q)o5%Kl{_yR)=f6C@t^c3@{rLJX-+ie6@@7n~|N8OW>&N%?pZwwR'
    ';hPVy|Ksr=-afy5^Z4Q6>3#jje|h)(@%#R+-`9Wl{O$1rzI%MCr@#D@{a>#>tMB<sxWTK>-aUN#`eXh7Lb#b%pS`X>'
    ')w)|K+1G#b@YyfTEd_5&c=g%0k8j_<{_w+Rzsxsy{DrCipEr+BANoHp<<)0jKfkUY9?T6={aHUeKD?_(DaKcyefaM2'
    '-J6G}_FgvI`nt!b$8SEod;QI4zkK`g>8XCO?;pQ;{pa@I);r_d=Xmq{)ZPH{ExY;_|MBqs^Sky2#njLB=a27SKfmqo'
    'XVa_CzIk~1=Ht`DhsXMB2G?Hw&GUaeJUzaxAI?Gh@BjGrf7kc6rv2YvzkB_*eh=ekzj^-d{rJEC<MlUxeSC-i`Sr)A'
    'zmEU=hv$!P|AL?QyZ+mq|4~oc_Y0~0;CCP2x39#T{<Ge<Z_t`-j{ki9{`tf6_wBFtr$5<OrQAvm;Z=W|{=fcQ|9Fr8'
    '>(!s&RsHAIOGobbPYX8(=ePXo!@G~|$e%~9w4e3E`^Rta=zOOf*-1Q3pm=taj-wc0JNjS$->d%20)1v5$wT}2^!no)'
    '^2pZrHW0}(`}^mwpC13=FAwh@>BE}krxnhp_4vBS<7&Z-=N0@d<a9o-zp&+&$irIyl`%H@@wA?Q+WxTm8vx+5n%hH8'
    'pVa_Yk7}^R(I>TDluV!0c1g#Bdc2lCr_Qd=sgLtH^?%Ffw2;Tt3@EAJTdG$&u8*jD)xSIt9z)-s-cqt~c0O#;fcCUy'
    '6K|z{xo?EW4Q`?S@&7M9Ie&<)f7!6TsNjpX*I09&M58>tjy%1;dp)1t-@X3u-TL^}59`Up`>UtFK0LkthYPF)`t-gU'
    'Xj{Q6ljqkX-iDhiwt?n>x6x+f%kl^ZhtIFC2p7Y6f^D?n)*y8}!wnDd8P5Ke=_6bLFr`rFQ|v+p`V`k!%!k<e+|I^R'
    '47Xg?r`X1{KE~F$`5YhbEI!Bew^SZuYw;oWw}Q{GZ&Y<Y!m&P-_zc4Y+D0$?6FeW!{=ZhJELKBGmyGc6)-OlG<n*fa'
    'KLS5FpWN(n!zAg+wJG2Bn}E-5`v~h(ZO=EXq`bcf_TP1U2z!1D?&g-a8yCToi|}g#<G+4<_rueM<ds@1*vxLj+sA*X'
    'f2I%Lv0DM!tr)0oZy}LeVenRz%5acQP=}i*7s9r`!-zgYH2nsg@kjEOUWnB099{@8{VzUmM2#;@F3XLmk8L0~!p58T'
    '4zGkWg<gru!(g{NVPU%yhQuI8e1dl(8Z)j$Xc&f9qTVcnSHc;*6Oa?$3G3#asQ-puirawoaElz+gK{lScn<8jJF&Tb'
    '_{NvtKK!s_bGGfSKCBP8?NN{LK%W0kdvoo#`C^G;#v@*%%G5&!{)mIU`M5v+BQWB3=Dh4RNO1d$&MzVre%oyv;g3cj'
    'f!-T(ZJysfFY&s$WlJv17wv{TJ-_~za);BdiNjF61-|2&WV|I6JxVq(xC2s2;K)^}aUxO&xInLphvXLSFw0d*?aIxY'
    '5^u5oPmK~9K$F{213P+K>i6INrsr)5HJA^CKwN`;dRg+uAIC3tT$Q5JM`=)ocg2_f>>roKfq6-^9)VmJJ2}MH+rD0w'
    's9ctDCj_QAFGWiIR!Fd)kAz?kS!#q6B_65Yc{VpE9*s+3IFF1wk#3gV7e5n;s9Xzs5b7K0S{&cz`uP*W2YXdk$q6Gk'
    '77zl(j`a%$s~nBH8Oh!JeBRB^AKrbvUe5ZAS^Ls#+H1Ge<1MZE9NyA|8A`ntH4t^jEp7idSXeG8i0O$bnOxB02rp<Q'
    '&O$F}{bSLKnGT{l?`5u0^}LqHJL$>E9@QmsE0ehh>Vgu~Irow~nJYe#xNcrb$b0sjM@X~B{UfZZs1%g2s$Md8{?U14'
    'Rj-lr4Nu>^e*5vmBjuj@$0%NouPW+A>BNs4QNR1Yt~3|MbMITMFI};8FwYz5j*Z+?x?~4#u1DwBQnO6$mf6T&wcN6`'
    'KyiYO@ODmq&A6C}T+H9ki~0N4A6T8MRSnWhuV&D$W;m~=TL?7HVpod`ydA}ZCC+T=uWfah^KwQ<=rg4X$RyBAuv8Cv'
    '!Q-OPWsWR=<Xz=v!N2%|hPYi&OCrqhH>@5wcTo7rn}y_FVXJSA=gK=CTb&P9IOzTdDaf;yKgH*>Rc@ta!21pDHHpgW'
    'B1?u>^<t+Yo{jr<Yhjpl+x*R@{ph@Gv3>`j+&1TgJ2k!*r{A~ZTUn0=%kyhLZd@zF?nhp|z~TCuW^zscbzakd{Xai!'
    'mo&60&`U3A)GlenOX}$*HKZaPZMK6yeY6d~*L&)E)Y0#0@I9zG?rCXJOeXi#Z}&7^-P2<8dQDx*FTSQn`D9+xNQxr?'
    '{+8FYhI|39Y5lqkVbfegR-qm}@~)EAJDJ-P_J5@-S>ubWM3^;Th_JKmh%ljsJ~1->s~0(iB;D22YLYI?p>VE;V8psP'
    '#+fypPwUT{SF)ELr5jnFOW01vg}g!7P6kRPepSa;(sQfzD2z~{h1|<`3~``PE2b<bNxk3s`hFL3zyERG?|*#y_}rdI'
    'dc*4<y*GnicEyu+#S>m}S_KXBir4Q1ARkw}e&3aN%YMZ}&)|<MUjIoRSG)nHpLuMK+YQfGH#`GvI5}H`!%4(7id_0l'
    'VJr6dt=1DgDdVTV;SE2*=D6S|j~?BomKrY?+o`$N2v3br{unp(wpZf^U4l?*87-rVze(mxTho%%OA;G<>*XT6pRMy5'
    'LB64tqC=LiXuUU1zM{ZS&acE}&u{POqVceNTv1-jg+yv<>q*9#eE%MSwl$U)IivkC-I5Z&;VH2-H1sBQ-rqkiDRIq!'
    'Y%1wfx^?SK&vL(RvUz=SLTpiWdtQ%!wYKXrV94EidvO+bZ<b#4rM7##(N)CljNY%ax8yJTbvu<OLgoH%*{^eP>DL7e'
    'xLaQnw!1zGnn^EcUQ}+{<pd?Gv@v=$(yibPAr{7~HTLpSi?H6>R;!dV%W?y;DL&d5sV8CLt-ZO-kOkI$q<C+wMAqlW'
    't4~c)u5RVVJ?a@(x2Bazxx1+s(buCHXY40HDjn;IitEnbg955H`TfI$f<HcgyY_o(d{+83`-JYNThV~_KOMn?Y-az{'
    'x?=LEVF#Z|OP&cPG&nl&pf%=7OA^lhr){ZlAvJ8;|Fj1^lXg#iacr+9umF%(!3oT6Pkk&3?SD2I!P4tF8V97;6K1Il'
    'U=09j99-^~%HnO-$~t5pn9!SdBf6)xYjAPbny}Db4HNNlZ>_<3vyYGVAjQkxCw?<V84Yee1TAEa#+FUIQonSS|2<x*'
    '(zxKe=a27r++1#Z>^|<cN%jU=z1>!2X6M>_ir3pahK1vL`@p`HalLJ1cros`1^z0h1r-kKiVPGmY-1-;g^Q%XMLkmM'
    '_O9H+7^)8X;x7|pzIgb{+sF4C%+!GKV75>0D(`4B`^xoOpJ+1^jZ|-O1TRJ(M-*@%O#xc%vo2mV%j{8*BR~VUl*-m9'
    'bGy)@%<!Y;9YinGX?OveLoGsu7KPO0*QPQ=Y$}6_GcEoaI*Tw{$_Y`%$5sYMlyMYgpm2~WB+&g{!iyFRC~$F#xx|u}'
    'yXEAS9NV^R%@r06q})q{V%@7X`>d7DVox#T;3JLFqj$XYH~^#3OM6CEgenAMCBSIK8lxZvB>u$=$jJQr9FQTj00w4w'
    '&w(b)Z&N`HURxZfk@-)`I-V2_PrOlI<n47W!%`*Jubw8-{Oajr`$H{26KgzUDbjrT{Qko)KD>Kq2vF}H4{V%{H4d>R'
    'Qmg@@>?%2=G$I@CAg|4NjB83I8{dk|Bh#sWLJBuPwTa-;3ODt?lk55KENh%0Ey4{T*g#EgEzz);t|nSFEL*x`f#?(S'
    'n(shwkeqOnHWAB!o2KPB;U>+fri(%kxCxd7H5n+}v{YwHbndsNisj_(#ubQaX|7(Ju-60v_6Oo#s~kZ_I_~h=<Ex;d'
    '#xxl#5MIEOGTLh`-q{WjHg0<@WPnDEa8=N7aEl6PctKW!k%qe^r@%%{jhVb);6@SPD<Rr=1vv_TQ5k=O{U^N?IJP6u'
    'kKDb;h6?8XNR*?0eEszLo3)nG<YnQW_{ZxA;}KyB0T^qh{Kp0x^Jt8?T*4|Wa8M#j<zh}Gq;bLJ6=VF8JCzk<dIfe-'
    '7+9(twWUu144GVZR3;b9F8r}}6F^%#5e6=l`caK&I)IFjCdt(lSW>49v@g<C7z@aZgoUd&5lVnj=1f<3jxeC4ehl^?'
    '4=Cx7utU&nMB2T3ksI4X5W5}~Nc=4(Nx@xVr2dJL*hs;AC7jBk4S`@Dn=OwUU=nY3E5|xS*tGo$<1-|ovO0hy7^fqN'
    'w`vd)or)#(RiJ>06ON`p#3*25dA(KzlX~R!qi_#`sP^#7i9la|_x%3*@1E=9O+cs>u#(F^LP@csQ9zlKrEp|s6Q|Yt'
    'BE~z($7s?j+yy5|oz7zD0YtGSMrvL66zfeGid5)SldMdH6cxlWE#U0^o3h6_mMAImkD9|E0`?cSZ>$MRu(PRkKfQ}j'
    'dWMeUOj;%*#L7oYJDgVfxLE^oCUZRh8(3I12tpjG!D;)GQ(f`Eks3?4gljpP(narNB=LzQTc~Z`A~=V0CvGbsA%u9N'
    'VhCiOX$=suf_`hDh!x6C14evSVZ;SiKpHS&g;xa~VWNJN?tu>#SN@TNKOdj|-16QDJkX!zPu7O)uoI`cGHbBYx+DjQ'
    'o0RMl0+}QsPK(%kQX*+9dvk(dPI&x9tJza^<x({6iQFjV7%F+Ty_~#Ao_EMG?nRJu3=v3(liE-JG{|uTamqP!K_N#i'
    '77p~VkpsjiCWFxI97T{U)C+JN;F#7B>maw#XP~x}rYI9Ru8ppx=;Y=|QwNE!8V%mm+t&-`#6FT4@<si${?-EgjW6Xy'
    ')a|rjF0@s+28iU__KhHd+{#w>!Z4(M&<*4Uen8}Z8Uzp{z}4uT@xPkKz>FX11!b?-hWy=%GS!ZLPU<|LfA_SjRw_{X'
    '@FO%UJM>J|O8ZJB=z&{_DGu36w2<7^&W7GVJ5#V^$@Ct$a<f*KrkO?HZ6ANp^{@y+KGDd>xm)ow1FLbWCq<sv|BK?#'
    '@#2X?g%*^5l!mldT<+o!7$P9`M7UBsZ(V`ffB>vF`>l0#Un60QUR8x6AQb9FY8s-XHT4EV<cUpcj4gbUINMKduNzfB'
    '>Ge9{Wf^<mprc7RWZCPXpF>w1r3R?DeDgA>M215+Rk*8W2cU!qDxi4lR73#>Dx`>U(~rQESAPn6-6-gFqX73niYjM+'
    '^^O#y-~DAN4b`h(eEt-b&5lj7&gPJUcW4T?6iOV*_D(UYo-R5}#<J^EYNwvA5}=`j@f$ALbg7vQa3Qpbw^pIjg*Iuc'
    '3l&;;&VN(QY?<NFZOUx?CTs__hp_<9+5?*v6%}|caOZ6BiIv&xqfoZRHgHNIvP`IkBF@E&P^QvnpO9HXpr)=haryQ4'
    'ZZI5y!fH!lx-Q>{m8O{wmEJ?yacNeqcfr8GpU`8q{dFGWsw|v_IY+vq8VdP#92@||B!dHfyzsXj_ydC4e*lm*!r6~N'
    'pn9Yio5Ed55LE>K3#lkQe|UJmb?aN}xn%cAq9DJ67m)>J>OwPZJ$#$QiV<Z&#`@LRqqz~Bs-XJ)5>o`@*5=tF3QAjD'
    'yE0MEdFj=skXF(EgfF-?%$%*WUh<&$1%7j&u>`?j3#?k+>ZT^hYvXfTU}cFa2v%2wLMq$ti0u|<1gm3}>Ll<&$(fi`'
    'wU`pL?y^+CB^NFRr8JXn{fNgw#oZueD>s_E03fw@ZrA^}E3DWW>Le$dp3FLLpZr?d{Fq|(j=*~4@yI$AjcmGc@#4Uv'
    '68C}@0#dr|A?ZM*8nf*$LM;MptT52XCs5JI3E5-7aV;KF4?J?h5hk7dNUvH2y=oQooHOY0VYrub0u@bv{y-;*pT5~l'
    'j_R+Hew;G~2gj*mGNNQM*1XYK#6|;MZAa?t0d-8)o)$4DI5u!og-m;~y<%UAb^*ue7jO)>0z}6Ydcj%OF&#cr1Rcrf'
    'A{?ejh>l%8aA2cdg#}C2Ig4K~l?8pmW<++`PGqb!O_0$aJ<J6ee*(xs;Huv^%PX3O#%8^N<tv{grTUyBFVnYhs~HyA'
    'i)gFTf!~u(-%Q7%mo(YFRnx2-zxk$^$WkncxK`7^xW$sbm(z?iP3_aP>xkQ{S_EoqKzFF^ezSi5g4Q^e<7k*OUb~ho'
    'SPDfFw)wqhFo4ZRt0G&`kqrchjq23v&x~xZ{uK4hH{Kf}0jeDT<2R)E|INeOO*`I{W+Bkw(64lvmDAC%P)%nPCrX-7'
    '#<t?uuz|`;2cTe}SZ|uA5{Q;}P%unoQFU(iSxwW~J^@K}V_v~9OqrE)y)A&TVt=;<4D$|#$H3^RfmlPu6wC{9-7vv0'
    '`6;t1au?uu5IYdYqqw*Lq1s)1p_W)IUEPrqi=x2hB<7S(S}42|fkmrIm<hCATFoD<5~<a{iwAZX)J`U*jjqqFuBer8'
    'IK>xWh=y(2wEwtK%}ci{Ksz!J5zt^yVgnFGxddqZ6{D61QH8S-RXCGgm2?oq1`<E|dEu-c>1lMlCjbK~ZU2f0z`lC@'
    ';o<EDf;Fm->17z`bquTl3^7de)JBkiV1{hb3d$rpKU?Y4Od(kDZV`f=7Ha63W~tb;YtKkXSo00jtTJiA&#fqEX2R?N'
    'Xhe97Of4vw;x28cO0YE~OkIw23c+YUv=F;AJ9S{Tcfw8!!5I<y`nApJ*|^Ftn#yg#!JmL>Aav!;xKd32I4~`9-zbkZ'
    'PnpBrD217#cK43?m^ES=0oq{`$urL^58_ooOE)jZZuwPmH&Jd@(Jb7=ptK@cA9@!~EZXOA5gI0*H(ubw#IqByglDi%'
    '3x%Ml^byL0_UOQ}5>zY;LB%rR*%(*`z-lE?uOR;zEUQPl{w&_pp8=KJ|BnfP|Ks89!xjaGHm|oR?k^B9Tp*w&2pH)g'
    'p$iiMlkeH;Suq5f6CYG`3>DkF;9rXqXcXA|77_oPxvg4|imcHtGlV{uZM0`*#Qum<5&zO&FtmHe!@6lA0A`&bjD3);'
    '<6m0vuOFQF7YY8g|M$Q@GTRd(aleC2YQHr+UO2QNW}12tO-wUSH%5+dSkJd=OELJQwiG)FfznevCGi{lWxQ@B?FuxH'
    '20#6qqer2Y7wb0&$6xi!1#yEtoJ}OG!)d4FoeF4;`-RgHwU)g}J5cSgu@GU+>LHpFv>h0u6{`Z90EYwEtPu7MWb=H`'
    'aUh%HGRA>yw(ujbL#19^jCye~-jl=u9SQjS9hIiMdw#P4VpHx!`!Ya`7l7!ng;D`ADj{Kty+VFEOGi3ZeUt$a5f>NT'
    ';{6&C(hf>-Yebk=L9X|kAh%tgkrN*i*(k_8pl@-M-lIVPf`)M|5L&>bIIs4(CK?G3Ax%qZ+ga(HJ}REtfx-faW^+`z'
    '4{p|}K^pM6B+NR2t2@!WfJcPm2Djl^1=?DHDk^e`?!uwuoaa~rOF3IhE?h)vkZ#G?4J|9QwY)e>jpGVzrFHhCqgGm!'
    'g?a<l+|3su`a`L2;XX5%ep(g*Vozx=1CFMN5%6#Tn-}VR1K7@%ponZBbbk@rfXDL#+oZP)_(uo|wl#J9OR=pU>E*?!'
    '=i|xT14}x*@Wop?8UFS!4{smeQz2jQx3bJGT!3Y|1WS@X2N5i5Qscal2gAFbd>D?~LZQ;R6)G1I-`-DY9uVHI4iu}5'
    '4`Sc!G1|=sLSppT4MJADWOG!7;N@CFv_;9DmwpN{P_`w@VwqrxRcqPu=Y3eys~r`uc2vAtd>pvvxcTUSJwaqV<GIZ7'
    'cZ73-n19sSph6f}r7`M57f&e}YPf~6^*=B{y)pmu5zM((1<U*E^b#Znbhpr;cE$C9dO5HHA3EtOsON8C(-~uunsvxa'
    'LMdWEo-mv~5bxASh=`ZD+0H<`!s{gi@uH4+KC;GIoX#IfK|BEV{G@3tynl?OS0Iy~wWqrkNIHV?kHpLCpI7hsP#;YH'
    '!rVJwpr<G3nVo{3#em1rFB|LvpE;2hj9pqV3w~~c7>CEfGW_MuI_SQIo1y)AFxoU5dhWHy-AH$tLN)80d!_h+o_@`}'
    '&CI<Mi8ZZ7@XT{lgD;lW9`6jgqgIXA5hKQ$npzfwI$}o1ataJaZe4}lhH#+{F@Y5{Ny8!Sf|)R_L#>q39*?db{57wE'
    'xbMKKC|H_SK&nnw5Uh9CieYGX4$V^G5^=C^GN53LIM_=ID~d-fT^3$ijX<X=Bpi%;a2h>X2_r#ZHUe^v>PO_2kpY6P'
    'aIb)v^<kX>gH{lC4;+kqvVY*9<GISfLBRzjIn^8~dCgZb=_!7S_i%L?F?l9={PWij6}$+t<{Fpw{VOkk)^Y)@fkJB*'
    '%bFEEvo$1(2MBT5$CqboC&f(BwUw=Dbn2D{_kleGUSspWSvuVQh(Jkgli+JEi;+m^dfF9WK_9R^OX{<^Lzm&0C7W+m'
    'uM=T2L0B`h`81PxpMWSK=Y+|*wQzw~wYTHd-i}x6p#vrz4^;+AM&Sr%aWg3rI`Ez)@~EL}V#lO3XIs5_*CUQlF|{d@'
    'O=E-kajK8wE&<0B*;H)y+nH|QI)E~?)sTKeZ0u{?qTj>T2(#?TQ50v|Zbb%5C$wzh^tIhYJrTViy^fYrMxONs5u&9K'
    'Di5>_hNJ9&OX+1JtKb%IX_`_P1uh-8cp7*qY|Kbeb)8R1t+A$j4`u0$%<o^*EfDp>KdmSmi}No-*%nr*FdGTX7OTK)'
    'bS0ygirp}FYKRgn5NmT>AU4qMc`<9P)cRv+orJG`&Hl|CC3Yz<z4O$CbgM61+40qo4N6JF*DZi`S%z1lr;H?kB`YKk'
    '3DZpd!)9K9)ka?0L`$EbMVq`qiiJj}!l<|W$YC=UG!V6(<#iZo8g73!Ftq)>f()Uqdkw6}n|sigV!4Pk4>9Pf&a4nx'
    '9}NH}RZ8naVVi}j^rjU;U45>_NE+*mrrVvYKhW2RxImDUopI(QmWA~LMuTU+eN5CjT*T1AP6~C45~I!iC27u#ZxEj*'
    'pKQ8-0i9X!dcaWAB*xDJJe}i(_KBXHyC-~R9@=KI9AQ73*~tDevr*OdS+7FmdjpL?2ZKKUNJHZ9E85aEsjkv=d?8j}'
    'j0V|E8e2ty>I5CM&V5>LT~AFcuUtsoZ|E%6X6N)`gWtD9hH?wXkmlT%n!_3ndrx*l`US2lYubA@o|f!}ENgeGuQWd3'
    '+AVPHnpw&T*Paw>-GuA@p-=UDAaEV`O6?X82emsN)FN(Bi?{<oLs0RvMmSk%KezA0EA403_I$_%%gnqKFj04cRw&vj'
    '&vZ)sS-OXo5P-%a?|qHaq9!$&`}Ve>T~g7w0@3qkg&&wOzs~HVX6jZh7A}vasq0%NL#rDSirT_}7e~UQlTp;~`qG3$'
    '^3m*=i~%{o{)4cFD**2(;tEbhDNlJuQUDY@kAyQWn&9o*0ilVTx(x_*0w(M7tL(2`O&y&)`ghVL`}fyxzoDobZZGYR'
    'S-1pUBCiS}>Xw@;9+du=oqI-OfqG%m^k`q?Rr?x48(9sabfGi_-A!fh$i$KL)Z#03tM3(aSqXxu?9Hk#_5Ir2u}&s6'
    'UTcWHia4|<GK-m3%xzij0=alMvX;XaeiTu=<Q4ezd=_b-XO60Nr|qLonkrFRuQ2d4GXwUCp0+T!a?@}^z+~UFOg3G`'
    'p5FEL{!);QU4S6D{#58}ntth|J^ME~KAwIWUP8{cs$E(KZi$$Fe-&WwX%CzemU<Wzd(>5F;At4*MzVTR0#4{#TE)1N'
    'ZO9s+nFQn90h-P20~FANW8h3gO`G@@f$VfkqJf)1KwG`?o8uj{rE^WcC3Bv?eb`r^SI$r1ex!r60K3yfIxlqzvL2(9'
    ';--f*f!)w+8RrbVfx~_L40VH9hv3uVAl<v*6Lc$nd&o=S*Cn?VCgxs@(;pD+U3-ss0bR#rTx2s=-bAftj(LWkX5s;f'
    '>bT~5O2<pTK^<ZWYEd|-Md6?pg$H^j4%Jxuj66Wb+GpiM%NE8&NAX|o6h#n_HDKA!Ixg`V;b%FPpo!Ug4S=HEW}HU!'
    '8PhF$A#g2Cz}C1@Kua?PSpr_#SFW;Okvel}+DG<0MnqHJdn4=75EMu;HX<tUx&nGOF&IwRiUk={Ltj!O2BP&F+khD3'
    '&^?sTSSyF!26(_}lpu3FELMlp!kx7ToEF|H9&qY;IXov?%2|)@EG2YwuIjf$)$rSfTH9b%y-v}6g0r@OymM=}k?s5I'
    '(_H$pp;2al#agm{FEFEC3rCF#Crg*A@Vb;RcD`P{wbzJuwNR?h6_CNwV`I@kUl*CI0roNjSaqaoHP<#j4S$0tfv-gu'
    'r69oXT__c@uxMxnQC5-joNqvB<{}C#fd;3_$fMh1sDYwFvOP__wd$umDt;S6=Gk^LyUt+9(@H;DvCK3>>HrsEXnQK%'
    '`i>PjYoIK~ycIXQFRF0jo8(UZQ31c;#508YZmA7D9R2NoU&_pBE(7Rtne~^;i=1zJ*D}9O1wShU1sOnDnK|RA|Ly{e'
    'vFI)DZ-!yHRYOrP%tB-oZu6RPMxQ&U!lz(5kaan3xhKbU%lee})UodU<J;G?){y+IfQ|Q1H(a7FF%hS72TRHfDd!MI'
    'z?+R<FgM}Qf;EK>E#zGEGQ%#!tzWNkE8=c5T#*!Zdz7Vn*0mahinlgzB3$pytm|s=ZiD+1ZSzYk#E;3Jv&7)GN&cwL'
    'X+?FEA*z+&s8)gzF^k@Jcf4MQQD^9-dReT=#@tb*6zm?4VbdrGMwn^N-$p6kJbr_~T%1O@c?5=Hu$lYswjixX8AjS-'
    '=A>(R2maQFsJQ(d6IM=AQ2?_Tq0l`5v-D_ZJH(JP>=EpMOy~B=Sj^yA<tNXT^j^kH$K)3on~DbZk1(DOAJlNu3##Ir'
    '^(9(A1~KcA-bgF=8fk7>8$+VoKUP%QgWF1K$^HoIbOCRPdwS6DHh@d$pAIIb#W^6GA~~p+u&$4>d2tC1aODx|R#{m%'
    'jPOpp4TTz~1ZJUrvZE~9J<WZm>cPeP7V25sx;bZNog*U;=C&^4-Bi2L(S%TpDuFLz!myGr+9h3eO`BBnc~zU_0z=P&'
    '!$L}5-5-N$GCulaQKDSj?B<yZW;xuT6?igkZlZq_X5zN=sB(G3*tP^qh2E6<jws<ExBj0fyco#nKv?2ck+IL!@|R&Y'
    '-pj`fQK5OaLo<_)yH{17UV$LI($7K*KMd3nRYFPY8Biy(E>r?Yd)pTdW!!Vhp|fBTCY)XDEiC%LL(%(WMYky^_iPFr'
    'oizJ38O!~3o621b<5Rg6<9~!>ynwg~5w}DUaholz9r6X&pf6Cb7S}ecpk;jX>@QPo=4}5j+}Ra3%lNQ5R<#{hHT$-k'
    'aXi(WrEnvgNL$hrm*s#>E3@p(*@Io{)nNC<&hh0_H&~p7&xgK>eH+k?>hM@pi@s4U`bM=<u}(q0l~6Qsy)X8MtkzjS'
    'WPeg;-AO$qkLH73t!I`fg@h58dBBd#3EihyB{-qKsDOJFOxw0MskVSYW`#svCa7>)fmU=G#14DtLmKO+K`_0!w13h('
    'Wv@xcQV<F<15HC<!EM5mm=!#Yw|!X&0&4vYw`x+E<=*W_4KxkHwC_MuXL(3aoIb8I@Kge5y?<78bA+M~5SM#OU`OZJ'
    '{)GVazr6e5`wz<~TN@!SpX8S>AhT?lfBaVmX4iUcQIt6J#M;BGJ~V&*JVg%W)_p?IGe7UUJi=8x3_k0g`A6YTuRpMr'
    'LdPu4sc?Y5p=ti%z%Ya2V@2c)i#IE+0kVm=!lo-h)Fv-^qd3i->zahV2mm}Mj;w;Sz!r!lPgnIQDC?z?!i>wZ0<uXg'
    'MYNeT7s6G*8aOytkgZXr7*S(8{wQ^AaW3><tw=$2h1mXU3n#v*BTAN}8hMHnQVVC+9~ax#4@rv0$GfE{xKQLNC}&N-'
    '0kVh2b9>={SqC=<GR|hE3ofV_&Ksa3#?~);f6*Xh!N{<LsW&$Y$O=;*17rn}#Q<5sJ!B}t1yOTbma3U8T650^*3mh+'
    'KYTrL`wt(#e!UrhwVCrM7-L^;3kU*qYYPLWKF!~3N_HwGawxExVxx&eo38g5RF`O%N=Bp;93ij0x>RF#SnLm7q)Lfq'
    'Vm+a|@BbkSC^tXsb0OD+ZXoj;?kIDRZ2>Ut4|}OmE*&?38Y3JxuK>3rjk-b=YIdt-B(+40IC^}}xB3YCTM0?qoN-q4'
    '^tPzo_sHZ?C`^!=PkF|iQLTxB7y=rse0sSi>MLHba1;>(LK2dDhZ4Na3l?Kl=+F0Z6dFZ{dN|DbYs%oa#$m;!%478>'
    '`d&|47aipJ#Ry+po)vTlDwMYA1*3$l%wx7-i*46C6kO%PKz8m7-gk};Aa#k0g9~~#@*%l`3k(Yz_!&@Yg{iiIr9uS`'
    'u{3Z^F=DCX`c6BxOt>Vxr&BF-t+}_&#nB17Ka#lmk00JWzx}WQbUHW5fAZb}5vBoQx{!J^7@}v3#b<PiFn%@bj#E+5'
    '4425}f*3ZNT659hOZ9Gsv?|(8uO(EpB_bm}CTi5h1z`6<yQ9)^#Mp-pMvSq4jHK-t|CiQw5-o9$h8LhFD|3|*Cg3U`'
    '?A`O(xB<DT`&mkm%TXGea?HYD3ZA5zCs~H%q|yM{t-=ef+NR)4RC1P=2Fy(yZyRxI<)`eo@#x$N&vI~`x^tLtkh}0i'
    'tRNTMp&8=V=ff&%?qz`my9>$~;vNDIlx;f~_FuVR8D21v#JWJ(GoOL9;P#SpnSILLBxt~_7nb=An2o`yFblD;=MizX'
    '<+N4<+BUtBG^7<e(}=Xfr$M9*hFzSBPE(h|&Y~(*vgV$fq@yEu|2Dz<-#%1mTcNu?9ETmwr>$5JfSYbv08p0BfK7l)'
    'XPjBvgnnB5q!Jc?UAuG&yFZn_-@VO_<R!o!J2?@!!|WBh!`uYx)s`*fvitl;bY$hsS{(^}r`WyXh@b1YBH6MKNw1JZ'
    '*Urryr#C@}yc(8#6h}z2I)ERYI)E>PDyW+BH$^n%3@dn|rx%NZvEk=r0YK_Q23mis2$hsslZ|_|gfzH#p*Nv-Fnd{^'
    ')Y7&Wu6VAyRtx~HG{9tcB+3n&M+VkqyJv-nzt(i=(|R`7xbr%FnUxd)xN*{BuQ`{Q7;Pz2!6ziE2;7z<Zf}SHT*QjP'
    '$cn^}b$l(+T*SH}l%mav6eS1Mau_i<1s#K(V+jJv)SdK63kDlT#BRTg?Y*O8d+)w^-eevHhaNv^IfQ`T%YFz)9ohnM'
    'M~}{v@(9Gm9lhx_h8Zv<0^dHSqQf`9YLDL9Fkw;FLE5MHW_cuR=*{D9vk#I4;*Jh$fg}dSK&TieM%{60>l~Th%T&Z1'
    '!_^c?N;-J!_Ni%3mTB`;Z0S_CS{HvVNi{MIdww!|hFQhnboffijWNq7*igJGV0Xp^Ii4Z#=y|$bGF>6KrqrTNxgxOb'
    'fr@Yhy|OR93X8U_#J5_uRRlhEDGD!}8G&(IZKlF+E4)Jg#a5ZeEHzZZ+O>LRqRd`CF3OGygx|zZaOM!oeuNo;VXwlk'
    'V_zYOs9V73s2h{fVb`Xj<E|B^QxSMm7C>3QF>T+=D5J2~S@d8QUI(g|a!n%c1nHhm4F3LWYGU;K^#=1$qx9%Mc?E`q'
    '^FU4CsSzh#f)R2?`E;?#o7KrEV4x0Zsj##ayX$Vqr4a5`q>tTcb`8|y=8i%3e&@xD6Zp_d*}IsYbTMt#M1AYbigjQl'
    'Gfr#5gnD9*;WJ&DI|FqA>D39ptjepiT076v#!DU7VhXQuCt2){Mn#MpA|0WSWDJrg28PUDiqH|BjN^DcUKf>!`Fspk'
    'oSX&<%nrFCwi=*&{H@tG%QB^uWj9|g)78wez<zdQx%jcn)?<_*+lKvXo_)6cPlK2(p!u9e(GlA#h;7(B4B|B~g$bf{'
    'F-Avg$Wla~XOUfvlUveNG`yAqb8Gc7`@n0Lb-WhJP1btVVbt27THLkWVRtxy4lI5_>_WeIe){3-inuEc96G*FT>BxB'
    'z})-+UBMu*K>bw<cntQ_Qe;2u0!|9ZORdHi3#*;|)q3ETtwLOi><~7;P|^$yW#xd(wtpP|fbK$~8!^|h@wUi!hWpF*'
    'kKm95z)ccxF#SUNuHb_NqAhf25vGD=ldt?3A1xwKbL#XhumTEhxKL&xgrN%zt=P#3zJ)QmiRRX-eZIgqg_OCD%=6Z1'
    '3&DLi^weW;&ow9&(Mw<OD~8~0fvRZkQ31V%*ik-9ZNZ4>>|9~8KAs@XmJdL0+FQ4`cpIjddZm1;Z>2rzpM_}OvyAPl'
    'L2$QLDCQu*$He)<<1QGZ0KAKwF(U3oW=9wTupfoO@FQ-Lpgl>9VR7^lbZl>iwNV3i3qeQsY;<%FSx0vtgv=mbFowRQ'
    ')Y`0<_U*lW@}3S`ens{tfA#pycW)oJ&TMI>`UyUH`-#jMFgZgp)vKR>sM5`CT_|tK_PjO}Ko}#qKpCSrx-05voGjb('
    'C|it9>C+Ub46Zo(tH>4HyFc$kKtQ=7{tZ=+OHcMZnTpYcG1OVfth(l9RlQC`$*S!_chL~XhHr`_*}|Sr6kKX_Q<QQ}'
    'GV7QM523?b+_ddiYTr<tz))pMf*`Q6dBh*NjR;`_vafB~l8Q`x>b9f7hqjMD{dI%(IVS0&63$oH2hd?Z^iL``AenF8'
    'EPiK^EU-`)y>J?-53L;7TmBQ#v1GRxLF6wc=*TZ75(D|Aje;|*hl@IlBxRq0y@<sDt4V5PACiv!hb5wn{Zebd7M(Ld'
    '_pPX({o-}^hDtphD*eMpD#WZ1ytNye&#y_JybVTTlRz>M5M8U%%|#Q2b&6TY<Vdd1>88^s<s=gi>nc|77q7syc?H%W'
    '@>p;)^ADHR{Nwl<kx~L*#k!ZEfQWqT+H3$jeXHWd9REx|eD_uRZfs&8%Lmgcq8}Ri^!N+2jq<<L<4k4;=_o7p38V)u'
    'mqwpVR=Tz%(-5asx?)A4hGXnk(*Ff3v?-7nZn1q!J1>NrxCN#lQD(PI<X2j-H#z$#-O5$c{WMOnaFdU0uQ|wP&?JGP'
    'ydMd{Rm$5%osANj*b~GT;v9l^g=H;+4^sa&*Ed~S#f(XiFN1Viu-3NMq%0Acvoma2*qwvy-0i(*A2SoUN(H3$^xy+$'
    'F9_k>`6M%f4OUMFO3^7H7EUFgkFHEgC^{ubX%aZ9p5D&%rMMRE4bpl#Nc)HH2+e%={OwLMz1#80i*Y2DiIiou-8jB$'
    'cFvs*F0DL+T2cT<dB&BvnisTM_T-tc?Zs)4N%3hN*m5h+w5sda`Ca_B<#x|qlDi@rvu(LGMrn3Hi$V{gaddG*n$3>B'
    's1X<A7@25<#6@pjXSEShjQZSSy@;8M77UD|RYq*M@Nf<>Mp>*_zfMr4GDT4PqgY1rPAOPH6MVq2_}?Y3E3Bemk;#&#'
    'T&BllTb_a2Vbi`~ype;}5y5o91Fr)G%my42!%l86XM`vx3rXh&8*f?37Y>hixn<j1FmjcMZHbtf0w)?r){MwG0`u=e'
    'MzFn;CGtVc;UYtT3qF7hIw4qLTQD+0Tl*U|N=RO(1c{zN-wA}2AZ0V4Zw0atFK8yIibV_e#(_N@2mbQgNi$zQJUu-y'
    'qKP*TpS~JMBAP5FGjq9R&AwgC9!p~pR+=$$xn-MDCF|E*)M@63!zRm=o6jk3EE8Al6k!>c7F)75PRW)7??Ve<RGM+e'
    'j^lGZP@)NqZ^+E|1GR?|&CmVpshc&Ou|Z{-7g#Mx`f&^o_hkZ8-(!_bg0)RbAS215xE+{!Y6>g$Cb3Ntj}&VCz@QXC'
    'aUTXivN-J0H|&P?O~6$m(LD8w6%vVVx+^CVZP>zzXWeF9IUB0vh8kaNq?Q|+csU!Io}YmwF7@`dR8#y7?OX^IxL6Gt'
    'qan3t?|c3V#c`&=#++bhJe$V6-9L!KTFyjC>+0LA82%z*h%zipA*5!@%pr`<7`C{JEW%`+Gji5BLz4Io&hS~_wxsv<'
    'VLDjxvx1{_?9A!NV%@#*W>3ePfAtqKKKJ_RKbD<G^?|?Tm_L2#k;p=H?-AATMp9J^DS{jMjx(^f^`|>U+d9?W<aC4g'
    'OOs|_d~^itMB3F>7r|Oq3!8{HOv|9)mo=b=L(xh^;i^}&8WJB15Tqp>5GD_q$wO@!&X9J^WC!A!?4&_Mo@={aU`++b'
    'Cw?oArzU;Q|CX}MEB@w#Oe?@7zSyu}UEwJfHA!a_kUSsB#MJGoPc6+x&pve!lY(gk3VPeZ+uJ^mF$bsIvBhhDY3j8='
    'S40xYb599~b*hR!R@~V!8`qv~jYE!Ub8|Z}&y>VEjbG|zVWd3>hRM7qxfr1tHoMk+1r$3?xTPp69OJqZl3b=@Yz9-j'
    'w%6z|AxY^XBM~cD<3<&KQKk~sf*`@zD~6F8MT22-(HTa3&w`E6qA`pYMgyJIS<8W*bvbwKknibS_va)*`uySBH(Pqt'
    's$bTB`erDZnaFaeB2Jg&8e#TpCs-%t{-T4JLTMe@f<xWLuMHnd)dMAN+f!S8I&8!Q+nN%fKB9z|VwX6rv}AX=SyUy*'
    'VBCElQ9o^)!?Y1?zwTfqXDKV$#YNO^db1aJA4=&_#O*mwHIm``j|ayTHbQ^}uB574eNjgeY@h4U+u=bcmn1g5J@#&s'
    '&MiTH<Jf#Te7KvsY#COwV#+yRWiB;GzA<v>ts$S3#HF>AiuhUTeXK-;@4X$m_DZOjmU~k3<(g*IJ6}VUBsRa0T!QNY'
    'hK-Y&QGaMZyI;Fa)`ps>TQHpJGR{d$w1h!Q6haBWMc6E58YE-6L=C2%VlM_F!LVl%*`+H~<m4q^af`hm7cahY#3aJ%'
    'ETorn(n01IdyGoR1XHq3Fxl$_6Qz{NV@Su(!X09wBkTW6wiW*K+r4bpMvra&k^8e`a+)i&QWnXnIrT+1C)bzFg$~6C'
    'Ef4BS=`(3+3*;AHC|bSCTlKD`J-!VlQ*PQ;Xr;MR03c9ua=dsK_Q^+2cg3z^gnWd9r{f5`MBZkt;tU1tS4M^c!cdzt'
    ')C)`@T~ys4Bxm92-=>Yeh107>BATEMQh-w@DI_)RvXN0E7&+m>wcsEoFLY_6(ntxCOncHyeITU**?Cx)R(ZDB^Wn53'
    'WiRbc3cqW;c}-X+CrqOSClswhU*%9y-}{a;Uu{ehHKqEjkvZuLv~!!5lER4JEMQ&LXaoa}a|LLFJA+>$m&n1~ZvYCx'
    'K#zyyh6?lHMslg&V`eWKT}gYvEkT;m9NYp)sQ(RafymvnkX)Jt3ux?Oqtofd3YdWWBJI7YFHqN(wuZlKXFHfF(1H9v'
    '5@!19_1lG(YRqImg_Zn0R`Ro$r_Ja%?+T!Jp+2Z-VW#dZ$rmp`4i}qlV%)n*rkFnWHF@bQSRpSJ>i-?7cHx+CxZYvz'
    'jXI;#3U>E=u$rh>$eHGlCInK+J3HHF9WQQ-RP<@zIf!SoK0OTzgSeZf+D$5d01s%*Oxuz&s9`&ZYuq6h<MM?+$n33T'
    'smwRI!v?RBhYMm@4{g{mDLKk?(qpXCthZuR@)L7&a_SQMJgR)ww?2sZnLVa_<mORnmak%xRXM{cu3eKf5+8wWwBc`2'
    'Y>r`L1<G#z*oY(ClKfEux_vpnzYNQzhL2OtX8er_J_dJGB$476m}YIlAKoFM3UV0akHG7RSo>m1&&eIVSSm7y=?x8$'
    'H-aQ<b0~lhI&pxo!_qn&fR^$roSP7s)!$pU7N~E)ABk_kuik!m{pR`Y50sR^p4HkHu3M9dXl`6HK_sGli>B4ohgjRM'
    '&M*;oQIty0iI|?}c(K_XeD|4KtYJ#-A=qRhlh(EpOlL1!x+Nj1=uAhFb<423pdz!506|+9KGv?iq<$BqSyAT~!*f{N'
    '&i%?p)~GwwkUg$MT<OAk!}0(VbC0W0ZqL~&D*}i~9EnYdV7o+UG*~*_E$X)dFXvc{siOc#7Q<>`*mNp;K_s|{>0#D8'
    'CeVmXDQdY})N5L<vMNi+V9p6;sp4f@^%BIq3iZ8h%lOWm^>%pBXkw0sGI9xX_Nw8@#u6xWVFsGBHQ&{9>k-zAnLXO<'
    'o77x~l^KyeB>%UWeYj4p?09}X!WZl2E)XFP!~&NjqH}YaU|;KjL{g*)C5Id6l1?PfxeFqZq=FuorARDeFVZCs%CIa_'
    '5VbA%>X8niK0SThEGF&Y8GB7Z@g4<5arSfy>`GgZk?mlhl1$DE2Z2M!g49;0MdTn@&D&G!K}{uh7uzh0me)+kz{)?#'
    '5fwMJZm%F%_Vy9Di}uk*KV3LC+DD+}LUCHR`>ATMk*FH%OC{W!P4rvY!pU*(_UWA0qo0q;&^Ul<3Bn6;2ngzkNLHBy'
    ';!T?n0kKDpq2vXXh`T{&e?;U8T<+|732rWEFnZxCGBvlI;&A~+O^tcwCJ=T;O0Qq9$PBMQnJlUVVs2UEk8Z3fXCS=}'
    'ARWc_m&@|Y&?VXhA^&Jgnfz%7{cjs3&B2){rXQ{i{=G`2mlwB26*5SW{uG#k+`#PF6y_ixGLuKyitunab#npIN83Tb'
    '5|~7vDLDz@v&Mrtl2qsz%;6+GxVIO|KMxoEDDSS)9#5r|+u6P8qCia%{+aZSp1)m}^tD#lkK58Gv(jAD7o$i^*4%t+'
    'h@Ol3Oeo7T>ZY)pD@AhbLDFzVNPSoiWexVyt3KAy!an}OuI(dB*Yt%Wof_nHi0qJ^LRaXlOR4udopYprlz)srLT|Z$'
    'nmvL!Wo}236nBb>dK#oVYfhqxY?0KQQtz`MA4Rf>(d$F%z>^ci4CnQ{MU@aU-^Dq2;;vYxXx$MI9R^TE>_pxx)Hq0M'
    'kz_08U$D$-vVs>;t+Q8>O}N0FbO2>=Hbo_C36(zzD21=4PINqJQ75EkKfV{ewYpcE<?>9yK3nqKs}yOcUM%pttZ}9-'
    'P#70t)?#`WcRTbbYYRH-#2d55m~9h2E;Wl^UA8FFPVDPvMcM)GVKGQ2NWyTB&d^3D9gxIwNIGJQG)Twmq>~Hx8TIkv'
    'b@$Bq19e>ZpCozupO0^sg@yHjsDEttDH{uAmYTy!QQTSBE@e4wdw$UtQ^##<VdzQtsSA&N^aMAm)PHU-mKKI|wY2cu'
    '|06FgY(w#vTMN(m0!mQ!KgqzSk_7SRKlI?8q5{{3&jJ|;+0dL@(H&8o&Nazj7^3hV(HwJ3UYm2|dIqGMtd6S$9<^dd'
    'Bg|oD(iGE(Mogh_WF<<m`JfqZM2^DNv(V1KFUDknV_Fs!u6iqNdX?4xD*m;abGgcGn&X-WUK;DmT&35Q9<&(ou<}cr'
    '2A0okck6LtBg-9{Jvmi$ZYt#xOL=^IV!RW(aSl6A)(h-X^S+7?(EF+XzA@#j8(Jw@ng+90D%2IM5Jrt?EU!FcZo{qa'
    '{M^dMj>gwxtxhpcq&2)((jkgmqRukn3o|Zc;%7ylY6^EdPt?TW^Y=tN{`h{Y`L*rxCVbM$#wc?a+1i+ha2)1HQ+-5='
    'D;C!hBpa8_1h%_AjwH+2&MN2LM!(usN4gNKh7*f++}HQXX7vj4wE9<n={C@ce$_2FpNkvo-C7qD>~__s5dGNP==aTy'
    '*3ZR_pl(5rQ=NB9FG#K&+1qH0+18*V%Sb5{nx7x@fgfeptqLlh9r_Dp(M)Z;LN&5)WWxDYZ8p-YqA%~%!Ij8%*38OT'
    ';0-F6<DyI?0&`2DL~L`Gz9_;k?|U7Ly%KdFl8GCjDjkB>!*}v4%bXBUdoWFjVD%<U!(T0xi8m%EbQjhXZl=RA>@BF-'
    'd};NRJ?n}y#@b7rZn}1~%FOn{yexT9NTz-RLdH92COQ^``MFYnEy$TX6LV6CrUKf&%yOnOSGi0OlOVJ)<(spSXPP`D'
    'XhdU!u$po(O&cR}8r5WhF@vQM<#u+@&Mr^`h+jWUiu(1#-j-^11(1H!+DeV8=H|*wsmc-=IaC-!8F~GyEk+QoYm>+B'
    'N<&Rj!P?Dl=*m{RPv34-WoRw1&7vl<yAoE(Ui*j(SB1S%RY;>M=8NT(YNx7DvYM?bf19&TmB?q7<sneAvW%;o9@^lr'
    'WHeVEzee}<vV7(~=^kS!GX{lm0%sLNm4}*}S5h^`CFr#?km`BhsZ9<$MgMSj!8k@7F-6I-{ByC#=ULrt5sfjzF*mDa'
    'Hsd!5z{#d%dly+v8+vywwA`@YAKndeRudJ~pKB9PS<DnG)7YLpNN2gp;KlyfV3~Z>DK(mD-*sT>K1^t`%u%?1Tk4V_'
    '-FQ~d_Vd}{nG#wEy1o4Du`+GhJK}(?(=(bVmjBQ_P$G<Rt0Z&p!8A4|oocMKQZBf;DwH33WgRGz6m^IA9U-aTJ-q$!'
    '-NW0Br}CCco&Rc8P`G>SMAvgt2}L2~6jCfRjauXrb{a#p&L1(tOD-+M<mhrY+e^pGZqAyyE%UeMCm6((`smJRQkjLA'
    '^6s~K<}zfbGLi3XDU^#&Hihs7O(9?^$sMs;oz_I))0}N`WiEER31V`6{|9ZwSYBVY`Qmj;1}{^HItIyB^CE$8@dP$r'
    'xIP{H68y_!ke+{vNLRCnQz}8M+f7I5e9>{SN~?bu?_CIu%T=S_3ywl=u2|v?EtHA%&ZXMtKlU=qEtk@(iR`6`j-36K'
    'B`dAin6n+KuHSC|pfr!sV%J9qiN;Sm0?6za_UPNrC&UJg6wwBR(1_4;98BW*Gckw+_><(R52MH<_3c>q$xl6mWqB8x'
    '6`Qm_(gEj-y-p%tntB~10y*g<0+NI4AQ3AK+6EkUk`ALjy&LW}rxt&RM_S_B^QTs0xA7h?9Y5)cn#xK|%jRgxO)g{J'
    '6vM(zY3_|S2^Ma$7w&n-{uIhh&ihuSqujK4LzFpx>yG-};HI!I9%bA_w?_MQYqW2_wrE(C<{qM{EO%byCQGKAV!Q?1'
    '84VIQT~vbM!utxVU+TQ0#7s^bf&$G}k4&v3jYq7?BTk?gEOtq8G#0zWN{>N@{i3soJUlh!V!>)GatePHxtQxt8*5e*'
    's7D~9khUH=DmloIT(g%o`hZ}sa*$RtiL6;wi6iHm_cE(Y7sg<A1$cd{W*sFv2oBz8q9g7_K6nFin>^mXACK9qWLxED'
    'Jy4nk7!(rN!V_eWz`bfc3RH_%_~TG$$|(ppRl)@1G$|FBBgYHoNYXxtfF9;fXAY3G=7Tz{v~(|Ac$kNB?fej^^TU^9'
    ';q{mA9^OAbfBVB5PCUirpG-Uz$fzrkbqewLWB_-eF6Fw$JZ}2s8NX1^nI#SCY0ADyJsssK^?1l3t<>Yzv}n2#xkKha'
    '?DE`Jt~=zHgnJSx*ZI}9)n}{dBD|U8Q^dq5O!5J;2esf>Q|x)swt`}E$fs;9Av7YMO=lK`NVtUqM19ykkqtkxAq)3|'
    'MiSu?3S#!fjx6yB(CEX8P=#(RS8`)3vrAYeo%hoTkyg(`Y?pB{9vL6_qG#f7+(O(>OK%C4t=<~KI#v<ng?<VML)v*_'
    'enlXpme@DBmCW=DSj_UhwX3m+ReqgJ_ieM&SqK$!+Q}!jXnc}cW)x;1k`zAiT$UHK1(P!gVTSxjB;H@-AkHM6NUYcy'
    '!Z1X5+juqZ6z>_fMr!i#d*X}tdy#?a7qvKt|40Ucm4UpL`T(v$DmE?#55`XZ$%XQd^GjK-K)71NdJ7?dUHQkX{NssV'
    '>tTa9`$gMa(>c0C`NvQGIm%{ptTqOPe_U%2oXaU@^5d;I*5n*%6<JJvDoP8<5BLir83n9x;o~LcIEk44T-er&jKSkc'
    'w`}~9{Z)7uY0`ycW<BU42_!UZnXg2`R&>W1ToH`4n`w5~<+q-WJX|4GXx~fge7KuSO4~!4v#R&D)tG}*a*n2kP4b~{'
    'Go`6*eeIyV+2+;zk-J`3dTDGFV`U{EGR3iYd;Lvvb9D$}GB-<BiPLc9h;WPb+bs>aw*jXx<1a7#LBm`yE1fzt&5jyb'
    '1kOG~PR&muJ^}3grq?7(oY1<+=tL1DrO+S>FEw@sQGjFzF;-?d>1RfFk7B5A!<TPpp7Z?X@xynVV~TY@onsu~nB!l|'
    '9FyDHWXXFq9Wls3GS1Rn-=|pmWEj6>IB7Fpy}9;3FI(NZuG!<lZ!r60QX;iA_oF70+GiUK6D1R&m+x%dSVA^?l*j->'
    'XQR*raKOi&PgGcfZ*-mlEYLhuxW59*uYhw$Ko3`Sa?$WEl3R<>3NakMhI$@hgH8=>`|M-}BUSQ79^nn|c#mTJQF0Np'
    '2zOL?#Y)sssoNL>k*^IfZf7{D6~QrK8rGq1E;7m}v;8d50vf6ELyN0-7#9a@hFQ=#AxMjRNe&T(Br8la_n=S%aBGn;'
    'Nt4;F2i!KuvYA4&X^|F^v==X8iq0x{gA}5>AO(;NgyKaI8t;v~Mry(EN5Uq5e0am8Zp~Epr*~@VJzUb2q)<upE`dTN'
    'Vd~qQr&Ll?hE+z8%4NP{YHZ`yd}T2LD$VE%^=&b%GJ;)-?e;;U1cXo4K_c(fdRe;~W0{_0Nk?pez><6=-Ee-$--1*y'
    'yATARPh&9mwwNeoCs6o-_fV!iN-hdN6wVxh_D4i|@H#tqF0!7~V0C7IUgl8cQWYCOEHaIc3OYR`koyJ>r3OK4baz0O'
    '0{Ky(Jc@%Wn&Te1cJu`!i5{o6O=gkx`zuM<uD|RNz@Dv?M)FzIx78;$-JGaK8x&Fc+KDZz=rcsJ0R&c<YRr+jad^F}'
    '0NP6f1|E|9BcK$3a~947NJc;*6HN>|oT3uuCKoZf*oh}vjd-Fukr$mNFpXHz_Uvf%MkUAaVT>qlxQ*$8bndO!i_~Y~'
    'H)L7(Z$7?z{(dK&W?SliI_rd&B``4=mq(u_N9wY0IJ^&qK%ul_vw@{dX6&k7+maaD{%4_`3~QMzk^$DVIH3x8jN8{o'
    'M6%WB7-xP-9@GA+C-L;5qoJzK$UKRts+U9tP{LLpK!JI1VqLfSt)Xq!Tz<vvSr=U#99EZ}-8tkD6dvI%9;eO)IlU_9'
    'rf*%*rU!dFUmj97eBuLC>t;+Wy2?zGM_I#Dnc19h3TgPh5qCWzgZsSJG~{_f$tj9suNoPJ>nk5vovAW=w#Sm9-!Qts'
    'T+_1Ls1inio2*m|vsT%}Xxj@>ew;i%oK}8zA4|fF;*c3`RFW|oDHm)Z8suWZ2~@%m46358rio}AoD|CNY&i>325^h;'
    'h%*js6GlvQu1aJJ5NYN@U6jnVARtnMgx`{0%x@pQeSUiVcITONt{C{KG(%-*iwX@VO`E63FiK#l4K66E56iMCJor_F'
    'md!<GQ?VmD7s|Q?g6?p2hiR~^LX$XVAKf{2x}F^4U&=9ID$!_iLp)A_c+3$oKtwS>lKABXWFVdeO@`+57R~g^0)-4b'
    'w-v^ToupAg;9?-F&YWTrAt1WLsdb|aT=?E>)%w(@yQCs_^2ZQ}NCzzeW>NVdgw$hGmOqRVTUHps_JQp$wAMq9t=1Q|'
    'SsfT_L%(8#a1vJ^R#{)@4-)}7duX|ycobV1P+qPSdS(^HL7tG$$xZ2OGJ#L5_f(kx>`j*DMLTD4h1OjJ634JZN0UUE'
    '5qKIsemlz>IWZDBzDNjM7ZWinXUotB8ziYjk<5j+PqG(0a&H(kQon+)zNR*%@4ntyB;U%<K_f}eRuaipavaG@+oKki'
    'Rd+BoWzj8i=3rJ$ncw8hc4d+rONikjTRA2W29vB!eSt|JTxBckv`y@yY>7zv5~M*S#11Y*nM%kAs6{HVqONR`Lf1uH'
    '(88OmPQ*o;p!n}{ClN#CJt8;o7R#W9P%hmQRdNs*4@*njRbbEp#|&&pcUu6N6QVfzIYqG6s=Wu-=l<o^Lvy$^MQc9T'
    '#8>Nu#j$y(g)t>kcyS2RC$|flXGfaZS&t+k^?Z0^DAX<);jrlPwb^=L3jiZF@d`6b7?hBtxhE_ui5}SzrRBmOab^lu'
    '%4TLyM&kxSd=@jQ(uv#<xRKmoh7vEBK``VQ#E`_-T?CxT-(wVNFYw=fn2hq@et7@=yXV~nC!S7_KaEoI(slt*D5bb!'
    '=7PEa3#WuRz8Uk<cgfrO)TX7MoYG4fOW!4xbrsOrdY_bHBUuGx?@`L$csWLKPfA(WdiNzha&F==H)+k8lThLmiUAQS'
    'C*pq{kWk9aN`&$P@E5lw_=^deK>)>EnHk<xn<-8<>I{t!T2lsHKO9d(#*`s%%J_WY3NXPRbj@n&eM5F?X~9j?Bek{M'
    '8vIA0{7*sd3%N?v2MD*9b<;Lkay2^&+|Mjz-6amw0^j}1R~R?#7lWcC1<f2=){RyCZwkO9{=|y^ElDYIuF*HVf_yf&'
    '%yG9>Y%TPNXFE$5n+pg2i(|O4sCn<8fZ!RWBy6^rq!0l2Elp1CsU$s$O5uVt;yuow)BgYTJUQc^o}YGMarC$HGibib'
    '${0>$jJD|724&qgF6^ma%R(0=ttm*#mu>nA@M{7R_hJ93Dt6`$TkwfWGS%YNsg~4}Xt7J5aooSr#vlt)$ReuZ6lwP1'
    'P*e;8S$IP{`W64$o7Di{i)?TatPIo_?a;6y#7Ed>t3(5Sp`Mks!Wm8~@Io9yJ{LEKxfTwzvA4*D)HBwX#`*#=C5ab0'
    'BXK<{#{8nMXqb*RQST&Md(}#A33AZ80}#Y8ekz$6^^N%7ifalY&U7>##O4(cae7knSgm(K&s8FJEHa<9iHRsPwj+Fm'
    'B-`wWv4gY_E@3t;{b2_Y1n%NDhyZx?D`6AGDn!7I+Y;6n^8RQhz3QBF#b>(Pai{b6zahhszhM=u*!m#lCzFRWD|vW@'
    'JgiBwUijPxc(BK4ub&013WRzAi?c_4#M3&DAM=)Mkg3RH&h0AM*r!qsGCKGJ)~S>{{WkYxqe-7m{_w~jiKx8D;?Yc0'
    'UJi#+Y7`{#2k2&-FChZ)EL`Opk*v89nLtPmuu&4#0cfKTfz3B<{uy{REPyH-!x032d1ug{oX!EV<|kg2Ou{T~NK-Ch'
    'ndjRwgR<;0*9agB7W}g-09L^Nn!3B9g#ToRo>2a&0laJ>9f?{m3h{sQ!ZhNLO9g*`R&*8*b2peyVkahIGl}nMs29t6'
    '#S42Nf4T+BK5IgM+8Z;IqiKN9PnirLkx?MJNp|=%(7<}6+dXAP+lkyk2kXBg65+4D`}nkzN3My-PZw*sb*3JIMjp9A'
    '=eaDjT^Pb14(3c_K20yr<O9HcibmL{0vmm7GmWH?e!4GT(Fg4GL53P(U0dywCK3)XYgKbsTbhn8-8E0#gA-==L*x%S'
    's{2uH1N7?4N0|jAjXI_TlF$(Q!{)-4Ph_5;%aX%Pm6E~;ykimOebxq;GpCAxsY_G_4>C8b!SQ8rTTPfIGg(gsO0RWm'
    'L{P*Quf;|V=-puuH`YywY33y2FZSTY**!8*s|5)bG!boPU~iycBY-Q(;zf%jq0MDx-T&DM;A*gh(;2*Al~At@te7_#'
    'AV_};WPor*0k-=?u+#C?2pP%G$^z}k>PK*`!Af)<{@+OJ{NFx&;LY>a0`Nb*)8XJH&GTkt?rogwYF0~@LX^IVDt&z{'
    'FRxr3K`hx*6ILIvM21Vk(l>X#X?RT>iMUk4I$hFd-bLbob_LJA`D}8)B#uIzlLOsPgI$g+7p^Y490SJFeHd5FRc}!>'
    'qA*T3qEKMmn{wfYcS~%+dzb|at3f$8zYO`xc4dx{NxRNa?<v++>_w9VD>_-Ue?%O&awW-Q%%62EFH(mk&gz#6=122g'
    'DD2lHM0PcfWPyP7Jg$dIlAy%(O*tnEr7EO1##Rnp-@GO#DD~2|j{;)DB%yBDvQ5<$(%YIixwn&0Em16^*MaFtblDlO'
    'E><M7AthXPXs>2xv#uS^PCwEcAd925kZL44+x|N;81lRNxjyV{QPa7Yeh#*vie00$#XW>E*lrGq$V@fz91AIK(d@<)'
    '*0GRunQ5f@m9Jg#;8(&Rd(Hfz3cbiQ>~7x`$v7gclHFW1!mtgAMyfF-yFD#DD^*ELH8N%z(m3M4ebKno;_7Fw*`bQo'
    'Dg*oFgh78c2l&UVJKFhjVMN4b^oah36GOpHfK}$g9A}z=`iZyH5%c??nFjeapGa3S9%%^{spKSoA><M3Sp)ThRZxFS'
    'u3xlsy^uA`QogaE1oAB)--XH;$lutBqhH__{^J+qEISL$cT-uURuR7q<djxoY`vy!v@&6@J9@UoU|>FoTHRE1SLp%y'
    'LCWH?y>KYaSL@6N<_DfQ56lPd2&7?tJJPFMS+8>Ce1}BnNc%tinKa5D{=5%;G<2c8j<4Q5G*qvE%J#PSdn{rNp%L0E'
    '4<zTv5De1D5zXL!u|o~hd8Ga;$|F9n?eYS&;c>|Im#r;e?b<K*3y*|e)joM7q-Cld0=MDX)m4G=$ST;aHxuPmVeufg'
    'Y4S+hNr^S9IbP`IV7oKc2<yd?;KCIyni_%DC1fWde`#TQ;b3Yn983jQM|2b7l6QTTV4OyLUO{{(h#{To5{c8m)~ZVW'
    'W8PF$@}Dl*3d)0=P~>UnbcOSxLkm`HVh7NT1uSJzxo&TJ4z%H}!#{5nN;am65Bn4ICBynLbQ6W(J}6qK`jxeIk9gFy'
    '{x=ZY8L7|KM=`aj5Z~r{#n)xra@;K=mrt32_-Acmw(O?topq41r^YSYS-7H<NSuY(;itoVJGz((EcdogCOUln71^5d'
    'RZSlro>qRy<`7K3gdoCQg0O@jXiLK*LDbyXmoW1TphYQrESW#{PeP$<y+VR*trrl22x+wmPB%6iXuVkp!p%e@g=IDn'
    '`f%Gy5N0C?PZU+KderC14{_m#zFqUQ2{wjIpU;7gI4e`m6PNlqeJ)wlqgi#Ym54ZRO}qel!{t^u$a~>bZMzqtjP!iu'
    'Rxh$f-ElQKHN!xl7e=hmy<5e3=Wo|Dyei0x4S;ECt|NTBRONuE6-I?-lxkJU(Y!{k%v<SfW;|?8B+YRb7I&xV_|ALY'
    '7|u&)_{3z^ddRqWrUf%Q^4h+OC8r{G%QHGK`WxH0jNv@%pkz-}wldUvvAdKb{o*vR2k9?4;NEgOl&p6xiqRGlm5YhL'
    '0-6l5T!fOv-^n}Zy!rn_c%{PF`wtcMDX+M5W#@fbiFauQ2(3^vEk|f2N8hUCr>)7p*|^Ni!^KS79U-s8lJYVun6}iT'
    'jqJF-xL`7iTV@4)A09rLCBss}IzBLEmeakSFpDFD9d>nSgg#q-P)k~<#d$ZU&PnRwEj0n24fD|8flLbqy4=|A^fDgn'
    'tBnSSP+aDT%y|iWxEChWVhdxIftaT^n#lEzv&a?P<1q$xf_KWCKx2xc4sZoNNQl$DUX}0nO^P~2^tld=BBB(3PW5KI'
    'knddTcid(776b-CM|ZI#k33;{hq|C%P0F)!Uu_A^Q>HMRl#HoT{pLgDX#uooOyUsNLI@|8w<?A?bBp2#`(TPB@JsAP'
    'EwQ<RBvBEPGwfiASb841zU$=zx4{%n95^j{^i}jGNYR@hMK3fLy&zWff>=p+*oO|O|AB1W`onjRd(|t)8<_Mm`bl@`'
    '#}WD|8vVFFNqDX+rgQ3G=8%Z<Aurq$o$ft<=<g@>G`pQPxxG+NT9cZV%8jJPtkmNf_2j+kb%e_&^{nmodY1|H7}{?4'
    'VNy>b)D!2fVw<Ma*C&$KbiPT$(osrnimvq?91@R8&qtX=j=b-qOd`^11#BgV+%$T}R^q0hwen{V0fNFMd<H9`gjkye'
    '=31?!t6Z>_#Orf|LV_;;7t@~PFIuk&nKc)kKSYHwGKky_&R9(Zy>B3^lS#8U>a7DSj6050BldK2J6rYzh^dAPY@o3c'
    'h--$u5=r3jQQ}?p${?{7o4ggwEHTZfPqtyyJSe1wrA+IK1aie6MM^`<9I)}%`NsZ2RF4^jLwKRKL~UZLT)0ydz1UXD'
    'y@DDYX8+gslX?F2{XUmiAp_jYcqiZG9gn;Ni_exrpRE>SWN>JZLTRT4W;vmYuyaelB|u&WOj;pF@7veF(}vYW*qJry'
    'nK@5#OEt~ey_$B~Q4->Tq7siQ8u3t5`qN<lV4m}DJS<YCM~W|gr5+n}Z+di;xFQhXg|p~rZ&D-=usU}ns~eSqw2W@>'
    'M;6yKWb!#h3UM6>MGi^a(sg#8H7^MvTS5xqS2pQeZRhxa*V)5~X-&ESvXlwrXxtGmsYC4aBXt<@o%0kP^9@;fZWAy<'
    'TcS%hZ6Bl9yuL;XQlK}U_8g?=Nm84qGDtI>6`3b@UX@v?ygK&83TKr)nmMERo@KhcmAzk6xuf}jihZ6z9u*!krz=kw'
    'V*T|dc?f@~G7G>$STZ=I@EOTLAyycYEJdNKR_H%36FX5;GBBVY-CLiM=otM!lS#;be)sy@ovtde*cawW<t|?ZjjzJw'
    's}gZbWLv$|>KO}VML^1e7Go2MKr$DUWe;cc$yw0m`R!Jyvun0AJ-y<ZEH!&#yOY-50s^8Du$x98CZz{NH3B`Q8m3+_'
    'MFL=_O2FrqFi^_6U@RwV)jw&4!dtlpcGSB?;(?>MD)WxJ@H}<F=`MH0UU(Tfp7(&3D-HG$JTpcv$1O90`kF{O2jbWo'
    '6gCQj2@4l#48}?PM`d%d?h;$z5{Tu?f%jGA#7?IfOwoEH)^igX?2JUg3@s<U-!u}IW37ptt{j=(${S{y80>~$m2YZd'
    'C05@?s*<{=|MoK1@+#5ha*$1HB(P6ef<DqZ*e38leW5NAjEA!JoDHf;D%E(Wat&XShg@TYBd61l*N^ULpy{aommkP}'
    'uL`yGYgieoX+U1sNNTWohoWlSbDyF@&Sy$h!)90*>bQ#sJ(>E%x=Bx_tbHU$Yk8@s>XV(yEr83b656?yov0G}C@dg7'
    '9mX9CJ*8a=4Nj$}K0JJ|lUvv+cpTXWM-&Qik`rknE$+qUC^x9wG@1!X%BDtsbEuC$iZoLWH2bLJHwHACiHDJf$TId^'
    'axWVu1x|W{XUfq~5t+tiVO{een;fOX=|bZa!in5iJWW*9M&y87?5Al&0}A5=UUeCKBjDJS)Jj7>`D*iWo@<4rj`<X$'
    'l`Gj5-`+(U@hacgE`n1!ET(JfSbfZNF}BbBI&Fowf=#;Yc#hLj9JtDHg5ZT&`W#M{+fS8sDq<wr)vVG^MG&xJQ>)DG'
    'WiFP}S#FuX?CVzM;%-h_NI-}C&+@L5frRG(Ip`<@Y%g@$K0PEM?tGz=P&?8MZd=nxKfC8alc<ltugGxEZ=avOT}Ul%'
    'gFRQIX77?(CZy&?QY$xr5W*leXS%nrD37Q#lseQ5CmKViL66@ZY0cTKN7X#gVp@6aDDIISm7PthbCc5`HhXNoTZzr@'
    '#75i%>^kFf^r8-CgN50^;!r4nD9t7_KJ{m=#O5zLRLe3Td9F`tUSY?-2!x0Yf5D;vt(vm#*$NVKjmsj{36X%LnW8zU'
    '&6fJjnZ97G!a;($V9_k4ve8m9tgmsmDU$94Ws1)OOUlSZM^q*{ytt*2Xuy)L0n1k!uzXC^?WYC*vPtjnAHRy$pK-!Y'
    'mV&u4cXuB2)BL1^R$^-febBO=)@(Ps0HR>jVwsM-(vNCiQ1V>6>EqroL-y%zKFirmexzZd$v%>^5Yi8@83bgXXjJxb'
    'S!Ew5aF)8sZzG=z?pcpi@nEYXU1nmLniu@jUnXIF@%ZkWkMDjUoYjD#FA;hXXTb|NOV(5b>}}QS<z13}H`^*C=WyF{'
    '+s@M6a1PFjZ4Y`Z3TO4d*5cIcP4kmdrQ#KfG8rc7-dvc8)s#Q%gthM~b50#5qI+cQLRhrB1wrm@o&Rx?mTy9eNm_Yi'
    'V{Kbm*hp)z&$*#nW*;e4L-uik<^qjEjP%OIKt*o#7%mh<otfcPMr0o=$T%<sicuiLqEgya2n3CT_!Lu~9&Fhu9K@%X'
    'u-0~@8!`uRvuY$DQ4W~rn7vLwPG+`pAr>6`1DE=;b6h|X2>3oUCNofX5R&=FA7CjrdD>)vRCY63qbi|}qc|b=X*a?v'
    'xsPq@1%$K4KF~$@(wS{Ri%sGgw0d!pUpH5Q?%U}a_e6OqDRNJcW}T6Ka(A_5r<gYv;Sgmvfm2se^tH%Ak#%@6JB7$-'
    '*Xj*0s~07$UX--DGj&T1u4$5*HhlF&{ox*-HiNkOm+7|>Y4XeG_aA=o;espO3%JrDS7ySMh3;E3xfP$!sj4m=MY6P0'
    'fEdzZ^^>-ZYmqMX^l{yjQ={wpKk*{Bi~XU(UD7=p9ZcC3wkuJF-DcF!%&z6gOJ;YBhMhzS3Q_vG(~~52w<$i%Ejpg&'
    '4FTO7ibRr;8nw&JlP`!z@`=N#b|+BQ?D!asdVnWJK=589p2$zs9n{$35ssp^kLLwLj)_lVVY(w_O2{@M6<wOT46-TW'
    'OC1%TYkD*%YvAT8y{PqhBzZ?cR29zXa^>v^+1LXsiWzFwBv;y+*BCJ304&itcIFxx1(7yqwsY$fG7A?s&Z)to&+;pA'
    '$tsu&&hgUVHIh#A1b4zQK0{5C#g45ZJEPg5#T^Ysp&ut4&B^Ml(2vkbv)E8h`w8k`%YLG#gZ7R?M5YcAUlLck-#tEj'
    'yRcQd!KaXwe*sx}k*wx&(E2>v81vk~6O(r<Utu+}?Tm>noji?A4ZuY;GOVdxjW$is16A2#>^Bm(Q1|`Jld#gRTMS+&'
    'toqT`9@|j>x|7*8?HxARkg<-<HD_7}bhCoTIbboXL*|k4uR=Df%e*6OUBHw_C>rKPHU38Ap5Uaz5!Xu!`y8}Ut&BjD'
    'L17?4+n%R6gH;$v*rzi1N8l|~vx#HE1um=tUZ#eY3yUROi8@f#mc-LU<^?pV0dP@ADa(|e((VDS+&~g4{Y%=;0DFmH'
    '-?)HTPiQWsp1ss}J?KT+bCd$U*xocAd%UIBbu(`HD7TL&|Fmi8!8(k{I?y!+>n9nc)4Z=D2t71AD+v)2duz8;O7_=!'
    'Tsdc=aE$UDUY4{NzeMSk>bxUTQC}Xr9qE-xxL28^9u~iTJqhgBuiwA<_~E;S!*cf!emRMS7m!#GtCNwC800V~zKRDI'
    'Ve!mMXs{Y8P4s_zW?k7Ooy2<QV_9>Zg53s=0oIOMAX!&h+_{fXWFaxX4;%+F^<`Ff?sB+qp8Yh?Sd7@L_FXyW&=-(~'
    'T3H)vn0bLfW7*Sz)(fw#H*#6*@DmmJLCm_=O`Re`#4IFw#b``brfrW`rY#*`3^CXt^7`VShN4f(*zD9<nIQUTqt;m_'
    'vP_%n?6gd%(V4-;t7eQf?y4JO`-&S`3~;V4V&pImfxmKU7Yj>#W}?5F)M0w!jyK(SWn?FZr{Yd!!>1d%zshemCO~Hg'
    'X7D#FV`2?&P(*!TgCM3D9O0!!Ni#{2{B4mU(oIaK<`kpVNusdrB}fvED-&%|gpSA&tP%mBE9XHk9D-grgged`nL1y5'
    'NmkQ+`TX?!cCP@Q(d0|%D87J>A__c=SOCmTRWW?`I%g3kLPdRmrTSMxm!<kwu8h8q4XwyQqjB{#DQqy1=`|{3Aj25Q'
    '?c-lQkh)(|8)Tbp>&xc9mLAz+-dd^08fxF#?%GO3b5w+-Q?t$DH9`TYfrdE;Z%WOYm*;1es-R@I7YDphiQSbVByd>n'
    'D$={62qJowR+!NSikbxuL#GhQ2C1NVpidXdvigUz7mOl89#NM`rw+MF`oUQC3bv@6(!GbaGi<bEg;4@)cp;y_tzSk)'
    'CudOMSvPD}x?0^KMTJj-<t|`ICry3pw*e3&6L(83PWvbqylTYa6FZ&XPPSUlW%zcAm9P58b{do1j9~POY$66NYSuw0'
    '1*E(Rfb0!shcBfS_Cj5v2=VfTcbqaZb;|e^5!nCg{fDNof23?R#KR|BebLzIX>}O4=>-gxBwhU}1n&w&XH&bnhXRp`'
    '>W>KWY){c0swb$Q-WW}ir?S)eRlI<nj{o?C-KjpQHNL+gIgP)qtfrq@W2=#YwF1G+c}kTFAV-}GKq}bH(vy%}6<i%5'
    'm_U_jaB(r^0{WN>C}S=;@FQFq;ng{pBxWmfX}HwA2-t`zdbiyfk$IB3ZfG{!JH>8ilPW>0J!Re(vbY2em?I$Rcu08c'
    'mdV$*A_;_Jp6sp20Y~2bQKSGTsD+RM9Izt5EIHjkD>?BA1_b|RsUcvh)tixs|A9X`u*mmC^cNNHKRfuhqkQ?oa)&jj'
    '%f%nw5`U$KZ=b2R9}Fe_Ng2O?{`%?hAO7<2{*iJ<egS7>afQ(&jc&-FWeH%bA{CST9LJ&yRO`dugJ?0eX)ks0iayF>'
    'Cf;T@<}8-&S4$@l3(PB)nu(kLEC%s4p&5I)WBtE(-8w3N``0FuLCQh~Qvw-4l&Qe;9up=8!h(sx1JUzj3iASidS+U{'
    '1QSRFNga6Py;xLSc}^ebrV9Ro2F{IDqT)A5^HE3wMN;I=guwSnCbj)7t*4%Sh@02Az<NHZgZY3HD@1OwR}!fJj!j=O'
    '74VUUSyw7L5ro5$;iFbpO8nDcrd^`K1tHv`mIz3@C6Ec)^swE8?Z^d(xe|M+Up>bZLhxb(2I578GAIEIdu#_KL@wEb'
    '=_a_}9jE6>&fZ}W>OS$0#C_r)-#xtjW~-EeTZrUWPk()Qdd&-DlSz`wBsc<Ps6*_el8QPBk{|sVpBH=BV~g0qBNh9#'
    '6vUOkK?-7-C+wbr02$?VKL4GhAdA<rT<8&6|I;WXYGCdYN0x!+5m;{r@!Ta47-Ga{L81=?^%S%T4t6<A)JHLr+6x^('
    '9+;eahVzEk%?+LE(F9CRDoY@Wi>-Ss>-gSbkOTUo)F$hgi~#U)*?{;~gz+PG{HVn9Uc+zz{!9!Ihs5N=fbJOCSRKW!'
    '7ppzXz^Mk~PHLJViaTi$2%@;>9TLQFvHUq;++`KU0|);B<CZ^j1IBG)1n7XQtXfah#bb#6)Y{<>4@(ZQV}BH||Lx;H'
    'R8acx9peCa5eEQr0BPETB}?ugWj}3N2?c~%getLU3~=2dvFk3>ix$b@$1oV63so-(z>pSwcK=xfP>zju=R(x_Uv_f_'
    'pJR0rxPm4sqa}A0lcV&OBZL%x-UuSSbeQPKjEKxN57Lm?_mY8#%=%QrF$6DG+O5-NrG0UgD(q<^af-CGDR+umW<R*`'
    'tx{$$LBr&>(#W#ILhO-bP(HHcH(F?Il(wyNJRqMff8RZp*O=SSE#teL1ER6@%<KoTxa+{T#{B?eFLwh_vYo=-hJivJ'
    'i~WTIkBcaKKu9+HnR0OTwvHNqudnm^(H)nbyqFn$Lz)QRe0aULydkY%-u}tjLvSwuaJr?`(l$2%aF-3ZDIKOkyqOSg'
    '9XPtB)UVs+a`}`%{w(OsanPx@g0lCz!<}wICVPYYe_E?M^!Bz<qj^Nud<CpQ$5m&Avy4_b{A?hIRBawXuN1PQGDfgM'
    'MSRUA=tb<)o>s10WEMmryb8vw2(OaKIKpd`iXlikMh92FAHkgZa8X0oAY?&Uz*g(mAhtG<b`on<!(5YXi-N7q8IVa>'
    'G19GBS7M4PELhx_F%5!i1gSKG(XL<=<FFVgMCEP{P-Pumt>CIQ;ME5eUZe0~ut+L>m^;1QLPz$$`i{;bKEK;gxw#K4'
    'vxovNuiK+lXjWH$W-^25Oic2)ez$<eIz5HvV8XiB4Xz^Wc=N@D)n4Wt!9#Q=BZ%QJ3qg2}J;b}j=M)G&hXtSg-0S8R'
    'BWgDnAhZQm!&+vpk9Nc}%@ZZ;xe2Q2kGQc65rcRQKE-KPvQJV&PoH)0Jp8(q2B4_c7}zP`{0vTAP!#9QH8^Vu5I8=m'
    'QZE20sGXDj;4}a|<ntdz{Io(T8RkAM_O}3Z2odNCi@t1A9s+1Sex6b)a7HXc&+*e(cEu_nw-gI%gqrFpk9?gu+@@1^'
    '^4||<{2o~2xow$mi`vee4Zq!9I>#=vklzd-Z9^JnTYH00nxtUd&AAt+qp6qLBQ6u7Wrs!Wr6Ls5vG6ZRvE$2k&mSIy'
    'D7ghmF8*{pu1|4M7Hv*AKDKU1U>xR>O`E+gxM{K<6^TO|e2FhBclg{Vwh0WUJ188<J^=rpR_~|@<^jVUl7mq182EXi'
    'q6@r0Z5Mfotf0HXPOk@^!);#HP6!_bMg3WiJP+~2TM;>rp?MiO`v~htIj`p*1(g%5fq<x)CAxtrE3}Go!b;a2618j6'
    'lKO*E<havzx&4Yw2LFD3KeDI#ze!m5oZE~#-CmkNu#C5o*iXda7#3L%pad@>TD%Z3x<pj?8c@Pb8d!6MeCg{4@_HZ9'
    '+xz%RhnWBSgxCN6?tvj|Gbk%R1G3r$S?R9HM0VUaF`{Bjb$q)AxOzjEebpS%uZt#W5dyXi#%&d@_3O%&Gor&tH@3%W'
    'VC;b))JXAOq-zMq+Ra9ht}v#dt}SH6J=tO0f>oURvNPOuZ8z~;Vw}jD$@bW<;2QKcP$W(kGT7x{F7yGx>u?u^7p_X-'
    'w<6rdDD=4ihyv!L94H3i=b;im3WrNB`9_31h*B{Y3%piGJXzE{s33`v)3kyD$6;@{J?tlAY^kqim*Yd*`lE$|WnY3~'
    'YIX&ODf50Fn!#@C9h_V5w)x+IeKqxL?VtTLA*8bUa>c$H)<UW;tEk$vn0sVf=35JK{D45~xggVD*_bq$(a7V3KY@4m'
    '@srNb{{H(3pud0o{=-KGp?6ETF9J|l0Msb}3NZvP0_dS(IU8{{{WvvvTL4^QD=xhxJatDK>c!o-vl4h9=V2Z2UoOX('
    'v0J)8GY~3~>nxoDW?4cyN93(Cnn}q!EW3F`EE6mv5Xyp;vg}bbv|I`Bl7@^p7vyHGBwrK_y%;gg1}Es*uIDjhm^82t'
    'sSXUY$JUg;${5xrMm<NkX_LP%V448dJ-^p8j~g~6DWIR0yhX<^v4`eSe3~WD^mL&HI}P`tZ<*KpNLNgJ{J;h_$MUhC'
    '2z~xlegX6u2yHw|jvdp4zNLQ^*40P%&@Z<CNiRe{?^Z+8d=LHLXU)yaw7u!!?pY?Kt~b}nw*uJ5i)rAG7vsPmF9x?{'
    '029wHtmR)I+-F<*5WWhxl)}{01hwChMPQq~_6z6&Y3Tw&SLVqcW}iW<#Np_84s5a!%XHxuJrBS}bvd!u&26SF=hz?-'
    '!Rr>Ha5@#x4p=<uQBxQMupQ{-ZzTjao-@!ZcM#Z+*avkJ68LE>p7*c8Bfi5@A4SAlX8zugcKw@*TD$PpyPpN|0ztfW'
    'hJ!#}xRumb-AIrJq-XDa(ZjuPsk`#Qy8JS{Yqf%KHJ;9kk+fy+|31P!aCG&{o2#kQ9|>L`FTm@~)!30NGG~HVjJ=GC'
    'UUFVU3TO5r^12GVKs3K~;c9l+U2Ggh088>|Mq><fQ9rY6=QKiCFhX%{#HYuIoQz+sWW-uE9_!JLr_z3!kQtt_;tYpT'
    '(aT8=&=bEz?UTQpT=OsJ#n9ok&k6i}{&DY$`}8wmUs14c4jokJEA2XJ7WT7L7;V<E&tIpyf1|nQ1@^+<2kbfB_{HhQ'
    'FBsA!RlyNJRd9&YIt~kx`JRU3qMFV^s6tX|83~+WN#g(l2h3_>!hmo#hrum_4?k6${16-0Ai&3*05rV4>=X6r*h8aH'
    'to4$a(g1;Y6w&u@H7o_&^`*gHRnh|7M;AKO^y|M8H@e4ne|>!V+W<^bgR2QJtrd}!0ohiWK;LiMM)FjEDgQOj3WsUd'
    '-&bHYu)^zNTDT{sRdXLcl>SnvxT{cDn``Dm_JDDN6sios5J7LIJyFYff)s9qnJw)YL>snZzH<on|0*MeblC?^xI?JB'
    'ylKF3s@AUGKITA)AbJP|xM(ehD_d6x{yxCaxtY)ZOv0Ckr`Laeez#Ywg8f+_Ccg+`AU8)VMM^S57@M4mFv0vCAk5!O'
    '43khvv4cTIkrbPqaD{GtlW#lUg6J*XgQ;D1ck|_<L@Ta(^nMuwS4y-#h&VFq{7l2(QM+P!_JPyhy=1xK1@08L+#D;+'
    'ZLcP4(Lp}av+Z#1HuX$O7v}D?yjSbP9Anx)Y6xgjBYZhy@22HWB#0JtG~+k#CtCdG_1pI!9+~bez|Vpf<wa=WVwMx0'
    'bLZU&7VZKp;J*kg!rviS+$VV+RCv^5?d4?52NDAxKc`;Vt2{OFS&sr8p3^S6D7*Kl&6G?`{WQKXdPSglO@f{bWFDxD'
    '+kQBaZfB$2nY#36y|l9|?vrxYAqD<A?C7x&=l^f-40hYdVKDqgfuxZ{>ADSy9+DJD)8ihTjW-RpwgEdyU%$3vNt8rt'
    '6eHM~L(jt41Dl^nQRGi!(X_4NO+r4Y{yaAtOdRWSk_H1xhJ4;bRqhQRa#$He*WN%MRM54TJWP&b_l04ieF5gTF9gJ4'
    'Ag=oZ<<uCy#5vWn6-j^7IwMi9wQ*7uZ_4X;4eTJ5blk5R%_H7qBrdX+vvO5(^K_Cg->+4fRul8af}wl3sK*f)la7Q{'
    'C=)%o0jk8x#Odush!B1os+z;3a@68?v!Y{jz*Xzl4|wM1`eD!0Yq>$V57{7O-v+^)GX$DXEn8cJnP!UsG~rX*nQRd{'
    'oHGW?cx_R4!v~hdg;xyA@>roqvP=XBK0;T%MF5#l)ibGxQ1WMSQmZcp<)nIt(b>IOxoTRX_R(Jhb#HE>s&CyJ6L8+2'
    'O-xySWAI*=KW3A_Nf|rX<`tP$9s2;TuD(H%<~N)BDy3=shin3>YZI{h_m@nh;QO`#m}ncYGu#H)@$`{RLx^*lG@Zaz'
    'Ych*3@-QL6sck7$5!t*jz_V#&6=B3E`Un>XraDSh<PXL^!pd2iq#{~1paduld1Gs1<qgpXl#^Kit@xXA+sq+a-9a?2'
    '_q{^WYgdb3+hrxbX4Qu=J&Z7|j|zNr0x=HpmcBuBHkkDPjQ!>Oh&GLaw?N-OwF8(qUxsKTh@P>&361p0Dm4(%gGwjO'
    '0GFSL(QO@L7>`D-lCdpWKVW66_8`ZuKyqlT>BgFAtXZa)ETM|)Q*Tke|Mulz<^OKBrCgTH&*^vkJQ3Z2ENbWH{jgAU'
    'h5nF&@spubz)p0hXwqT*^m5blI$+f&nmVQG-brJy1UQKup`w`LP!2muXz7_)c~E_qO;i3@XIJM8t;$AG(!NfTNBAD>'
    '$jpGXjR%1(t+0-HEa8faD=*PF)ytRrGTCljFQ}#mRM`P4eP}+2uZ(jFQ%zOy^W)U83e_o>Q)xyUtb<DOwub{4H%E4}'
    '#PISM?2^3c>NTvwql!q{l&_bX14?YOsv*$k$fI=PO>n%uy-%^`d4xfr|A5347Xf~IOqhOKF77wm$AVOly`<V6Qq?G_'
    'z>qp1@yQ0MdLmMX`H||lQO1!hEfi1ITO|tZ%1&bxS0r7hL?nrqr*tQ66w)WwqJmb1c`T)+J`x(0D7INhYdwk$%0&>Z'
    'N1-(z2~_jZq2uhDRoEd}tG_ls$^u@{z1%_%w?hZFw5-(tsr;qEt(}NlIXiA6e~nO55(?h|Kd1RvlFX?j^`**R8aA12'
    'QyWg1vbLFub-v`-n|kY;cnB<!!eUpxC8Rk|W#9qLR1#>M^~)b@I(*=T&w=l41J@R`lLFVieL>YMUlzMv8C?5b^j#17'
    'x&wVWaivANwC2%w6S?fSAaGvj5Aj}!qf}h*koxMJ8+|12Aq~+-Zn4%pNvW()&LEK9alXPgBmm!#0I{@=Qn`jk|5hMW'
    'Q9`ZI=spdEN+K)*e(M6h{>TaD+Y;HhPVM>`Uo}5Hua}iy&lTanum4+beytPIz6WVDiu8#?(w*xLrYEXSQ}a78Thnm8'
    '7M=fSJjusg)+W|+qa>l^l~fMtszK?h<wr?K9hKh#!>b}gJ|%;ul-Ot-mrd_RG+*L3E~m!8mbk#|61nWl#dfuOUOYS('
    'Xgk?P`|yF|Y(pIK^M1D9S|LW*_7nMQ<>tpW;6jO)MyUHjLaM03G>E!Ugaj7IhQ@3Uriv2b?s2B%T8A&SW3F^Xf~u&b'
    'UqF=-S$7f(L6WSJgKS*$9N;>xlqD_}yG0qb+s)o`AD8R*axQx~cjt4iTu)p+8Rzpml0#-d?{<Hx;r-6Vid+jSAjH@C'
    'Z1f_Hm97rS5h~9@C5f>aXESwJ<!8P+J90{vxLoTKn$G%Z|5t9;mBNQJBP6Om63>pNPpY+JBu<nZQ)+%BHsm(~8sI4x'
    '*Wq)h4`mN<m=5Zk8TqK&)ZD;bP&u7iHtJ6_?3@~B`6WK<<i@g2G80Ec3Fn)qAC*9u8#$TEp%13vY?$mgOiIX!s-Fit'
    'KbRahow7h;^=>4{wWtP2;WD%qWAe*a#2D0WO)^2$YMsHvVTnIOdVxGI1rjc0`ur0$8~t2vH)S`0^CKkbK9cmgB>4-k'
    'dQO7w&t>ZgC8zO}QPM)`6OGNHs1<3ZWC4VWLyL(lkn>#0QMA<BQ+PS%4seCfHJWyIz1jU!Td^ClV$)~E=4^j(Y=9o~'
    '2V$y*x%mZG!QO1c+#~>RZkjUGXmQle?)eOxS7YXgD_O2yQ7QM+>;C_&CO!FK#2{^-LE5toQl-|6hCxnLY=(w9&Bh=b'
    'QHU4pc+Fr`ipV{A#Seb+LGq28+$$xnz_>#>-Mi&_z1;2gKUijQdc@+O&*I=*i-V*S-iV0B<Wd52F*x4{UwtFH8Z3uO'
    'OnN<PRrqrMD@q`KeOw%@YO{WqQMo>&a@|I?fAOQ}b+W3CbCytlYTJWVHFAU=-|H7kK?L5_mh<;-yu}nf'
)
