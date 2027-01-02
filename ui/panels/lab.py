"""Lab panel: bench calculators, graphs, calibration, safety lookups and timers.

Calculators that also suit the bench are taken from the calculator panel's own catalogue, so the two
never drift apart. Maths lives in engines/lab_engine.py, files in engines/table_import.py.
"""
import threading
import tkinter as tk
import urllib.parse
import webbrowser
from pathlib import Path
from tkinter import filedialog, ttk

from engines import calc_engine as ce
from engines import lab_engine as lab
from engines import safety
from engines import table_import as ti
from ui.panels.chem_calculators import BAD, BAD_BG, BG, CALCULATORS, CONC, OK, VOL, ChemCalculatorsPanel, F, Form, g
from ui.panels.widgets import Debounce, Segmented
from ui.theme import (CARD, EDGE, ERROR, INK, LINK, MUTED, NOTE, PURPLE, SUCCESS, UI_FONT, WARN, WHITE, apply_theme,
                      canvas_image, font)
from ui.widgets.importer import Importer
from ui.widgets.plot import COLOURS, Plot
from ui.widgets.timers import TimerBoard, TimerView


# ---------- plain calculators ----------
def volume(litres):
    return f"{g(litres * 1000)} mL" if litres >= 1e-3 else f"{g(litres * 1e6)} µL"


def sig_figs(v):
    r = lab.sig_fig_arithmetic(v["expression"])
    how = "every number was exact" if r.figures is None else f"{r.figures} significant figure{'s' if r.figures > 1 else ''}"
    return "\n".join([f"{r.text}   ({how})", f"Before rounding: {r.unrounded}", *r.steps])


def count_figures(v):
    text = v["number"].strip()
    found = lab.round_figures(text, int(v["figures"]) if v["figures"] is not None and v["figures"] % 1 == 0 else
                              v["figures"] if v["figures"] is not None else ce.sig_figs(text))
    lines = [f"{text} has {ce.sig_figs(text)} significant figure{'s' if ce.sig_figs(text) > 1 else ''}"]
    if v["figures"] is not None:
        lines.append(f"Rounded to {v['figures']:g}: {found}")
    if "." not in text and "e" not in text.lower() and text.rstrip("0") != text:
        lines.append("The zeros at the end aren't counted. If they were measured, write it like 1.500e3.")
    return "\n".join(lines)


def from_bottle(v):
    mm = lab.molar_mass_of(v["mm"])
    stock = lab.concentrated_molarity(v["percent"], v["density"], mm)
    lines = [f"The bottle is {g(stock)} M"]
    if v["c"] is not None and v["v"] is not None:
        need = lab.volume_from_stock(stock, v["c"], v["v"])
        lines.append(f"Take {volume(need)} and make up to {volume(v['v'])}")
        lines.append("With acids, add the acid slowly to most of the water, never water to acid.")
    return "\n".join(lines)


def several(v):
    lines = []
    for target in lab.numbers(v["targets"]):
        need = lab.volume_from_stock(v["c1"], target * CONC[v["targets_unit"]][0], v["v2"])
        lines.append(f"{g(target)} {v['targets_unit']}: {volume(need)} stock + {volume(v['v2'] - need)} diluent")
    return "\n".join(lines)


def economy(v):
    return f"Atom economy: {g(lab.atom_economy(v['eq'], v['product']))} %"


def waste(v):
    e = lab.e_factor(sum(lab.numbers(v["inputs"])), v["product"])
    return f"E-factor: {g(e)}\n{g(e)} g of waste for each gram of product"


LEVEL = F("level", "Confidence", "choice", choices=["95 %", "90 %", "99 %"])
DATA = F("data", "Values", "text")
SPREAD = "12.6, 11.9, 13.0, 12.7, 12.5"


def level(v):
    return float(v["level"].split()[0]) / 100


def replicates(v):
    s = lab.summarize(lab.numbers(v["data"]), level(v))
    rsd = f"{g(s.rsd)} %" if s.rsd is not None else "not defined for a mean of 0"
    return (f"Mean: {g(s.mean)}\nStandard deviation: {g(s.sd)}\nRSD: {rsd}\n"
            f"Standard error: {g(s.sem)}\n{v['level']} confidence: {lab.plus_minus(s.mean, s.half_width)}   (n = {s.n})")


def outlier(test, symbol):
    def solve(v):
        r = test(lab.numbers(v["data"]), level(v))
        verdict = (f"{g(r.suspect)} can be rejected at {v['level']} confidence" if r.outlier
                   else f"Keep {g(r.suspect)}: there is no good reason to reject it at {v['level']} confidence")
        return f"{verdict}\nSuspect value: {g(r.suspect)}\n{symbol} = {g(r.statistic)}, critical {symbol} = {g(r.critical)}"
    return solve


def t_test(run):
    def solve(v):
        r = run(v)
        sure = r.p < 1 - level(v)
        return (f"{'Significant' if sure else 'No significant'} difference at {v['level']} confidence\n"
                f"p = {r.p:.3g}\nt = {g(r.t)}, degrees of freedom = {g(r.df)}\nDifference: {g(r.difference)}")
    return solve


def reuse(group, *names):
    return {name: CALCULATORS[group][name] for name in names}


TWO = [F("data", "Set A", "text"), F("other", "Set B", "text"), LEVEL]
PAIR = {"data": "10.1, 9.8, 10.3, 10.0", "other": "10.6, 10.2, 10.9, 10.4"}
CATALOG = {
    "Convert": {
        "Unit converter": [Form("Units", "the same amount in every unit", [F("value", "Value")],
                                lambda v: f"{g(v['value'])} g = {g(v['value'] * 1000)} mg", {"value": "1"})],
        "Concentration converter": [Form("Concentration", "c(mass) = c(molar) × M", [F("value", "Molarity, M"), F("mm", "Molar mass, g/mol")],
                                         lambda v: f"{g(v['value'] * v['mm'])} g/L", {"value": "1", "mm": "58.44"})],
        "Error propagation": [Form("Propagation", "u² = Σ (∂f ÷ ∂x × u(x))²", [F("value", "Value"), F("u", "Uncertainty")],
                                   lambda v: lab.plus_minus(v["value"], v["u"]), {"value": "2.5", "u": "0.1"})],
        "Significant figures": [
            Form("Arithmetic", "adding keeps decimal places, multiplying keeps figures",
                 [F("expression", "Calculation (2! is exact)", "text")], sig_figs, {"expression": "(25.68 - 24.1) / 3.000"}),
            Form("Count and round", "leading zeros never count",
                 [F("number", "Number", "text"), F("figures", "Round to (optional)", optional=True)], count_figures,
                 {"number": "0.0045678", "figures": "3"})],
    },
    "Solutions": {
        **reuse("Solutions", "Solution prep", "Dilution", "Serial dilution"),
        "Several dilutions": [Form("From one stock", "V1 = C2·V2 ÷ C1", [
            F("c1", "Stock concentration", units=CONC), F("targets", "Concentrations wanted", "text", units=["mM", "M"]),
            F("v2", "Final volume of each", units=VOL)], several,
            {"c1": "1", "targets": "10, 20, 50, 100", "v2": ("10", "mL")})],
        "Concentrated reagent": [Form("From the bottle", "c = 10 × % × density ÷ M", [
            F("percent", "Strength, % w/w"), F("density", "Density, g/mL"), F("mm", "Molar mass or formula", "text"),
            F("c", "Concentration wanted (optional)", units=CONC, optional=True),
            F("v", "Volume wanted (optional)", units=VOL, optional=True)], from_bottle,
            {"percent": "37", "density": "1.19", "mm": "HCl", "c": "1", "v": ("500", "mL")})],
        **reuse("Solutions", "Molarity and molality", "Buffer prep"),
        **reuse("Light and lab", "Beer-Lambert"),
    },
    "Synthesis": {
        "Reagent table": [Form("Table", "equivalents = mmol ÷ mmol of the limiting reagent", [F("m", "Mass, mg"), F("mm", "Molar mass, g/mol")],
                               lambda v: f"{g(v['m'] / v['mm'])} mmol", {"m": "100", "mm": "122.12"})],
        **reuse("Stoichiometry", "Molar mass and moles", "Limiting reagent and yield"),
        "Atom economy": [Form("Atom economy", "% = product mass ÷ total reactant mass × 100",
                              [F("eq", "Reaction", "eq"), F("product", "Product wanted", "text")], economy,
                              {"eq": ("C2H5Br + NaOH", "C2H5OH + NaBr"), "product": "C2H5OH"})],
        "E-factor": [Form("E-factor", "E = waste ÷ product", [
            F("inputs", "Everything used, g (list)", "text"), F("product", "Product, g")], waste,
            {"inputs": "5.0, 7.2, 40", "product": "6.1"})],
        **reuse("Light and lab", "Retention factor"),
    },
    "Statistics": {
        "Replicates": [Form("Mean and spread", "mean ± t × s ÷ √n", [DATA, LEVEL], replicates, {"data": SPREAD})],
        "Outliers": [
            Form("Q-test (3–10 values)", "Q = gap ÷ range", [DATA, LEVEL], outlier(lab.q_test, "Q"),
                 {"data": "0.403, 0.410, 0.401, 0.380"}),
            Form("Grubbs' test", "G = |suspect − mean| ÷ s", [DATA, LEVEL], outlier(lab.grubbs_test, "G"),
                 {"data": "5.0, 5.1, 4.9, 5.0, 5.2, 9.0"})],
        "t-test": [
            Form("Two sets", "t = (mean A − mean B) ÷ standard error", TWO,
                 t_test(lambda v: lab.t_test_welch(lab.numbers(v["data"]), lab.numbers(v["other"]))), PAIR),
            Form("Paired", "t = mean difference ÷ standard error", TWO,
                 t_test(lambda v: lab.t_test_paired(lab.numbers(v["data"]), lab.numbers(v["other"]))), PAIR),
            Form("Known value", "t = (mean − known) ÷ standard error", [DATA, F("known", "Known value"), LEVEL],
                 t_test(lambda v: lab.t_test_known(lab.numbers(v["data"]), v["known"])), {"data": SPREAD, "known": "12"})],
    },
}


# ---------- small pieces ----------
def entry(parent, width=10, text="", **options):
    box = tk.Entry(parent, width=width, font=UI_FONT, relief=tk.FLAT, bd=4, bg=WHITE, fg=INK, highlightthickness=1,
                   highlightbackground=EDGE, highlightcolor=PURPLE, **options)
    box.insert(0, text)
    return box


def label(parent, text="", fg=MUTED, size=9, *styles, **options):
    return tk.Label(parent, text=text, bg=parent.cget("bg"), fg=fg, font=font(size, *styles), anchor="w",
                    justify=tk.LEFT, **options)


def wrap(widget):
    """Keep a label's lines as wide as the label is."""
    widget.bind("<Configure>", lambda e: widget.config(wraplength=max(160, e.width - 24)), add="+")
    return widget


def number(box, what, optional=False):
    """The value typed in a box, marking the box if it is wrong."""
    text = box.get().strip()
    try:
        value = None if optional and not text else float(text)
        if value is not None and not abs(value) < float("inf"):
            raise ValueError
    except ValueError:
        box.config(bg=BAD_BG if text else WHITE, highlightbackground=BAD if text else OK)
        raise ValueError(f"{what} {'is not a number' if text else 'is missing'}.") from None
    box.config(bg=WHITE, highlightbackground=OK)
    return value


def table(parent, columns, height=3):
    """A Treeview with striped rows. columns: [(name, width)]."""
    tree = ttk.Treeview(parent, show="headings", height=height, columns=[c for c, _ in columns])
    for name, width in columns:
        tree.heading(name, text=name)
        tree.column(name, width=width, minwidth=40, anchor="w" if name == columns[0][0] else "center")
    tree.tag_configure("odd", background=CARD)
    return tree


def fill_table(tree, rows):
    tree.delete(*tree.get_children())
    for n, row in enumerate(rows):
        tree.insert("", tk.END, values=row, tags=("odd",) if n % 2 else ())
    tree.config(height=max(1, len(rows)))


def read_only(text, content):
    text.config(state=tk.NORMAL)
    text.delete("1.0", tk.END)
    text.insert("1.0", content)
    text.config(state=tk.DISABLED)


class Page(tk.Frame):
    """A view that scrolls. Put widgets in .body."""

    def __init__(self, parent):
        super().__init__(parent, bg=BG)
        apply_theme(self)
        view = tk.Canvas(self, bg=BG, highlightthickness=0, width=50, height=50)
        bar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=view.yview)
        view.config(yscrollcommand=bar.set)
        bar.pack(side=tk.RIGHT, fill=tk.Y)
        view.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.body = tk.Frame(view, bg=BG, padx=14, pady=8)
        self.body.columnconfigure(0, weight=1)
        window = view.create_window(0, 0, window=self.body, anchor="nw")
        view.bind("<Configure>", lambda e: view.itemconfig(window, width=e.width))
        self.body.bind("<Configure>", lambda _e: view.config(scrollregion=view.bbox("all")))

        def wheel(e):
            if self.body.winfo_height() > view.winfo_height():
                view.yview_scroll(-1 if e.num == 4 or e.delta > 0 else 1, "units")

        for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.bind("<Enter>", lambda _e, s=event: self.bind_all(s, wheel), add="+")
        # hand the wheel back to the panel, so the calculators still scroll afterwards
        self.bind("<Leave>", lambda _e: self.master.event_generate("<Enter>"), add="+")


# ---------- cards shown in place of the plain boxes ----------
class UnitCard(tk.Frame):
    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.columnconfigure(0, weight=1)
        self.quantity = Segmented(self, list(lab.UNITS), self.new_quantity, columns=5)
        self.quantity.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, 8))
        self.value = entry(self, 14, "1")
        self.value.grid(row=1, column=0, sticky="ew")
        self.unit = ttk.Combobox(self, state="readonly", width=10)
        self.unit.grid(row=1, column=1, padx=(6, 0), sticky="ns")
        self.unit.bind("<<ComboboxSelected>>", lambda _e: self.show())
        self.value.bind("<KeyRelease>", lambda _e: self.show())
        self.message = label(self, fg=ERROR, size=10)
        self.message.grid(row=2, column=0, columnspan=2, sticky="ew", pady=(4, 0))
        self.results = tk.Frame(self, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=8)
        self.results.grid(row=3, column=0, columnspan=2, sticky="ew", pady=(4, 0))
        self.results.columnconfigure(0, weight=1)
        self.new_quantity()

    def new_quantity(self):
        units = list(lab.UNITS[self.quantity.get()])
        self.unit.config(values=units)
        self.unit.current(0)
        for child in self.results.winfo_children():
            child.destroy()
        self.shown = {}
        for row, unit in enumerate(units):
            self.shown[unit] = label(self.results, fg=INK, size=11)
            self.shown[unit].grid(row=row, column=0, sticky="e", pady=1)
            label(self.results, unit, size=10, width=9).grid(row=row, column=1, sticky="w", padx=(10, 0))
        self.show()

    def show(self):
        try:
            found = lab.convert(self.quantity.get(), number(self.value, "The value"), self.unit.get())
            self.message.config(text="")
        except ValueError as exc:
            self.message.config(text=str(exc) if self.value.get().strip() else "")
            found = {}
        for unit, shown in self.shown.items():
            shown.config(text=f"{found[unit]:.8g}" if unit in found else "")


class ConcentrationCard(tk.Frame):
    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.panel = panel
        self.columnconfigure(1, weight=1)
        label(self, "Concentration", INK, 10).grid(row=0, column=0, sticky="w")
        self.value = entry(self, 12, "1")
        self.value.grid(row=0, column=1, sticky="ew", padx=8, pady=2)
        self.unit = ttk.Combobox(self, values=[*lab.MOLAR, *lab.BY_MASS], state="readonly", width=12)
        self.unit.current(0)
        self.unit.grid(row=0, column=2, sticky="ew")
        label(self, "Molar mass or formula", INK, 10).grid(row=1, column=0, sticky="w")
        self.mass = entry(self, 12, "NaCl")
        self.mass.grid(row=1, column=1, sticky="ew", padx=8, pady=2)
        self.draw = ttk.Button(self, text="Use my drawing", command=self.from_drawing, takefocus=False)
        if panel.source is not None:
            self.draw.grid(row=1, column=2, sticky="ew")
        self.message = wrap(label(self, size=10))
        self.message.grid(row=2, column=0, columnspan=3, sticky="ew", pady=4)
        self.results = tk.Frame(self, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=8)
        self.results.grid(row=3, column=0, columnspan=3, sticky="ew")
        self.results.columnconfigure((0, 2), weight=1, uniform="side")
        self.shown = {}
        for column, units in ((0, lab.MOLAR), (2, lab.BY_MASS)):
            for row, unit in enumerate(units):
                self.shown[unit] = label(self.results, fg=INK, size=11)
                self.shown[unit].grid(row=row, column=column, sticky="e", pady=1)
                label(self.results, unit, size=10).grid(row=row, column=column + 1, sticky="w", padx=(8, 0))
        wrap(label(self, "ppm and ppb are mg/L and µg/L, which holds for dilute solutions in water.")).grid(
            row=4, column=0, columnspan=3, sticky="ew", pady=(6, 0))
        for box in (self.value, self.mass):
            box.bind("<KeyRelease>", lambda _e: self.show())
        self.unit.bind("<<ComboboxSelected>>", lambda _e: self.show())
        self.show()

    def from_drawing(self):
        smiles = self.panel.drawn()
        if not smiles:
            self.message.config(text="Click one molecule in the 2D drawing first.", fg=ERROR)
            return
        self.mass.delete(0, tk.END)
        self.mass.insert(0, f"{ce.molar_mass(smiles=smiles):.3f}")
        self.show()

    def show(self):
        found, text, colour = {}, "", MUTED
        try:
            value = number(self.value, "The concentration")
            mass = lab.molar_mass_of(self.mass.get()) if self.mass.get().strip() else None
            found = lab.convert_concentration(value, self.unit.get(), mass)
            text = f"Molar mass {mass:.3f} g/mol" if mass else "Give a molar mass to go between molar and mass units."
        except Exception as exc:  # half-typed formulas included
            text, colour = str(exc) or "Check the formula.", ERROR if self.value.get().strip() else MUTED
        self.message.config(text=text, fg=colour)
        for unit, shown in self.shown.items():
            shown.config(text=f"{found[unit]:.6g}" if unit in found else "–")


class UncertaintyCard(tk.Frame):
    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.columnconfigure(0, weight=1)
        label(self, "Formula", INK, 10).grid(row=0, column=0, sticky="w")
        self.formula = entry(self, 30, "m/(M*V)")
        self.formula.grid(row=1, column=0, sticky="ew")
        self.help = wrap(label(self, "Any names you like, with + − * / ^ ( ) and sqrt, ln, log, exp. Each value's error is "
                                     "taken to be independent of the others."))
        self.help.grid(row=2, column=0, sticky="ew", pady=4)
        self.inputs = tk.Frame(self, bg=BG)
        self.inputs.grid(row=3, column=0, sticky="ew")
        self.inputs.columnconfigure((1, 3), weight=1)
        self.answer = wrap(tk.Label(self, bg=CARD, fg=PURPLE, font=font(13, "bold"), anchor="w", padx=12, pady=10,
                                    highlightthickness=1, highlightbackground=EDGE, justify=tk.LEFT))
        self.answer.grid(row=4, column=0, sticky="ew", pady=(8, 4))
        self.shares = tk.Frame(self, bg=BG)
        self.shares.grid(row=5, column=0, sticky="ew")
        self.boxes, self.names = {}, None
        self.kept = {"m": ("0.5844", "0.0001"), "M": ("58.44", "0.01"), "V": ("0.1000", "0.0001")}
        self.formula.bind("<KeyRelease>", lambda _e: self.rebuild())
        self.rebuild()

    def rebuild(self):
        """One row for each name in the formula. Typed values stay with their name."""
        try:
            names = lab.variables(self.formula.get())
        except ValueError as exc:
            self.answer.config(text=str(exc), fg=ERROR if self.formula.get().strip() else MUTED, font=UI_FONT)
            return
        if names != self.names:
            self.names = names
            self.kept.update({k: (a.get(), b.get()) for k, (a, b) in self.boxes.items()})
            for child in self.inputs.winfo_children():
                child.destroy()
            self.boxes = {}
            for row, name in enumerate(names):
                label(self.inputs, name, INK, 11, "bold", width=6).grid(row=row, column=0, sticky="w")
                value, error = self.kept.get(name, ("", ""))
                pair = entry(self.inputs, 12, value), entry(self.inputs, 9, error)
                pair[0].grid(row=row, column=1, sticky="ew", pady=2)
                label(self.inputs, "±", INK, 12).grid(row=row, column=2, padx=8)
                pair[1].grid(row=row, column=3, sticky="ew")
                for box in pair:
                    box.bind("<KeyRelease>", lambda _e: self.show())
                self.boxes[name] = pair
        self.show()

    def show(self):
        for child in self.shares.winfo_children():
            child.destroy()
        try:
            values = {name: (number(a, name), number(b, f"The ± for {name}", optional=True) or 0.0)
                      for name, (a, b) in self.boxes.items()}
            r = lab.propagate(self.formula.get(), values)
        except ValueError as exc:
            self.answer.config(text=str(exc), fg=MUTED if "missing" in str(exc) else ERROR, font=UI_FONT)
            return
        text = lab.plus_minus(r.value, r.uncertainty)
        if r.uncertainty:
            text += f"\n(unrounded {r.value:.6g} ± {r.uncertainty:.3g}" + (
                f", {100 * r.uncertainty / abs(r.value):.3g} %)" if r.value else ")")
        self.answer.config(text=text, fg=PURPLE, font=font(12, "bold"))
        if not r.uncertainty:
            return
        self.shares.columnconfigure(1, weight=1)
        label(self.shares, "Where the uncertainty comes from").grid(row=0, column=0, columnspan=3, sticky="w")
        for row, (name, share) in enumerate(sorted(r.shares.items(), key=lambda p: -p[1]), 1):
            label(self.shares, name, INK, 10, width=6).grid(row=row, column=0, sticky="w")
            track = tk.Frame(self.shares, bg=CARD, height=8)
            track.grid(row=row, column=1, sticky="ew", padx=6, pady=3)
            tk.Frame(track, bg=PURPLE).place(x=0, y=0, relheight=1, relwidth=share / 100)
            label(self.shares, f"{share:.0f} %", INK, 9, width=5).grid(row=row, column=2, sticky="e")


class ReagentCard(tk.Frame):
    UNITS = ("mg", "g", "mmol", "mol", "mL", "µL", "equiv")
    START = (("Salicylic acid", "C7H6O3", "1", "2.0", "g", ""), ("Acetic anhydride", "C4H6O3", "1", "5.0", "mL", "1.082"))

    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.columnconfigure(0, weight=1)
        self.live = Debounce(self, self.show, 200)
        wrap(label(self, "Give each reagent's amount any way you like. “equiv” means equivalents of the first reagent, and a "
                         "volume needs the density.")).grid(row=0, column=0, sticky="ew")
        self.form = tk.Frame(self, bg=BG)
        self.form.grid(row=1, column=0, sticky="ew", pady=6)
        self.form.columnconfigure((0, 1), weight=1)
        for column, text in enumerate(("Reagent", "Formula or M", "Coeff.", "Amount", "", "g/mL")):
            label(self.form, text).grid(row=0, column=column, sticky="w", padx=(0, 4))
        self.rows, self.count = [], 0
        for values in self.START:
            self.add(values)
        buttons = tk.Frame(self, bg=BG)
        buttons.grid(row=2, column=0, sticky="ew")
        ttk.Button(buttons, text="+ Reagent", style="Small.TButton", command=self.add, takefocus=False).pack(side=tk.LEFT)
        ttk.Button(buttons, text="Copy table", style="Small.TButton", command=self.copy, takefocus=False).pack(side=tk.RIGHT)
        self.out = table(self, [("Reagent", 104), ("mmol", 52), ("equiv", 48), ("mg", 56), ("mL", 48), ("", 58)], 2)
        self.out.grid(row=3, column=0, sticky="ew", pady=8)
        product = tk.Frame(self, bg=BG)
        product.grid(row=4, column=0, sticky="ew")
        product.columnconfigure(0, weight=1)
        for column, text in enumerate(("Product: formula or M", "Coeff.", "Obtained, mg (optional)")):
            label(product, text).grid(row=0, column=column, sticky="w", padx=(0, 4))
        self.product, self.coefficient, self.actual = entry(product, 14, "C9H8O4"), entry(product, 5, "1"), entry(product, 12)
        for column, box in enumerate((self.product, self.coefficient, self.actual)):
            box.grid(row=1, column=column, sticky="ew", padx=(0, 4))
            box.bind("<KeyRelease>", self.live)
        self.answer = wrap(tk.Label(self, bg=CARD, fg=PURPLE, font=font(12, "bold"), anchor="w", justify=tk.LEFT,
                                    padx=12, pady=8, highlightthickness=1, highlightbackground=EDGE))
        self.answer.grid(row=5, column=0, sticky="ew", pady=8)
        self.show()

    def add(self, values=("", "", "1", "1", "equiv", "")):
        self.count += 1
        at = self.count
        boxes = [entry(self.form, w, t) for w, t in zip((9, 9, 3, 6), values)]
        unit = ttk.Combobox(self.form, values=self.UNITS, state="readonly", width=5)
        unit.set(values[4])
        unit.bind("<<ComboboxSelected>>", self.live)
        density = entry(self.form, 5, values[5])
        for column, box in enumerate((*boxes, unit, density)):
            box.grid(row=at, column=column, sticky="ew", padx=(0, 4), pady=1)
            if box is not unit:
                box.bind("<KeyRelease>", self.live)
        remove = ttk.Button(self.form, text="✕", width=2, style="Small.TButton", takefocus=False)
        remove.grid(row=at, column=6)
        row = (*boxes, unit, density, remove)
        remove.config(command=lambda: self.drop(row))
        self.rows.append(row)
        self.live()

    def drop(self, row):
        if len(self.rows) > 1:
            self.rows.remove(row)
            for widget in row:
                widget.destroy()
            self.show()

    def show(self):
        try:
            reagents = []
            for n, (name, mass, coefficient, amount, unit, density, _x) in enumerate(self.rows, 1):
                called = name.get().strip() or mass.get().strip() or f"Reagent {n}"
                if not mass.get().strip():
                    raise ValueError(f"{called}: type its formula or molar mass.")
                reagents.append(lab.Reagent(called, self.mass(mass, called), number(amount, f"{called}: the amount"), unit.get(),
                                            number(coefficient, f"{called}: the coefficient"),
                                            number(density, f"{called}: the density", optional=True)))
            rows = lab.reagent_table(reagents)
            fill_table(self.out, [(r.name, f"{r.mmol:.4g}", f"{r.equiv:.3g}", f"{r.mg:.4g}",
                                   "" if r.ml is None else f"{r.ml:.4g}", "limiting" if r.limiting else "") for r in rows])
            if not self.product.get().strip():
                self.answer.config(text="Type the product to get the theoretical yield.", fg=MUTED, font=UI_FONT)
                return
            best = lab.theoretical_mg(rows, reagents, self.mass(self.product, "Product"),
                                      number(self.coefficient, "The product's coefficient"))
            text = f"Theoretical yield: {best:.4g} mg"
            actual = number(self.actual, "The mass obtained", optional=True)
            if actual is not None:
                percent = ce.percent_yield(actual, best)
                text += f"\nYield: {percent:.3g} %" + ("   (over 100 %: wet or impure, or a wrong entry?)" if percent > 100 else "")
            self.answer.config(text=text, fg=PURPLE, font=font(12, "bold"))
        except ValueError as exc:
            fill_table(self.out, [])
            self.answer.config(text=str(exc), fg=MUTED if "missing" in str(exc) or "type its" in str(exc) else ERROR, font=UI_FONT)

    @staticmethod
    def mass(box, called):
        try:
            return lab.molar_mass_of(box.get())
        except Exception as exc:
            raise ValueError(f"{called}: {exc}") from None

    def copy(self):
        lines = ["\t".join(map(str, self.out["columns"]))]
        lines += ["\t".join(map(str, self.out.item(i)["values"])) for i in self.out.get_children()]
        self.clipboard_clear()
        self.clipboard_append("\n".join(lines))


# ---------- importing, shared by the graph and the calibration ----------
def open_file(panel, done):
    path = filedialog.askopenfilename(title="Open data", filetypes=[
        ("Data files", "*.csv *.tsv *.txt *.dat *.asc *.xlsx *.xlsm"), ("All files", "*.*")])
    return import_file(panel, path, done) if path else None


def import_file(panel, path, done, retry=True):
    """Raises ValueError or OSError with a readable message if the file can't be used."""
    try:
        return Importer(panel.winfo_toplevel(), lambda s, d, m: ti.read_file(path, s, d, m), Path(path).name, done)
    except ti.NeedsOpenpyxl as exc:
        install = getattr(panel.source, "install_package", None)
        if retry and install and install("openpyxl", exc):
            return import_file(panel, path, done, retry=False)
        raise ValueError(f"{exc} You can also save the sheet as a CSV file and open that.") from None


def paste_table(panel, done):
    try:
        text = panel.clipboard_get()
    except tk.TclError:
        text = ""
    if not text.strip():
        raise ValueError("Copy some cells first (for example in Excel), then press Paste.")
    return Importer(panel.winfo_toplevel(), lambda _s, d, m: ti.read_text(text, d, m), "Pasted data", done)


class GraphView(tk.Frame):
    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG, padx=14, pady=8)
        apply_theme(self)
        self.panel, self.data = panel, None
        self.log_x, self.log_y = tk.BooleanVar(self), tk.BooleanVar(self)
        self.peaks, self.area = tk.BooleanVar(self), tk.BooleanVar(self)
        top = tk.Frame(self, bg=BG)
        top.pack(fill=tk.X)
        ttk.Button(top, text="Open file…", width=10, style="Primary.TButton", command=lambda: self.bring(open_file),
                   takefocus=False).pack(side=tk.LEFT)
        ttk.Button(top, text="Paste", width=5, command=lambda: self.bring(paste_table), takefocus=False).pack(side=tk.LEFT, padx=6)
        ttk.Button(top, text="Save picture", width=12, command=self.export, takefocus=False).pack(side=tk.RIGHT)
        looks = tk.Frame(self, bg=BG)
        looks.pack(fill=tk.X, pady=(8, 0))
        looks.columnconfigure((0, 1, 2), weight=1, uniform="look")
        self.series = self.box(looks, 0, "Series", [])
        self.style = self.box(looks, 1, "Show as", ["Points", "Line", "Both"])
        self.fit = self.box(looks, 2, "Fit", ["None", *lab.FITS])
        checks = tk.Frame(self, bg=CARD, padx=6, pady=2)
        checks.pack(fill=tk.X, pady=6)
        for text, var in (("Log x", self.log_x), ("Log y", self.log_y), ("Peaks", self.peaks), ("Area", self.area)):
            ttk.Checkbutton(checks, text=text, variable=var, command=self.redraw, takefocus=False).pack(side=tk.LEFT, padx=(0, 10))
        label(checks, "Drag to zoom, double-click to reset").pack(side=tk.RIGHT)
        self.info = tk.Text(self, height=6, width=20, wrap=tk.WORD, font=UI_FONT, bg=CARD, fg=INK, relief=tk.FLAT, padx=12,
                            pady=8, highlightthickness=1, highlightbackground=EDGE, highlightcolor=EDGE)
        self.info.pack(side=tk.BOTTOM, fill=tk.X, pady=(6, 0))
        self.info.bind("<Button-1>", lambda _e: self.info.focus_set())  # so text can be copied
        self.plot = Plot(self, 200, on_view=lambda: self.after_idle(self.analyse) if self.data else None)
        self.plot.empty_text = ("Open a CSV, text or Excel file, or copy cells from a spreadsheet and press Paste.\n\n"
                                "You choose where the numbers start, so files with extra lines on top are fine.")
        self.plot.pack(fill=tk.BOTH, expand=True)
        self.say("No data yet.")

    def box(self, parent, column, text, values):
        space = (0, 6) if column < 2 else 0
        label(parent, text).grid(row=0, column=column, sticky="w")
        box = ttk.Combobox(parent, values=values, state="readonly", width=6)
        if values:
            box.current(0)
        box.grid(row=1, column=column, sticky="ew", padx=space)
        box.bind("<<ComboboxSelected>>", lambda _e: (box.selection_clear(), self.redraw()))
        return box

    def say(self, text, bad=False):
        self.info.config(fg=ERROR if bad else INK)
        read_only(self.info, text)

    def bring(self, how):
        try:
            return how(self.panel, self.use)
        except (ValueError, OSError) as exc:
            self.say(f"⚠ {exc}", bad=True)

    def use(self, data):
        """Show an engines.table_import.DataSet."""
        self.data = data
        names = [s.name for s in data.series]
        names = [f"{n} ({i})" if names.count(n) > 1 else n for i, n in enumerate(names, 1)]
        self.series.config(values=names)
        self.series.current(0)
        self.style.set("Line" if max(len(s.x) for s in data.series) > 60 else "Points")
        self.fit.set("None")
        for var in (self.log_x, self.log_y, self.peaks, self.area):
            var.set(False)
        self.plot.style, self.plot.log_x, self.plot.log_y = self.style.get(), False, False
        self.plot.set_data(data.series, data.x_name, names[0] if len(names) == 1 else "")

    def redraw(self):
        if not self.data:
            return
        logs = self.log_x.get(), self.log_y.get()
        if logs != (self.plot.log_x, self.plot.log_y):  # the old zoom means nothing on the new axes
            self.plot.log_x, self.plot.log_y = logs
            self.plot.view = None
        self.plot.style = self.style.get()
        self.analyse()

    def analyse(self):
        """Fit, peaks and area for the chosen series, using only what is in view from left to right."""
        if not self.data or not self.winfo_exists():
            return
        index = max(0, self.series.current())
        s, plot = self.data.series[index], self.plot
        low, high = plot.x_range()
        pairs = [(x, y) for x, y in zip(s.x, s.y) if low <= x <= high]
        xs, ys = [p[0] for p in pairs], [p[1] for p in pairs]
        part = f" ({len(pairs):,} in view)" if len(pairs) != len(s.x) else ""
        lines = [f"{s.name}: {len(s.x):,} points{part}"]
        plot.curves, plot.marks, plot.shade = [], [], None
        if self.fit.get() != "None":
            try:
                found = lab.fit_curve(self.fit.get(), xs, ys)
                plot.curves = [(found, COLOURS[index % len(COLOURS)] if plot.style == "Points" else INK)]
                lines.append(f"{found.kind} fit: {found.equation}    R² = {found.r2:.5f}")
            except ValueError as exc:
                lines.append(f"{self.fit.get()} fit: {exc}")
        if self.peaks.get():
            try:
                found = lab.find_peaks(xs, ys)
                biggest = sorted(sorted(found, key=lambda p: -p.prominence)[:12], key=lambda p: p.x)
                plot.marks = [(p.x, p.y, f"{p.x:.5g}") for p in biggest]
                lines.append(f"{len(found)} peak{'' if len(found) == 1 else 's'} over 5 % of the height" + (
                    ", the 12 largest shown:" if len(found) > 12 else ":" if found else "."))
                lines += [f"   x = {p.x:.6g}, y = {p.y:.5g}, width at half height {p.width:.4g}" for p in biggest]
            except ValueError as exc:
                lines.append(f"Peaks: {exc}")
        if self.area.get():
            try:
                lines.append(f"Area in view: {lab.area_under(xs, ys, low, high):.6g} above a straight baseline, "
                             f"{lab.area_under(xs, ys, low, high, baseline=False):.6g} down to zero")
                plot.shade = (min(xs), max(xs))
            except ValueError as exc:
                lines.append(f"Area: {exc}")
        if self.data.skipped:
            lines.append(f"{self.data.skipped:,} cell(s) that weren't numbers were skipped.")
        plot.draw()
        self.say("\n".join(lines))

    def export(self):
        if not self.data:
            self.say("⚠ Open some data first.", bad=True)
            return
        self.panel.save_plot(self.plot, self.say)


class CalibrationView(Page):
    EXAMPLE = "0, 2.1\n2, 5.0\n4, 9.0\n6, 12.6\n8, 17.3\n10, 21.0\n12, 24.7"

    def __init__(self, parent, panel):
        super().__init__(parent)
        self.panel, self.line, self.units = panel, None, ""
        self.live = Debounce(self, self.show, 250)
        body = self.body
        top = tk.Frame(body, bg=BG)
        top.grid(row=0, column=0, sticky="ew")
        ttk.Button(top, text="Open file…", width=10, style="Primary.TButton", command=lambda: self.bring(open_file),
                   takefocus=False).pack(side=tk.LEFT)
        ttk.Button(top, text="Paste", width=5, command=lambda: self.bring(paste_table), takefocus=False).pack(side=tk.LEFT, padx=6)
        ttk.Button(top, text="Example", width=7, command=self.example, takefocus=False).pack(side=tk.LEFT)
        ttk.Button(top, text="Save picture", width=12, command=self.export, takefocus=False).pack(side=tk.RIGHT)
        boxes = tk.Frame(body, bg=BG)
        boxes.grid(row=1, column=0, sticky="ew", pady=(8, 0))
        boxes.columnconfigure((0, 1), weight=1, uniform="half")
        label(boxes, "Standards: concentration, signal").grid(row=0, column=0, sticky="w")
        label(boxes, "Unknowns: one sample per line").grid(row=0, column=1, sticky="w", padx=(8, 0))
        look = dict(height=7, width=10, font=UI_FONT, relief=tk.FLAT, bg=WHITE, fg=INK, padx=8, pady=6, highlightthickness=1,
                    highlightbackground=EDGE, highlightcolor=PURPLE, undo=True)
        self.standards, self.unknowns = tk.Text(boxes, **look), tk.Text(boxes, **look)
        self.standards.grid(row=1, column=0, sticky="ew")
        self.unknowns.grid(row=1, column=1, sticky="ew", padx=(8, 0))
        wrap(label(body, "Put replicate signals on the same line: 2, 5.0, 5.1. An unknown can have a name: River: 13.5, 13.7")).grid(
            row=2, column=0, sticky="ew", pady=(2, 6))
        extra = tk.Frame(body, bg=BG)
        extra.grid(row=3, column=0, sticky="ew")
        extra.columnconfigure((0, 1, 2), weight=1)
        for column, text in enumerate(("Concentration unit", "Blank signals (optional)", "Dilution factor", "Confidence")):
            label(extra, text).grid(row=0, column=column, sticky="w", padx=(0, 6))
        self.unit, self.blanks, self.dilution = entry(extra, 9, "µM"), entry(extra, 14), entry(extra, 7, "1")
        for column, box in enumerate((self.unit, self.blanks, self.dilution)):
            box.grid(row=1, column=column, sticky="ew", padx=(0, 6))
            box.bind("<KeyRelease>", self.live)
        self.level = ttk.Combobox(extra, values=["90 %", "95 %", "99 %"], state="readonly", width=6)
        self.level.set("95 %")
        self.level.grid(row=1, column=3, sticky="ns")
        self.level.bind("<<ComboboxSelected>>", self.live)
        for box in (self.standards, self.unknowns):
            box.bind("<KeyRelease>", self.live)
        self.answer = wrap(tk.Label(body, bg=CARD, fg=INK, font=UI_FONT, anchor="w", justify=tk.LEFT, padx=12, pady=8,
                                    highlightthickness=1, highlightbackground=EDGE))
        self.answer.grid(row=4, column=0, sticky="ew", pady=8)
        self.results = table(body, [("Sample", 90), ("Concentration", 100), ("±", 50), ("Note", 130)], 1)
        self.results.grid(row=5, column=0, sticky="ew")
        self.plot, self.residuals = Plot(body, 270), Plot(body, 150)
        self.plot.grid(row=6, column=0, sticky="ew", pady=(8, 0))
        self.residuals.grid(row=7, column=0, sticky="ew", pady=(6, 0))
        self.plot.empty_text, self.residuals.empty_text = "Type or import at least 3 standards.", ""
        wrap(label(body, "LOD = 3.3 s ÷ slope and LOQ = 10 s ÷ slope, where s is the spread of the blanks if you give at least two, "
                         "or otherwise the scatter about the line. A bend in the residuals means a straight line is the wrong shape.")).grid(
            row=8, column=0, sticky="ew", pady=6)
        self.show()

    def bring(self, how):
        try:
            return how(self.panel, self.use)
        except (ValueError, OSError) as exc:
            self.answer.config(text=f"⚠ {exc}", fg=ERROR)

    def use(self, data):
        """Imported columns: X is concentration, and every Y column is a replicate signal."""
        points = sorted({x for s in data.series for x in s.x})
        lines = []
        for x in points:
            signals = [y for s in data.series for a, y in zip(s.x, s.y) if a == x]
            lines.append(", ".join(f"{v:.10g}" for v in (x, *signals)))
        self.put(self.standards, "\n".join(lines))
        self.show()

    @staticmethod
    def put(box, text):
        box.delete("1.0", tk.END)
        box.insert("1.0", text)

    def example(self):
        self.put(self.standards, self.EXAMPLE)
        self.put(self.unknowns, "Sample A: 13.5\nSample B: 2.9, 3.1, 3.0")
        self.show()

    def show(self):
        self.live.cancel()
        unit = self.unit.get().strip()
        fill_table(self.results, [])
        self.results.grid_remove()
        self.line = None
        try:
            xs, ys = [], []
            for n, text in enumerate(self.standards.get("1.0", "end-1c").splitlines(), 1):
                values = lab.numbers(text)
                if not values:
                    continue
                if len(values) < 2:
                    raise ValueError(f"Standard line {n} needs a concentration and a signal.")
                xs += [values[0]] * (len(values) - 1)
                ys += values[1:]
            if not xs:
                raise ValueError("")
            self.line = line = lab.calibrate(xs, ys)
            blanks = lab.numbers(self.blanks.get())
            spread = lab.summarize(blanks).sd if len(blanks) > 1 else None
            sure = float(self.level.get().split()[0]) / 100
            dilution = number(self.dilution, "The dilution factor")
            rows, points = [], []
            for n, text in enumerate(self.unknowns.get("1.0", "end-1c").splitlines(), 1):
                name, sep, rest = text.rpartition(":")
                signals = lab.numbers(rest)
                if not signals:
                    continue
                r = lab.read_unknown(line, signals, dilution, sure)
                note = "" if r.in_range else "outside the standards"
                if r.measured < line.lod(spread):
                    note = "below the detection limit"
                rows.append((name.strip() if sep else f"Unknown {n}", f"{r.concentration:.4g} {unit}".strip(),
                             f"{r.half_width:.2g}", note))
                points.append((r.measured, sum(signals) / len(signals)))
        except ValueError as exc:
            self.answer.config(text=f"⚠ {exc}" if str(exc) else "Type or import at least 3 standards.",
                               fg=ERROR if str(exc) else MUTED)
            if self.line is None:
                self.plot.set_data([])
                self.residuals.set_data([])
                return
            rows, points, spread = [], [], None
        else:
            self.answer.config(fg=INK, text=(
                f"signal = ({lab.plus_minus(line.slope, line.se_slope)}) × c + ({lab.plus_minus(line.intercept, line.se_intercept)})"
                f"\nR² = {line.r2:.5f}    n = {line.n}    scatter about the line = {line.s_yx:.3g}"
                f"\nLOD = {line.lod(spread):.3g} {unit}    LOQ = {line.loq(spread):.3g} {unit}".rstrip()))
        line = self.line
        if rows:
            fill_table(self.results, rows)
            self.results.grid()
        series = [ti.Series("Standards", xs, ys)]
        if points:
            series.append(ti.Series("Unknowns", [p[0] for p in points], [p[1] for p in points]))
        self.plot.set_data(series, f"Concentration ({unit})" if unit else "Concentration", "Signal")
        self.plot.curves = [(lambda x: line.slope * x + line.intercept, COLOURS[0])]
        self.plot.draw()
        self.residuals.set_data([ti.Series("Residual", xs, list(line.residuals))], "", "Residual (signal − line)")
        self.residuals.curves = [(lambda x: 0 * x, MUTED)]
        self.residuals.draw()

    def export(self):
        if self.line:
            self.panel.save_plot(self.plot, lambda text, bad=False: self.answer.config(text=text, fg=ERROR if bad else INK))


class SafetyView(Page):
    def __init__(self, parent, panel):
        super().__init__(parent)
        self.panel, self.job, self.asked, self.found = panel, None, 0, None
        body = self.body
        row = tk.Frame(body, bg=BG)
        row.grid(row=0, column=0, sticky="ew")
        row.columnconfigure(0, weight=1)
        self.query = entry(row, 20)
        self.query.grid(row=0, column=0, sticky="ew")
        self.query.bind("<Return>", lambda _e: self.search())
        self.go = ttk.Button(row, text="Look up", width=6, style="Primary.TButton", command=self.search, takefocus=False)
        self.go.grid(row=0, column=1, padx=(6, 0))
        if panel.source is not None:
            ttk.Button(row, text="Use my drawing", width=13, command=self.from_drawing, takefocus=False).grid(row=0, column=2, padx=(6, 0))
        wrap(label(body, "Type a name or CAS number. It is sent to PubChem only when you press the button.")).grid(
            row=1, column=0, sticky="ew", pady=(4, 8))
        self.card = tk.Frame(body, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=14, pady=12)
        self.card.grid(row=2, column=0, sticky="ew")
        links = tk.Frame(body, bg=BG)
        links.grid(row=3, column=0, sticky="ew", pady=(12, 0))
        links.columnconfigure(1, weight=1)
        label(links, "Look further (opens in your browser)", INK, 10, "bold").grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 4))
        for n, (text, what, command) in enumerate((
                ("CAMEO Chemicals", "First aid, fire and spill response (NOAA and EPA)", lambda: self.visit(safety.CAMEO_SEARCH)),
                ("Will these react?", "CAMEO's tool for mixing chemicals", lambda: self.visit(safety.CAMEO_REACTIVITY)),
                ("NIOSH Pocket Guide", "Workplace exposure limits", lambda: self.visit(safety.NIOSH)),
                ("Supplier SDS", "Web search for the safety data sheet", self.search_sds)), 1):
            ttk.Button(links, text=text, command=command, width=18, takefocus=False).grid(row=n, column=0, sticky="w", pady=2)
            label(links, what).grid(row=n, column=1, sticky="w", padx=8)
        self.note = wrap(label(body, "", SUCCESS))
        self.note.grid(row=4, column=0, sticky="ew", pady=4)
        wrap(tk.Label(body, bg=NOTE, fg=INK, font=font(9), anchor="w", justify=tk.LEFT, padx=12, pady=8, text=(
            "This is a starting point, not a risk assessment. Follow the SDS for your exact product and your lab's own rules. "
            "This app never judges whether chemicals can be mixed."))).grid(row=5, column=0, sticky="ew", pady=8)
        self.bind("<Destroy>", self.closed, add="+")
        self.message("Nothing looked up yet.", MUTED)

    def closed(self, e):
        if e.widget is self and self.job:
            self.after_cancel(self.job)
            self.job = None

    def message(self, text, colour, bold=False):
        for child in self.card.winfo_children():
            child.destroy()
        words = wrap(label(self.card, text, colour, 11 if bold else 10, *(["bold"] if bold else [])))
        words.pack(fill=tk.X)
        return words

    def from_drawing(self):
        smiles = self.panel.drawn()
        if smiles:
            self.search(smiles)
        else:
            self.message("Click one molecule in the 2D drawing first.", ERROR)

    def search(self, smiles=None):
        """Ask PubChem in the background. Only the newest question's answer is shown."""
        query = smiles or self.query.get()
        self.asked += 1
        mine, box = self.asked, []
        self.found = None
        self.note.config(text="")
        self.message("Asking PubChem…", MUTED)

        def work():
            try:
                box.append(safety.look_up(query, smiles=bool(smiles)))
            except Exception as exc:
                box.append(exc)

        def wait():
            self.job = None
            if mine != self.asked:
                return
            if not box:
                self.job = self.after(100, wait)
                return
            self.show(box[0])

        if self.job:
            self.after_cancel(self.job)
            self.job = None
        threading.Thread(target=work, daemon=True).start()
        wait()

    def show(self, result):
        if isinstance(result, safety.NotFound):
            self.message(safety.NO_DATA, ERROR, bold=True)
            label(self.card, "PubChem doesn't know that name, number or structure. Check the spelling or try the CAS number.",
                  size=10).pack(fill=tk.X, pady=(4, 0))
            return
        if isinstance(result, Exception):
            known = isinstance(result, (safety.Offline, ValueError))
            self.message(str(result) if known else "The lookup failed.", ERROR, bold=True)
            if not isinstance(result, ValueError):
                label(self.card, "Nothing was checked, so this says nothing about whether it's safe.", size=10).pack(
                    fill=tk.X, pady=(4, 0))
            return
        self.found = result
        self.message(result.title + (f"   CAS {result.cas}" if result.cas else ""), INK, bold=True)
        if not result.found:
            wrap(label(self.card, safety.NO_DATA, ERROR, 11, "bold")).pack(fill=tk.X, pady=(6, 0))
            label(self.card, "PubChem has no hazard classification for this compound.", size=10).pack(fill=tk.X)
        if result.signal:
            tk.Label(self.card, text=result.signal.upper(), bg=ERROR if result.signal == "Danger" else WARN, fg=WHITE,
                     font=font(11, "bold"), padx=10, pady=2).pack(anchor="w", pady=(8, 4))
        if result.pictograms:
            wrap(label(self.card, "    ".join(f"◆ {p}" for p in result.pictograms), ERROR, 10, "bold")).pack(fill=tk.X, pady=(2, 6))
        for text, sources in result.statements:
            more = f"   ({sources} of {len(result.sources)} sources)" if len(result.sources) > 1 else ""
            wrap(label(self.card, text + more, INK, 10)).pack(fill=tk.X)
        if result.precautions:
            wrap(label(self.card, f"Precaution codes: {result.precautions}")).pack(fill=tk.X, pady=(6, 0))
        if result.sources:
            wrap(label(self.card, f"Sources: {'; '.join(result.sources)}. Where they differ, the more severe signal word is shown.")).pack(
                fill=tk.X, pady=(6, 0))
        foot = tk.Frame(self.card, bg=CARD)
        foot.pack(fill=tk.X, pady=(6, 0))
        link = label(foot, "Full PubChem page", LINK, 10, "underline", cursor="hand2")
        link.pack(side=tk.LEFT)
        link.bind("<Button-1>", lambda _e: webbrowser.open(result.url))
        label(foot, f"Fetched {result.fetched}").pack(side=tk.RIGHT)

    def subject(self):
        return (self.found.cas or self.found.title) if self.found else self.query.get().strip()

    def visit(self, page):
        """These sites have no link straight to a chemical, so the number is put on the clipboard."""
        subject = self.subject()
        if subject:
            self.clipboard_clear()
            self.clipboard_append(subject)
            self.note.config(text=f"Copied “{subject}”. Paste it into the site's search box.", fg=SUCCESS)
        webbrowser.open(page)

    def search_sds(self):
        subject = self.subject()
        if not subject:
            self.note.config(text="Type a name or CAS number first.", fg=ERROR)
            return
        webbrowser.open("https://www.google.com/search?q=" + urllib.parse.quote_plus(f"{subject} safety data sheet SDS"))


# ---------- the panel ----------
class LabPanel(ChemCalculatorsPanel):
    title, catalog = "Lab", CATALOG
    widgets = {("Unit converter", "Units"): UnitCard, ("Concentration converter", "Concentration"): ConcentrationCard,
               ("Error propagation", "Propagation"): UncertaintyCard, ("Reagent table", "Table"): ReagentCard}
    VIEWS = {"graphs": ("Graphs", GraphView), "calibration": ("Calibration", CalibrationView),
             "safety": ("Safety", SafetyView), "timer": ("Timer", None)}
    ORDER = ("Convert", "Solutions", "Synthesis", "graphs", "calibration", "Statistics", "safety", "timer")

    def __init__(self, parent, source=None, board=None):
        """source: the 2D editor (optional). board: a TimerBoard shared with the main window (optional)."""
        self.source, self.views = source, {}  # the first card already looks at these
        super().__init__(parent)
        self.board = board or TimerBoard(self.winfo_toplevel())
        self.build_tabs()

    def build_tabs(self):
        for widget in self.grid_slaves(row=1):  # move the page down to make room
            widget.grid(row=2)
        self.rowconfigure(1, weight=0)
        self.rowconfigure(2, weight=1)
        for old in self.tabs.values():
            old.grid_remove()
        bar = tk.Frame(self, bg=BG, padx=12, pady=8)
        bar.grid(row=1, column=0, columnspan=2, sticky="ew")
        self.tab = tk.StringVar(self, self.category.get())
        self.tabs = {}
        for n, key in enumerate(self.ORDER):
            text = self.VIEWS[key][0] if key in self.VIEWS else key
            command = (lambda k=key: self.show_view(k)) if key in self.VIEWS else (lambda k=key: self.open_calculators(k))
            button = ttk.Radiobutton(bar, text=text, value=key, variable=self.tab, command=command,
                                     style="Tab.Toolbutton", takefocus=False)
            button.grid(row=n // 4, column=n % 4, sticky="ew", padx=1, pady=1)
            self.tabs[key] = button
        bar.columnconfigure((0, 1, 2, 3), weight=1, uniform="tab")

    def open_calculators(self, name):
        changed = name != self.category.get()
        self.category.set(name)
        self.show_view(None)
        if changed:
            self.show_category()

    def showing(self, name):
        return name in self.views and bool(self.views[name].winfo_manager())

    def show_view(self, name):
        """Show "graphs", "calibration", "safety", "timer" or (None) the calculators."""
        if name and name not in self.views:
            cls = self.VIEWS[name][1]
            self.views[name] = cls(self, self) if cls else TimerView(self, self.board)
        for key, view in self.views.items():
            if key == name:
                view.grid(row=2, column=0, columnspan=2, sticky="nsew")
                view.tkraise()
            else:
                view.grid_remove()
        self.tab.set(name or self.category.get())

    def drawn(self):
        """SMILES of the one molecule picked in the 2D drawing, or "" if that isn't clear."""
        smiles = self.source.selected_smiles() if self.source is not None else ""
        return "" if "." in smiles else smiles

    def current_plot(self):
        for name in ("graphs", "calibration"):
            if self.showing(name) and self.views[name].plot.series:
                return self.views[name].plot

    def save_plot(self, plot, say):
        path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG", "*.png"), ("JPEG", "*.jpg")],
                                            initialfile="graph.png")
        if not path:
            return
        plot.delete("cursor")
        try:
            canvas_image(plot).save(path)
            say(f"Saved {path}")
        except Exception as exc:  # no Pillow, or a folder that can't be written
            say(f"Save failed: {exc}", bad=True)
