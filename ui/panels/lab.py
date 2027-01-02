"""Lab panel: bench calculators, graphs, calibration, safety lookups and timers.

Calculators that also suit the bench are taken from the calculator panel's own catalogue, so the two
never drift apart. Maths lives in engines/lab_engine.py, files in engines/table_import.py.
"""
import math
import threading
import tkinter as tk
import urllib.parse
import webbrowser
from pathlib import Path
from tkinter import filedialog, ttk

import numpy as np

from engines import calc_engine as ce
from engines import lab_engine as lab
from engines import safety
from engines import table_import as ti
from ui.panels.chem_calculators import BAD, BAD_BG, BG, CALCULATORS, CONC, OK, VOL, ChemCalculatorsPanel, F, Form, g
from ui.panels.widgets import Debounce
from ui.theme import (CARD, EDGE, ERROR, HOVER, INK, LINK, MUTED, NOTE, PURPLE, SUCCESS, UI_FONT, WARN, WHITE, canvas_image,
                      font)
from ui.widgets.flow import Choices, Flow, Page, fit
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


def extraction(v):
    return lab.extraction(v["k"], v["vw"], v["vs"], v["n"], v["m"]).answer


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
            Form("Arithmetic", "round once, at the end",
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
        "Extraction": [Form("Extraction", "fraction left each time = Vw ÷ (Vw + K·Vs)", [
            F("k", "K (solvent : water)"), F("vw", "Water, Vw", units=VOL, dropdown=True),
            F("vs", "Solvent in all", units=VOL, dropdown=True), F("n", "Split into how many"),
            F("m", "Amount to start, g (optional)", optional=True)], extraction,
            {"k": "4", "vw": ("100", "mL"), "vs": ("100", "mL"), "n": "2"})],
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


# what the less familiar ones are for, shown under the equation
MEANING = {
    "Significant figures": "Adding and subtracting keep the fewest decimal places. Multiplying and dividing keep the fewest "
                           "significant figures.",
    "Atom economy": "How much of what you put in ends up in the product, going by the balanced equation alone. 100 % means no "
                    "by-products. It ignores yield and solvent.",
    "E-factor": "Grams of waste for each gram of product you really got. 0 is perfect. Count everything used, solvents too "
                "(water is often left out).",
    "Extraction": "K is the concentration in the solvent divided by the concentration in the water, once they have settled. Vs is the "
                  "solvent used each time.",
    "Outliers": "Tests whether one odd value is far enough from the rest to leave out. Use either test once, not over and over.",
    "t-test": "Tests whether a difference is bigger than the scatter would explain. A small p means it probably isn't chance.",
    "Concentrated reagent": "For bottles labelled in % by mass, such as 37 % HCl.",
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


# ---------- cards shown in place of the plain boxes ----------
class UnitGrid(tk.Frame):
    """One box for every unit. Type in any of them and the others follow."""

    def __init__(self, parent, columns, convert, say):
        """columns: lists of units shown side by side. convert(unit, value) gives {unit: value}."""
        super().__init__(parent, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=10)
        self.convert, self.say, self.boxes, self.source = convert, say, {}, None
        for n, units in enumerate(columns):
            self.columnconfigure(2 * n, weight=1, uniform="side")
            for row, unit in enumerate(units):
                box = entry(self, 8)
                box.config(justify=tk.RIGHT)
                box.grid(row=row, column=2 * n, sticky="ew", pady=2)
                box.bind("<KeyRelease>", lambda _e, u=unit: self.changed(u))
                box.bind("<FocusIn>", lambda _e, b=box: b.after_idle(lambda: b.winfo_exists() and b.select_range(0, tk.END)))
                label(self, unit, INK, 10).grid(row=row, column=2 * n + 1, sticky="w", padx=(6, 12))
                self.boxes[unit] = box

    def set(self, unit, text):
        self.boxes[unit].delete(0, tk.END)
        self.boxes[unit].insert(0, text)
        self.changed(unit, force=True)

    def changed(self, unit, force=False):
        """Work out the others from this one. Moving about with the arrow keys changes nothing."""
        text = self.boxes[unit].get()
        if not force and (unit, text) == self.source:
            return
        self.source = (unit, text)
        found, problem = {}, ""
        try:
            if text.strip():
                found = self.convert(unit, number(self.boxes[unit], "That"))
        except ValueError as exc:
            problem = str(exc)
        for name, box in self.boxes.items():
            box.config(bg=HOVER if name == unit and not problem else BAD_BG if name == unit else WHITE,
                       highlightbackground=BAD if name == unit and problem else OK)
            if name != unit:
                box.delete(0, tk.END)
                box.insert(0, f"{found[name]:.8g}" if name in found else "")
        self.say(problem)

    def again(self):
        if self.source:
            self.changed(self.source[0], force=True)


class UnitCard(tk.Frame):
    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.columnconfigure(0, weight=1)
        self.quantity = Choices(self, list(lab.UNITS), self.new_quantity)
        self.quantity.grid(row=0, column=0, sticky="ew", pady=(0, 8))
        self.message = wrap(label(self, size=10))
        self.message.grid(row=1, column=0, sticky="ew", pady=(0, 4))
        self.grid_box = None
        self.new_quantity()

    def new_quantity(self):
        quantity = self.quantity.get()
        if self.grid_box:
            self.grid_box.destroy()
        units = list(lab.UNITS[quantity])
        half = (len(units) + 1) // 2
        self.grid_box = UnitGrid(self, [units[:half], units[half:]], lambda unit, value: lab.convert(quantity, value, unit), self.say)
        self.grid_box.grid(row=2, column=0, sticky="ew")
        self.grid_box.set(units[0], "25" if quantity == "Temperature" else "1")

    def load_example(self, raw):
        self.quantity.set("Mass")
        self.new_quantity()
        self.grid_box.set("g", raw["value"][0])

    def say(self, problem):
        self.message.config(text=problem or "Type in any box and the rest follow.", fg=ERROR if problem else MUTED)


class ConcentrationCard(tk.Frame):
    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.panel = panel
        self.columnconfigure(0, weight=1)
        label(self, "Molar mass or formula", INK, 10).grid(row=0, column=0, columnspan=2, sticky="w")
        self.mass = entry(self, 12, "NaCl")
        self.mass.grid(row=1, column=0, sticky="ew", padx=(0, 6))
        self.draw = ttk.Button(self, text="Use my drawing", command=self.from_drawing, takefocus=False)
        if panel.source is not None:
            self.draw.grid(row=1, column=1, sticky="ew")
        self.message = wrap(label(self, size=10))
        self.message.grid(row=2, column=0, columnspan=2, sticky="ew", pady=4)
        self.grid_box = UnitGrid(self, [list(lab.MOLAR), list(lab.BY_MASS)], self.convert, self.say)
        self.grid_box.grid(row=3, column=0, columnspan=2, sticky="ew")
        wrap(label(self, "Type in any box and the rest follow. ppm and ppb are mg/L and µg/L, which holds for dilute solutions "
                         "in water.")).grid(row=4, column=0, columnspan=2, sticky="ew", pady=(6, 0))
        self.mass.bind("<KeyRelease>", lambda _e: self.show())
        self.known = None
        self.grid_box.set("M", "1")

    def load_example(self, raw):
        self.mass.delete(0, tk.END)
        self.mass.insert(0, raw["mm"][0])
        self.grid_box.set("M", raw["value"][0])

    def from_drawing(self):
        smiles = self.panel.drawn()
        if not smiles:
            self.message.config(text="Click one molecule in the 2D drawing first.", fg=ERROR)
            return
        self.mass.delete(0, tk.END)
        self.mass.insert(0, f"{ce.molar_mass(smiles=smiles):.3f}")
        self.show()

    def convert(self, unit, value):
        """Without a readable molar mass, units of the same kind still convert."""
        try:
            self.known = lab.molar_mass_of(self.mass.get()) if self.mass.get().strip() else None
        except Exception:  # half-typed formulas included
            self.known = None
        return lab.convert_concentration(value, unit, self.known)

    def say(self, problem):
        if problem:
            self.message.config(text=problem, fg=ERROR)
        elif self.known:
            self.message.config(text=f"Molar mass {self.known:.3f} g/mol", fg=MUTED)
        else:
            self.message.config(text="Give a molar mass or formula to go between the two columns.", fg=MUTED)

    def show(self):
        self.grid_box.again()


class UncertaintyCard(tk.Frame):
    FORMULA, VALUES = "m/(M*V)", {"m": ("0.5844", "0.0001"), "M": ("58.44", "0.01"), "V": ("0.1000", "0.0001")}

    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.columnconfigure(0, weight=1)
        label(self, "Formula", INK, 10).grid(row=0, column=0, sticky="w")
        self.formula = entry(self, 30, self.FORMULA)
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
        self.kept = dict(self.VALUES)
        self.formula.bind("<KeyRelease>", lambda _e: self.rebuild())
        self.rebuild()

    def example_words(self):
        r = lab.propagate(self.FORMULA, {k: (float(a), float(b)) for k, (a, b) in self.VALUES.items()})
        given = [f"Formula: {self.FORMULA}", *(f"{k} = {a} ± {b}" for k, (a, b) in self.VALUES.items())]
        return "  ·  ".join(given), lab.plus_minus(r.value, r.uncertainty)

    def load_example(self, _raw):
        self.formula.delete(0, tk.END)
        self.formula.insert(0, self.FORMULA)
        self.names, self.boxes, self.kept = None, {}, dict(self.VALUES)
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
    PRODUCT = ("C9H8O4", "1", "")

    def __init__(self, parent, panel):
        super().__init__(parent, bg=BG)
        self.columnconfigure(0, weight=1)
        self.live = Debounce(self, self.show, 200)
        wrap(label(self, "Give each reagent's amount any way you like. “equiv” means equivalents of the first reagent, and a "
                         "volume needs the density.")).grid(row=0, column=0, sticky="ew")
        self.form = tk.Frame(self, bg=BG)
        self.form.grid(row=1, column=0, sticky="ew", pady=6)
        self.form.columnconfigure(0, weight=1)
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
        product.columnconfigure((0, 2), weight=2, uniform="part")
        product.columnconfigure(1, weight=1, uniform="part")
        for column, text in enumerate(("Product formula", "Coefficient", "Obtained, mg")):
            label(product, text).grid(row=0, column=column, sticky="w", padx=(0, 4))
        self.product, self.coefficient, self.actual = (
            entry(product, width, text) for width, text in zip((6, 4, 6), self.PRODUCT))
        for column, box in enumerate((self.product, self.coefficient, self.actual)):
            box.grid(row=1, column=column, sticky="ew", padx=(0, 4))
            box.bind("<KeyRelease>", self.live)
        self.answer = wrap(tk.Label(self, bg=CARD, fg=PURPLE, font=font(12, "bold"), anchor="w", justify=tk.LEFT,
                                    padx=12, pady=8, highlightthickness=1, highlightbackground=EDGE))
        self.answer.grid(row=5, column=0, sticky="ew", pady=8)
        self.show()

    def example_words(self):
        reagents = [lab.Reagent(name, lab.molar_mass_of(formula), float(amount), unit, float(n), float(density) if density else None)
                    for name, formula, n, amount, unit, density in self.START]
        rows = lab.reagent_table(reagents)
        best = lab.theoretical_mg(rows, reagents, lab.molar_mass_of(self.PRODUCT[0]), float(self.PRODUCT[1]))
        given = [f"{amount} {unit} {name.lower()} ({formula})" for name, formula, _n, amount, unit, _d in self.START]
        limiting = next(r.name for r in rows if r.limiting)
        return ("  ·  ".join([*given, f"Product: {self.PRODUCT[0]}"]),
                f"Limiting: {limiting.lower()}  |  Theoretical yield: {best:.4g} mg")

    def load_example(self, _raw):
        for row in self.rows:
            row[-1].destroy()
        self.rows = []
        for values in self.START:
            self.add(values)
        for box, text in zip((self.product, self.coefficient, self.actual), self.PRODUCT):
            box.delete(0, tk.END)
            box.insert(0, text)
        self.show()

    def add(self, values=("", "", "1", "1", "equiv", "")):
        self.count += 1
        at = self.count
        card = tk.Frame(self.form, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=10, pady=6)
        card.grid(row=at, column=0, sticky="ew", pady=3)
        # two lines for each reagent, so nothing is squeezed in a narrow panel
        first, second = tk.Frame(card, bg=CARD), tk.Frame(card, bg=CARD)
        first.pack(fill=tk.X)
        second.pack(fill=tk.X, pady=(4, 0))
        first.columnconfigure((0, 1), weight=1, uniform="half")
        second.columnconfigure((0, 2, 3), weight=1, uniform="part")
        places = ((first, 0, "Reagent"), (first, 1, "Formula or molar mass"), (second, 2, "Coeff."), (second, 0, "Amount"))
        boxes = [entry(parent, 6, text) for (parent, _c, _t), text in zip(places, values)]
        unit = fit(ttk.Combobox(second, values=self.UNITS, state="readonly"))
        unit.set(values[4])
        unit.bind("<<ComboboxSelected>>", lambda _e: (unit.selection_clear(), self.live()))
        density = entry(second, 6, values[5])
        for box, (parent, column, text) in zip((*boxes, unit, density), (*places, (second, 1, "Unit"), (second, 3, "g/mL"))):
            label(parent, text).grid(row=0, column=column, sticky="w")
            box.grid(row=1, column=column, sticky="nsew", padx=(0, 6))
            if box is not unit:
                box.bind("<KeyRelease>", self.live)
        remove = ttk.Button(first, text="✕", width=-2, style="Small.TButton", takefocus=False)
        remove.grid(row=1, column=2, sticky="ns")
        row = (*boxes, unit, density, card)
        remove.config(command=lambda: self.drop(row))  # the card, last in the row, takes the boxes with it
        self.rows.append(row)
        self.live()

    def drop(self, row):
        if len(self.rows) > 1:
            self.rows.remove(row)
            row[-1].destroy()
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


EXAMPLE = Path("example_uv_vis.csv")


def example_text_file():
    """A made-up UV-Vis export with everything that makes real ones awkward."""
    lines = ["Instrument:,Example UV-Vis", 'Operator,"Student, A"', "Date,2026-11-03", "Scan speed (nm/min),200", "",
             "Wavelength,Sample 1,Sample 2", "(nm),Abs,Abs"]
    for w in range(350, 701, 2):
        a = 0.9 * math.exp(-((w - 450) / 25) ** 2) + 0.35 * math.exp(-((w - 560) / 30) ** 2) + 0.02
        lines.append(f"{w},{a:.4f},{'OVER' if w in (448, 450, 452) else f'{1.5 * a:.4f}'}")
    return "\n".join([*lines, "", "Peaks found,2", "Peak 1,450,0.92", ""])


def example_file(panel, done):
    return Importer(panel.winfo_toplevel(), lambda _s, d, m: ti.read_text(example_text_file(), d, m), EXAMPLE.name, done)


def paste_table(panel, done):
    try:
        text = panel.clipboard_get()
    except tk.TclError:
        text = ""
    if not text.strip():
        raise ValueError("Copy some cells first (for example in Excel), then press Paste.")
    return Importer(panel.winfo_toplevel(), lambda _s, d, m: ti.read_text(text, d, m), "Pasted data", done)


class GraphView(Page):
    LEAST = 240  # the graph is never squeezed below this; the page scrolls instead
    TOOLS = {"Zoom": "zoom", "Integrate": "integrate", "Slope at a point": "point", "Slope between points": "between"}

    def __init__(self, parent, panel):
        super().__init__(parent)
        body = self.body
        self.panel, self.data = panel, None
        self.log_x, self.log_y = tk.BooleanVar(self), tk.BooleanVar(self)
        self.peaks = tk.BooleanVar(self)
        self.regions = {}  # series number: [(low, high)], in the order they are numbered
        self.slopes = {}  # series number: [(x, None)] for one point, [(x, x)] for two
        self.first = None  # the first of two points, until the second is clicked
        self.found_slopes = {}  # worked out already
        top = Flow(body, gap=6)
        top.pack(fill=tk.X)
        ttk.Button(top, text="Open file…", style="Primary.TButton", command=lambda: self.bring(open_file), takefocus=False)
        ttk.Button(top, text="Paste", command=lambda: self.bring(paste_table), takefocus=False)
        ttk.Button(top, text="Try an example", command=lambda: self.bring(example_file), takefocus=False)
        ttk.Button(top, text="Save picture", command=self.export, takefocus=False)
        top.arrange()
        self.looks = tk.Frame(body, bg=BG)  # shown once there is something to change
        self.looks.columnconfigure(1, weight=1)
        self.series_words = label(self.looks, "Series")
        self.series = Choices(self.looks, command=self.change_series)
        self.style = Choices(self.looks, ["Points", "Line", "Both"], self.redraw)
        self.fit = Choices(self.looks, ["None", *lab.FITS], self.redraw)
        for row, (words, box) in enumerate(((self.series_words, self.series), (label(self.looks, "Show as"), self.style),
                                            (label(self.looks, "Fit"), self.fit))):
            words.grid(row=row, column=0, sticky="nw", padx=(0, 8), pady=(5, 0))
            box.grid(row=row, column=1, sticky="ew", pady=1)
        checks = Flow(self.looks, CARD, gap=8)
        checks.grid(row=3, column=0, columnspan=2, sticky="ew", pady=(4, 0))
        for text, var in (("Log x", self.log_x), ("Log y", self.log_y), ("Label peaks", self.peaks)):
            ttk.Checkbutton(checks, text=text, variable=var, command=self.redraw, takefocus=False)
        checks.arrange()
        self.tool = Choices(self.looks, list(self.TOOLS), self.change_tool)
        label(self.looks, "Mouse").grid(row=4, column=0, sticky="nw", padx=(0, 8), pady=(9, 0))
        self.tool.grid(row=4, column=1, sticky="ew", pady=(5, 1))
        self.build_integration()
        self.build_slopes()
        self.info = tk.Text(body, height=6, width=20, wrap=tk.WORD, font=UI_FONT, bg=CARD, fg=INK, relief=tk.FLAT, padx=12,
                            pady=8, highlightthickness=1, highlightbackground=EDGE, highlightcolor=EDGE)
        self.info.bind("<Button-1>", lambda _e: self.info.focus_set())  # so text can be copied
        self.plot = Plot(body, self.LEAST, on_view=lambda: self.after_idle(self.analyse) if self.data else None)
        self.plot.empty_text = ("Open a CSV, text or Excel file, or copy cells from a spreadsheet and press Paste.\n\n"
                                "You choose where the numbers start, so files with extra lines on top are fine.")
        self.plot.on_select, self.plot.on_limit, self.plot.on_point = self.dragged, self.move_limit, self.clicked
        self.plot.pack(fill=tk.X, pady=(8, 0))
        self.info.pack(fill=tk.X, pady=(6, 0))
        for widget in (self.view, self.looks, top, self.integration, self.slope_box):
            widget.bind("<Configure>", self.size_plot, add="+")
        self.say("No data yet.")

    # ---------- integration ----------
    def build_integration(self):
        box = self.integration = tk.Frame(self.body, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=10, pady=8)
        box.columnconfigure(1, weight=1)
        wrap(label(box, "Drag across a peak to measure its area. Drag a purple handle to move a limit.")).grid(
            row=0, column=0, columnspan=2, sticky="ew", pady=(0, 6))
        label(box, "Baseline").grid(row=1, column=0, sticky="nw", padx=(0, 8), pady=(5, 0))
        self.baseline = Choices(box, ["Straight line", "Down to zero"], self.redraw, bg=CARD)
        self.baseline.grid(row=1, column=1, sticky="ew")
        typed = Flow(box, CARD, gap=6)
        typed.grid(row=2, column=0, columnspan=2, sticky="ew", pady=6)
        label(typed, "From", pady=5)
        self.low = entry(typed, 8)
        label(typed, "to", pady=5)
        self.high = entry(typed, 8)
        ttk.Button(typed, text="Add", style="Small.TButton", command=self.add_typed, takefocus=False)
        typed.arrange()
        for limit in (self.low, self.high):
            limit.bind("<Return>", lambda _e: self.add_typed())
        actions = Flow(box, CARD, gap=6)
        actions.grid(row=3, column=0, columnspan=2, sticky="ew")
        for text, command in (("Integrate every peak", self.add_peaks), ("Everything in view", self.add_view),
                              ("Remove selected", self.remove_region), ("Clear", self.clear_regions), ("Copy table", self.copy_areas)):
            ttk.Button(actions, text=text, style="Small.TButton", command=command, takefocus=False)
        actions.arrange()
        self.areas = table(box, [("No.", 40), ("From", 70), ("To", 70), ("Area", 84), ("% of total", 70)], 1)
        self.areas.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(8, 0))
        self.trouble = wrap(label(box, fg=ERROR))

    def change_series(self):
        self.first = None
        self.complain()
        self.redraw()

    def change_tool(self):
        tool = self.plot.tool = self.TOOLS[self.tool.get()]
        self.first = None
        self.complain()
        for box, wanted in ((self.integration, tool == "integrate"), (self.slope_box, tool in ("point", "between"))):
            box.pack(fill=tk.X, pady=(6, 0), after=self.plot) if wanted else box.pack_forget()
        self.slope_hint.config(text="Click the curve to get the slope there. The line drawn is the tangent." if tool == "point" else
                               "Drag from one point to another, or click two points.")
        self.update_idletasks()
        self.size_plot()
        self.redraw()

    def current_regions(self):
        return self.regions.setdefault(self.series.current(), [])

    def complain(self, text=""):
        for trouble in (self.trouble, self.slope_trouble):
            trouble.config(text=text)
            trouble.grid(row=6, column=0, columnspan=2, sticky="ew", pady=(4, 0)) if text else trouble.grid_remove()

    def add_region(self, low, high):
        """Keep the limits if there is data between them. Returns True if they were used."""
        s = self.data.series[self.series.current()]
        try:
            found = lab.integrate(s.x, s.y, low, high)
        except ValueError as exc:
            self.complain(str(exc))
            return False
        self.complain()
        self.current_regions().append((found.low, found.high))
        self.redraw()
        return True

    def add_typed(self):
        if not self.data:
            return
        try:
            low, high = number(self.low, "The first limit"), number(self.high, "The second limit")
        except ValueError as exc:
            self.complain(str(exc))
            return
        if self.add_region(low, high):
            for box in (self.low, self.high):
                box.delete(0, tk.END)

    def move_limit(self, index, side, value):
        regions = self.current_regions()
        limits = list(regions[index])
        limits[side] = value
        s = self.data.series[self.series.current()]
        try:
            found = lab.integrate(s.x, s.y, *limits)
        except ValueError as exc:
            self.complain(str(exc))
            return
        self.complain()
        regions[index] = (found.low, found.high)
        self.redraw()

    def add_peaks(self):
        """Replace the list with one region for each peak in view."""
        xs, ys = self.in_view()
        try:
            found = lab.peak_limits(xs, ys)
        except ValueError as exc:
            self.complain(str(exc))
            return
        if not found:
            self.complain("No peaks stand out by more than 5 % of the height.")
            return
        if len(found) > 40:
            self.complain(f"Found {len(found)} peaks, which is probably noise. Zoom in on the part you want first.")
            return
        self.complain()
        self.regions[self.series.current()] = found
        self.redraw()

    def add_view(self):
        if self.data:
            self.add_region(*self.plot.x_range())

    def remove_region(self):
        chosen = {self.areas.index(i) for i in self.areas.selection()}
        if not chosen:
            self.complain("Click a row in the table first.")
            return
        self.complain()
        self.regions[self.series.current()] = [r for n, r in enumerate(self.current_regions()) if n not in chosen]
        self.redraw()

    def clear_regions(self):
        self.complain()
        self.current_regions().clear()
        self.redraw()

    def copy_areas(self, which=None):
        which = which or self.areas
        lines = ["\t".join(map(str, which["columns"]))]
        lines += ["\t".join(map(str, which.item(i)["values"])) for i in which.get_children()]
        self.clipboard_clear()
        self.clipboard_append("\n".join(lines))

    def measure_areas(self, index):
        """Work out every region of this series, fill the table and give the graph what to shade."""
        s = self.data.series[index]
        way = "line" if self.baseline.get() == "Straight line" else "zero"
        found = [lab.integrate(s.x, s.y, low, high, way) for low, high in self.regions.get(index, [])]
        total = sum(r.area for r in found)
        # shares only mean something when every area counts the same way
        alike = total and (all(r.area >= 0 for r in found) or all(r.area <= 0 for r in found))
        rows = [(n, f"{r.low:.6g}", f"{r.high:.6g}", f"{r.area:.6g}", f"{100 * r.area / total:.2f}" if alike else "–")
                for n, r in enumerate(found, 1)]
        if [tuple(map(str, self.areas.item(i)["values"])) for i in self.areas.get_children()] != [tuple(map(str, r)) for r in rows]:
            fill_table(self.areas, rows)
        self.plot.regions = [(r.low, r.high, *r.base, index) for r in found]
        return found, total

    # ---------- slopes ----------
    def build_slopes(self):
        box = self.slope_box = tk.Frame(self.body, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=10, pady=8)
        box.columnconfigure(1, weight=1)
        self.slope_hint = wrap(label(box))
        self.slope_hint.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, 6))
        typed = Flow(box, CARD, gap=6)
        typed.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(0, 4))
        label(typed, "Or type x", pady=5)
        self.at = entry(typed, 8)
        label(typed, "to (optional)", pady=5)
        self.to = entry(typed, 8)
        ttk.Button(typed, text="Add", style="Small.TButton", command=self.type_slope, takefocus=False)
        typed.arrange()
        for where in (self.at, self.to):
            where.bind("<Return>", lambda _e: self.type_slope())
        label(box, "Points used").grid(row=2, column=0, sticky="nw", padx=(0, 8), pady=(5, 0))
        self.neighbours = Choices(box, ["3", "5", "9", "15"], self.redraw, bg=CARD)
        self.neighbours.set("5")
        self.neighbours.grid(row=2, column=1, sticky="ew")
        actions = Flow(box, CARD, gap=6)
        actions.grid(row=4, column=0, columnspan=2, sticky="ew", pady=(6, 0))
        for text, command in (("Remove selected", self.remove_slope), ("Clear", self.clear_slopes),
                              ("Copy table", lambda: self.copy_areas(self.slope_table))):
            ttk.Button(actions, text=text, style="Small.TButton", command=command, takefocus=False)
        actions.arrange()
        self.slope_table = table(box, [("No.", 36), ("x", 110), ("Δx", 62), ("Δy", 70), ("Slope", 80), ("Fit's slope", 80)], 1)
        self.slope_table.grid(row=5, column=0, columnspan=2, sticky="ew", pady=(8, 0))
        self.slope_trouble = wrap(label(box, fg=ERROR))

    def dragged(self, low, high):
        if self.plot.tool == "integrate":
            self.add_region(low, high)
        else:
            self.add_slope(self.nearest(low), self.nearest(high))

    def clicked(self, x):
        x = self.nearest(x)
        if x is None:
            return
        if self.plot.tool == "point":
            self.add_slope(x)
        elif self.first is None:
            self.first = x
            self.complain()
            self.redraw()
        else:
            first, self.first = self.first, None
            self.add_slope(first, x)

    def nearest(self, x):
        """The x of the closest measured point, so a click lands on real data."""
        near = self.plot.axis(np.array(float(x)), self.plot.log_x)
        xs = np.asarray(self.data.series[self.series.current()].x, float)
        away = np.abs(self.plot.axis(xs, self.plot.log_x) - near)
        away[~np.isfinite(away)] = np.inf
        return float(xs[int(np.argmin(away))]) if np.isfinite(away).any() else None

    def slope(self, index, a, b):
        key = index, a, b, self.neighbours.get() if b is None else ""
        if key not in self.found_slopes:
            s = self.data.series[index]
            self.found_slopes[key] = (lab.slope_at(s.x, s.y, a, int(self.neighbours.get())) if b is None
                                      else lab.slope_between(s.x, s.y, a, b))
        return self.found_slopes[key]

    def add_slope(self, a, b=None):
        """Returns True if the slope could be measured."""
        index = self.series.current()
        try:
            self.slope(index, a, b)
        except ValueError as exc:
            self.complain(str(exc))
            self.redraw()
            return False
        self.complain()
        known = self.slopes.setdefault(index, [])
        if (a, b) not in known:
            known.append((a, b))
        self.redraw()
        return True

    def type_slope(self):
        if not self.data:
            return
        try:
            a = number(self.at, "x")
            b = number(self.to, "The second x") if self.to.get().strip() else None
        except ValueError as exc:
            self.complain(str(exc))
            return
        if self.add_slope(a, b):
            for box in (self.at, self.to):
                box.delete(0, tk.END)

    def remove_slope(self):
        chosen = {self.slope_table.index(i) for i in self.slope_table.selection()}
        if not chosen:
            self.complain("Click a row in the table first.")
            return
        self.complain()
        index = self.series.current()
        self.slopes[index] = [s for n, s in enumerate(self.slopes.get(index, [])) if n not in chosen]
        self.redraw()

    def clear_slopes(self):
        self.complain()
        self.first = None
        self.slopes[self.series.current()] = []
        self.redraw()

    def measure_slopes(self, index, fitted):
        """Fill the table, give the graph its lines, and return the slopes."""
        found = [(a, b, self.slope(index, a, b)) for a, b in self.slopes.get(index, [])]
        low, high = self.plot.x_range()
        rows, self.plot.lines = [], []
        for n, (a, b, s) in enumerate(found, 1):
            by_fit = "–"
            if fitted and b is None:
                step = 1e-5 * (abs(a) or high - low)
                with np.errstate(all="ignore"):
                    ends = np.asarray(fitted(np.array([a - step, a + step])), float)
                by_fit = f"{(ends[1] - ends[0]) / (2 * step):.5g}" if np.isfinite(ends).all() else "–"
            where = f"{s.low:.6g}" if b is None else f"{s.low:.5g} to {s.high:.5g}"
            rows.append((n, where, *(("–", "–") if b is None else (f"{s.high - s.low:.5g}", f"{s.y_high - s.y_low:.5g}")),
                         f"{s.slope:.5g}", by_fit))
            reach = 0.12 * (high - low)
            xs = np.linspace(s.low - reach, s.high + reach, 60) if b is None else np.linspace(s.low, s.high, 60)
            self.plot.lines.append((xs, s.y_low + s.slope * (xs - s.low),
                                    [(s.low, s.y_low)] + ([] if b is None else [(s.high, s.y_high)]), str(n)))
        if self.first is not None:
            s = self.data.series[index]
            try:
                height = lab.slope_at(s.x, s.y, self.first).y_low
                self.plot.lines.append((np.array([]), np.array([]), [(self.first, height)], ""))
            except ValueError:
                pass
        if [tuple(map(str, self.slope_table.item(i)["values"])) for i in self.slope_table.get_children()] != [
                tuple(map(str, r)) for r in rows]:
            fill_table(self.slope_table, rows)
        return found

    def in_view(self):
        """(xs, ys) of the chosen series between the left and right edges of the graph."""
        if not self.data:
            return [], []
        s = self.data.series[self.series.current()]
        low, high = self.plot.x_range()
        pairs = [(x, y) for x, y in zip(s.x, s.y) if low <= x <= high]
        return [p[0] for p in pairs], [p[1] for p in pairs]

    def size_plot(self, _event=None):
        """Give the graph whatever height the rest of the page leaves."""
        others = self.body.winfo_reqheight() - self.plot.winfo_reqheight()
        height = max(self.LEAST, self.view.winfo_height() - others)
        if abs(height - self.plot.winfo_reqheight()) > 2:
            self.plot.config(height=height - 2)  # the border adds 2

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
        self.series.set_values(names)
        for widget in (self.series_words, self.series):  # a choice of one is no choice
            widget.grid() if len(names) > 1 else widget.grid_remove()
        self.looks.pack(fill=tk.X, pady=(8, 0), before=self.plot)
        self.update_idletasks()
        self.size_plot()
        self.style.set("Line" if max(len(s.x) for s in data.series) > 60 else "Points")
        self.fit.set("None")
        for store in (self.regions, self.slopes, self.found_slopes):
            store.clear()
        self.tool.set("Zoom")
        self.change_tool()
        for var in (self.log_x, self.log_y, self.peaks):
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
        """Fit and peaks for the chosen series, using only what is in view from left to right, and its areas."""
        if not self.data or not self.winfo_exists():
            return
        index = self.series.current()
        s, plot = self.data.series[index], self.plot
        xs, ys = self.in_view()
        part = f" ({len(xs):,} in view)" if len(xs) != len(s.x) else ""
        lines = [f"{s.name}: {len(s.x):,} points{part}"]
        plot.curves, plot.marks = [], []
        fitted = None
        if self.fit.get() != "None":
            try:
                found = fitted = lab.fit_curve(self.fit.get(), xs, ys)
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
        areas, total = self.measure_areas(index)
        if areas:
            one = len(areas) == 1
            lines.append(f"{'Area' if one else f'{len(areas)} areas, total'} {total:.6g}, measured "
                         f"{'above a straight baseline' if self.baseline.get() == 'Straight line' else 'down to zero'}")
        slopes = self.measure_slopes(index, fitted)
        for n, (_a, b, m) in enumerate(slopes, 1):
            lines.append(f"Slope {n}: {m.slope:.5g} " + (f"at x = {m.low:.6g}" if b is None else f"from x = {m.low:.6g} to {m.high:.6g}"))
        if (areas or slopes) and lab.doubles_back(s.x):
            lines.append("⚠ x goes out and comes back, as in a cyclic scan, so both passes are mixed together here. "
                         "Import one sweep at a time for areas and slopes.")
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
        top = Flow(body, gap=6)
        top.grid(row=0, column=0, sticky="ew")
        ttk.Button(top, text="Open file…", style="Primary.TButton", command=lambda: self.bring(open_file), takefocus=False)
        ttk.Button(top, text="Paste", command=lambda: self.bring(paste_table), takefocus=False)
        ttk.Button(top, text="Try an example", command=self.example, takefocus=False)
        ttk.Button(top, text="Save picture", command=self.export, takefocus=False)
        top.arrange()
        boxes = tk.Frame(body, bg=BG)
        boxes.grid(row=1, column=0, sticky="ew", pady=(8, 0))
        boxes.columnconfigure((0, 1), weight=1, uniform="half")
        label(boxes, "Standards").grid(row=0, column=0, sticky="w")
        label(boxes, "Unknowns").grid(row=0, column=1, sticky="w", padx=(8, 0))
        look = dict(height=7, width=10, font=UI_FONT, relief=tk.FLAT, bg=WHITE, fg=INK, padx=8, pady=6, highlightthickness=1,
                    highlightbackground=EDGE, highlightcolor=PURPLE, undo=True)
        self.standards, self.unknowns = tk.Text(boxes, **look), tk.Text(boxes, **look)
        self.standards.grid(row=1, column=0, sticky="ew")
        self.unknowns.grid(row=1, column=1, sticky="ew", padx=(8, 0))
        wrap(label(body, "Standards: concentration, then signal (2, 5.0). Unknowns: one sample per line, with a name if you like (River: 13.5). "
                         "Put repeat readings on the same line: 2, 5.0, 5.1")).grid(
            row=2, column=0, sticky="ew", pady=(2, 6))
        extra = tk.Frame(body, bg=BG)
        extra.grid(row=3, column=0, sticky="ew")
        extra.columnconfigure((0, 1, 2), weight=1, uniform="part")
        for column, text in enumerate(("Unit", "Blank signals", "Dilution factor")):
            label(extra, text).grid(row=0, column=column, sticky="w", padx=(0, 6))
        self.unit, self.blanks, self.dilution = entry(extra, 5, "µM"), entry(extra, 5), entry(extra, 5, "1")
        for column, box in enumerate((self.unit, self.blanks, self.dilution)):
            box.grid(row=1, column=column, sticky="ew", padx=(0, 6))
            box.bind("<KeyRelease>", self.live)
        sure = tk.Frame(extra, bg=BG)
        sure.grid(row=2, column=0, columnspan=3, sticky="ew", pady=(6, 0))
        sure.columnconfigure(1, weight=1)
        label(sure, "Confidence").grid(row=0, column=0, sticky="w", padx=(0, 8))
        self.level = Choices(sure, ["95 %", "90 %", "99 %"], self.show)
        self.level.grid(row=0, column=1, sticky="ew")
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
        self.query = entry(body, 20)
        self.query.grid(row=0, column=0, sticky="ew")
        self.query.bind("<Return>", lambda _e: self.search())
        ask = Flow(body, gap=6)  # under the box, each as wide as its words
        ask.grid(row=1, column=0, sticky="ew", pady=(6, 8))
        self.go = ttk.Button(ask, text="Look up", style="Primary.TButton", command=self.search, takefocus=False)
        if panel.source is not None:
            ttk.Button(ask, text="Use my drawing", command=self.from_drawing, takefocus=False)
        ask.arrange()
        wrap(label(body, "Type a name or CAS number. It is sent to PubChem only when you press a button.")).grid(
            row=2, column=0, sticky="ew", pady=(0, 8))
        self.card = tk.Frame(body, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=14, pady=12)
        self.card.grid(row=3, column=0, sticky="ew")
        links = tk.Frame(body, bg=BG)
        links.grid(row=4, column=0, sticky="ew", pady=(12, 0))
        links.columnconfigure(1, weight=1)
        label(links, "Look further (opens in your browser)", INK, 10, "bold").grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 4))
        for n, (text, what, command) in enumerate((
                ("CAMEO Chemicals", "First aid, fire and spill response (NOAA and EPA)", lambda: self.visit(safety.CAMEO_SEARCH)),
                ("Will these react?", "CAMEO's tool for mixing chemicals", lambda: self.visit(safety.CAMEO_REACTIVITY)),
                ("NIOSH Pocket Guide", "Workplace exposure limits", lambda: self.visit(safety.NIOSH)),
                ("Supplier SDS", "Web search for the safety data sheet", self.search_sds)), 1):
            ttk.Button(links, text=text, command=command, takefocus=False).grid(row=n, column=0, sticky="ew", pady=2)
            wrap(label(links, what)).grid(row=n, column=1, sticky="ew", padx=8)
        self.note = wrap(label(body, "", SUCCESS))
        self.note.grid(row=5, column=0, sticky="ew", pady=4)
        wrap(tk.Label(body, bg=NOTE, fg=INK, font=font(9), anchor="w", justify=tk.LEFT, padx=12, pady=8, text=(
            "This is a starting point, not a risk assessment. Follow the SDS for your exact product and your lab's own rules. "
            "This app never judges whether chemicals can be mixed."))).grid(row=6, column=0, sticky="ew", pady=8)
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
    title, catalog, chooser, unit_buttons = "Lab", CATALOG, Choices, 3
    widgets = {("Unit converter", "Units"): UnitCard, ("Concentration converter", "Concentration"): ConcentrationCard,
               ("Error propagation", "Propagation"): UncertaintyCard, ("Reagent table", "Table"): ReagentCard}
    VIEWS = {"graphs": ("Graphs", GraphView), "calibration": ("Calibration", CalibrationView),
             "safety": ("Safety", SafetyView), "timer": ("Timer", None)}
    ORDER = ("Convert", "Solutions", "Synthesis", "graphs", "calibration", "Statistics", "safety", "timer")

    def __init__(self, parent, source=None, board=None):
        """source: the 2D editor (optional). board: a TimerBoard shared with the main window (optional)."""
        self.source, self.views = source, {}  # the first card already looks at these
        super().__init__(parent)
        wrap(self.constant)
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

    def show_form(self):
        super().show_form()
        # with nothing to solve for, the equation buttons may use the whole row
        self.form_box.master.columnconfigure(3, weight=1 if self.current["targets"] else 0)
        note = MEANING.get(self.choice.get())
        if note and not self.card:
            self.constant.config(text=note, justify=tk.LEFT)
            self.constant.grid()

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
