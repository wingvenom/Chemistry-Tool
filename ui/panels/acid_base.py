"""Acids and bases panel: pH and buffer calculators plus the titration curve."""
import tkinter as tk

from engines import calc_engine as ce
from engines import phpka
from ui.panels.chem_calculators import (CALCULATORS, CARDS, CONC, VOL, ChemCalculatorsPanel, F, Form,
                                       g)
from ui.panels.titration import TitrationView


def hh(pk, ion, top, bottom):
    def solve(v):
        t = v["_target"]
        if t == "ph":
            return f"{ion} = {g(phpka.ph_from_ratio(v['pk'], v['ratio']))}"
        if t == "pk":
            return f"{pk} = {g(phpka.pka_from_ph(v['ph'], v['ratio']))}"
        return f"{top}/{bottom} = {g(phpka.ratio_for_ph(v['ph'], v['pk']))}"
    return Form("pH (acid buffer)" if ion == "pH" else "pOH (base buffer)",
                f"{ion} = {pk} + log({top}/{bottom})",
                [F("ph", ion), F("pk", pk), F("ratio", f"{top}/{bottom} ratio")], solve,
                {"pk": "4.76", "ratio": "2"}, ["ph", "pk", "ratio"])


def species(v):
    pkas = [v[k] for k in ("p1", "p2", "p3") if v[k] is not None]
    count = len(pkas)
    lines = []
    for i, x in enumerate(phpka.alpha_fractions(v["ph"], pkas)):
        h = count - i
        name = ("H" if h else "") + (str(h) if h > 1 else "") + "A" + (f" ({i}−)" if i else "")
        lines.append(f"{name}: {100 * x:.3g} %")
    return "\n".join(lines)


def shift(v):
    before, after = phpka.buffer_shift(v["pk"], v["ha"], v["a"], v["v"], v["add"], v["kind"])
    return f"pH before = {before:.2f}\npH after = {after:.2f}\nChange = {after - before:+.2f}"


def card_form(name, formula, example):
    """A calculator entry that is shown as a fraction card."""
    spec = ce.FORMULAS[formula]
    slots = {slot["key"]: slot for slot in spec["slots"]}
    target = ce.targets(formula)[0]

    def solve(v):
        raw = {k: ("" if v.get(k) is None else repr(v[k]), next(iter(slot["units"])))
               for k, slot in slots.items()}
        result = ce.solve_formula(formula, target, raw)
        if result.error or result.bad:
            raise ValueError(result.error or "Fill in every box.")
        return f"{slots[target]['symbol']} = {result.rounded}"

    fields = [F(k, slot["symbol"], units=slot["units"] if len(slot["units"]) > 1 else None)
              for k, slot in slots.items()]
    return Form(name, slots[target]["symbol"], fields, solve, example, [target])


KIND = F("kind", "Type", "choice", choices=["acid", "base"])
PREP = {"c": "0.1", "v": "1", "ph": "5", "pk": "4.76"}
DRIFT = {"pk": "4.76", "a": "0.1", "ha": "0.1", "add": "0.01"}

# (calculator, form, card, example)
CARD_FORMS = [
    ("Strong acid or base", "Acid", "strong_acid", {"c": "0.01", "n": "1"}),
    ("Strong acid or base", "Base", "strong_base", {"c": "0.01", "n": "1"}),
    ("Strong acid or base", "Diluted acid", "diluted_acid",
     {"c": "0.1", "n": "1", "v1": ("10", "mL"), "v2": ("1000", "mL")}),
    ("Strong acid or base", "Diluted base", "diluted_base",
     {"c": "0.1", "n": "1", "v1": ("10", "mL"), "v2": ("1000", "mL")}),
    ("Weak acid or base", "Weak acid", "weak_acid", {"k": "1.8e-5", "c": "0.1"}),
    ("Weak acid or base", "Weak base", "weak_base", {"k": "1.8e-5", "c": "0.1"}),
    ("Species fractions", "Fraction A⁻", "alpha_base", {"ph": "5", "pk": "4.76"}),
    ("Species fractions", "Fraction HA", "alpha_acid", {"ph": "5", "pk": "4.76"}),
    ("Buffer prep", "Acid mass", "buffer_acid", {**PREP, "mm": "60.05"}),
    ("Buffer prep", "Base mass", "buffer_base", {**PREP, "mm": "82.03"}),
    ("pH drift after adding acid or base", "Add base", "drift_base", DRIFT),
    ("pH drift after adding acid or base", "Add acid", "drift_acid", DRIFT),
    ("Buffer capacity", "Capacity", "capacity", {"c": "0.2", "ph": "4.76", "pk": "4.76"}),
]


def forms_for(calculator):
    return [card_form(form, formula, example) for name, form, formula, example in CARD_FORMS
            if name == calculator]


def named(form, name):
    return {**form, "name": name}


CATALOG = {
    "pH and species": {
        "Strong acid or base": forms_for("Strong acid or base"),
        "Weak acid or base": forms_for("Weak acid or base"),
        "Species fractions": forms_for("Species fractions") + [
            Form("All species", "fraction of each protonation state at a pH", [
                F("ph", "pH"), F("p1", "pKa1"), F("p2", "pKa2 (optional)", optional=True),
                F("p3", "pKa3 (optional)", optional=True)], species,
                {"ph": "7.4", "p1": "2.15", "p2": "7.2", "p3": "12.35"})],
    },
    "Buffers": {
        "Henderson-Hasselbalch": [hh("pKa", "pH", "[A⁻]", "[HA]"), hh("pKb", "pOH", "[BH⁺]", "[B]")],
        "Buffer prep": forms_for("Buffer prep")
        + [named(CALCULATORS["Solutions"]["Buffer prep"][0], "Both masses")],
        "pH drift after adding acid or base": forms_for("pH drift after adding acid or base") + [
            Form("Any amount", "charge balance after the addition", [
                F("pk", "pKa"), F("ha", "Weak acid HA, mol"), F("a", "Conjugate base A⁻, mol"),
                F("v", "Buffer volume", units=VOL), KIND, F("add", "Amount added, mol")], shift,
                {"pk": "4.76", "ha": "0.1", "a": "0.1", "v": "1", "kind": "base", "add": "0.01"})],
        "Buffer capacity": forms_for("Buffer capacity"),
    },
}


class AcidBasePanel(ChemCalculatorsPanel):
    title, catalog = "Acids and bases", CATALOG
    cards = {**CARDS, **{(name, form): formula for name, form, formula, _ in CARD_FORMS}}

    def __init__(self, parent):
        super().__init__(parent)
        self.titration = None
        self.switch = tk.Button(self, text="Titration curve", command=self.toggle_titration, relief=tk.FLAT)
        self.switch.grid(row=0, column=0, columnspan=2, sticky="e", padx=8)

    def toggle_titration(self):
        """Swap between the calculators and the titration graph."""
        if self.titration and self.titration.winfo_manager():
            self.titration.grid_remove()
            self.switch.config(text="Titration curve")
            return
        if self.titration is None:
            self.titration = TitrationView(self)
        self.titration.grid(row=1, column=0, columnspan=2, sticky="nsew")
        self.titration.tkraise()
        self.switch.config(text="Back to calculators")
