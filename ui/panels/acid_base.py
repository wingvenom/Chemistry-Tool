"""Acids and bases panel: pH and buffer calculators plus the titration curve."""
import tkinter as tk

from engines import phpka
from ui.panels.chem_calculators import (CALCULATORS, CONC, VOL, ChemCalculatorsPanel, F, Form,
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


def weak(kind):
    def solve(v):
        ph, poh = phpka.weak_ph_poh(v["k"], v["c"], kind)
        return f"pH = {ph:.2f}\npOH = {poh:.2f}  (25 °C)"
    ka = "Ka" if kind == "acid" else "Kb"
    return Form(f"Weak {kind}", f"{ka} = x² ÷ (C − x)", [F("k", ka), F("c", "Concentration", units=CONC)],
                solve, {"k": "1.8e-5", "c": "0.1"})


def strong(v):
    return f"pH = {phpka.strong_ph(v['c'], v['kind'], v['n'] or 1):.2f}  (25 °C)"


def strong_diluted(v):
    c, ph = phpka.diluted_ph(v["c"], v["v1"], v["v2"], v["kind"], v["n"] or 1)
    return f"New concentration = {g(c)} M\npH = {ph:.2f}  (25 °C)"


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


KIND = F("kind", "Type", "choice", choices=["acid", "base"])
EQUIV = F("n", "H⁺ or OH⁻ per formula (optional, 1)", optional=True)
CATALOG = {
    "pH and species": {
        "Strong acid or base": [
            Form("pH", "pH = −log[H⁺]", [KIND, F("c", "Concentration", units=CONC), EQUIV], strong,
                 {"c": "0.01"}),
            Form("After dilution", "C1·V1 = C2·V2, then pH", [KIND,
                 F("c", "Starting concentration", units=CONC), F("v1", "Starting volume", units=VOL),
                 F("v2", "Final volume", units=VOL), EQUIV], strong_diluted,
                 {"c": "0.1", "v1": ("10", "mL"), "v2": ("1000", "mL")})],
        "Weak acid or base": [weak("acid"), weak("base")],
        "Species fractions": [Form("Alpha fractions", "fraction of each protonation state at a pH", [
            F("ph", "pH"), F("p1", "pKa1"), F("p2", "pKa2 (optional)", optional=True),
            F("p3", "pKa3 (optional)", optional=True)], species,
            {"ph": "7.4", "p1": "2.15", "p2": "7.2", "p3": "12.35"})],
    },
    "Buffers": {
        "Henderson-Hasselbalch": [hh("pKa", "pH", "[A⁻]", "[HA]"), hh("pKb", "pOH", "[BH⁺]", "[B]")],
        "Buffer prep": CALCULATORS["Solutions"]["Buffer prep"],
        "pH drift after adding acid or base": [Form("Drift", "charge balance after the addition", [
            F("pk", "pKa"), F("ha", "Weak acid HA, mol"), F("a", "Conjugate base A⁻, mol"),
            F("v", "Buffer volume", units=VOL), KIND, F("add", "Amount added, mol")], shift,
            {"pk": "4.76", "ha": "0.1", "a": "0.1", "v": "1", "kind": "base", "add": "0.01"})],
        "Buffer capacity": [Form("Capacity", "β = ΔC(base) ÷ ΔpH", [
            F("c", "Total buffer concentration", units=CONC), F("pk", "pKa"), F("ph", "pH")],
            lambda v: f"β = {g(phpka.buffer_capacity(v['c'], v['pk'], v['ph']))} mol/(L·pH)",
            {"c": "0.2", "pk": "4.76", "ph": "4.76"})],
    },
}


class AcidBasePanel(ChemCalculatorsPanel):
    title, catalog = "Acids and bases", CATALOG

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
