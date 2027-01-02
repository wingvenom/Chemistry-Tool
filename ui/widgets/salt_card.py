"""pH of a salt solution from its parent acid and base. Maths lives in engines/aqueous.py."""
import tkinter as tk
from tkinter import ttk

from engines import aqueous
from engines.calc_engine import CONC
from ui.theme import INK, MUTED, PURPLE, WHITE, font
from ui.widgets.flow import Choices, fit
from ui.widgets.thermo_cards import AnswerCard


class SaltCard(AnswerCard):
    source = aqueous.SOURCE

    def build(self):
        self.note("Choose the acid and the base that make the salt. Type over a Ka or Kb to use your own.").grid(sticky="ew")
        self.acid, self.ka_row, self.ka = self.parent_row(
            "Parent acid", [aqueous.STRONG_ACID, *aqueous.ACIDS, aqueous.OWN_ACID], "Ka", self.new_acid)
        self.ion_row = tk.Frame(self, bg=WHITE)
        self.ion_row.grid(sticky="ew", pady=(4, 0))
        self.ion_row.columnconfigure(1, weight=1)
        tk.Label(self.ion_row, text="Ion in the salt", bg=WHITE, fg=MUTED).grid(row=0, column=0, sticky="n", padx=(0, 6), pady=(5, 0))
        self.ion = Choices(self.ion_row, command=self.calculate)
        self.ion.grid(row=0, column=1, sticky="ew")
        self.base, self.kb_row, self.kb = self.parent_row(
            "Parent base", [aqueous.STRONG_BASE, *aqueous.BASES, aqueous.OWN_BASE], "Kb", self.new_base)
        row = tk.Frame(self, bg=WHITE)
        row.grid(sticky="w", pady=(8, 0))
        tk.Label(row, text="Salt concentration", bg=WHITE, fg=INK).pack(side=tk.LEFT, padx=(0, 6))
        self.conc = self.entry(row, "0.10", 9)
        self.conc.pack(side=tk.LEFT)
        self.unit = fit(ttk.Combobox(row, values=list(CONC), state="readonly"))
        self.unit.current(0)
        self.unit.bind("<<ComboboxSelected>>", self.live)
        self.unit.pack(side=tk.LEFT, padx=(4, 0))
        self.note("“Strong acid” covers HCl, HBr, HI, HNO3 and HClO4. “Strong base” covers NaOH, KOH and the like. For a 2+ metal, as in "
                  "Ca(CH3COO)2, type the anion's concentration. Small 3+ metal ions such as Al^3+ are acidic themselves and aren't "
                  "covered.").grid(sticky="ew", pady=(6, 0))
        # only now: a hidden row's place is given to the next widget
        self.acid.set("CH3COOH")
        self.fill_acid()
        self.fill_base()

    def parent_row(self, title, names, constant, command):
        tk.Label(self, text=title, bg=WHITE, fg=PURPLE, font=font(10, "bold")).grid(sticky="w", pady=(6, 2))
        pick = Choices(self, names, command=command)
        pick.grid(sticky="ew")
        row = tk.Frame(self, bg=WHITE)
        row.grid(sticky="ew", pady=(4, 0))
        row.columnconfigure(1, weight=1)
        tk.Label(row, text=f"{constant} =", bg=WHITE, fg=INK).grid(row=0, column=0, padx=(0, 6))
        box = self.entry(row, "", 10)
        box.grid(row=0, column=1, sticky="ew")
        return pick, row, box

    @staticmethod
    def show_row(row, wanted):
        row.grid() if wanted else row.grid_remove()

    def fill_acid(self):
        acid = self.acid.get()
        self.ka.var.set(", ".join(f"{k:.2g}" for k in aqueous.ACIDS[acid][1]) if acid in aqueous.ACIDS else "")
        self.show_row(self.ka_row, acid != aqueous.STRONG_ACID)
        self.show_ions()

    def fill_base(self):
        base = self.base.get()
        self.kb.var.set(f"{aqueous.BASES[base][1]:.2g}" if base in aqueous.BASES else "")
        self.show_row(self.kb_row, base != aqueous.STRONG_BASE)

    def show_ions(self):
        """Ask which ion it is when the acid has more than one H+ to lose. The one with none left comes first."""
        ions = aqueous.ions_of(self.acid.get(), self.ka.get())[::-1]
        if tuple(self.ion.values) != ions:
            self.ion.set_values(ions)
        self.show_row(self.ion_row, len(ions) > 1)

    def new_acid(self):
        self.fill_acid()
        self.calculate()

    def new_base(self):
        self.fill_base()
        self.calculate()

    def load_example(self, raw):
        self.acid.set(raw["acid"][0])
        self.base.set(raw["base"][0])
        self.fill_acid()
        self.fill_base()
        self.conc.var.set(raw["c"][0])
        self.unit.set(raw["c"][1])
        self.calculate()

    def calculate(self):
        self.live.cancel()
        self.show_ions()
        for box in (self.ka, self.kb, self.conc):
            self.mark(box, False)
        for pick, box, name in ((self.acid, self.ka, "Ka"), (self.base, self.kb, "Kb")):
            if pick.get() not in (aqueous.STRONG_ACID, aqueous.STRONG_BASE) and not box.get().strip():
                self.problem(f"Type {name}.", False)
                return
        try:
            conc = float(self.conc.get()) * CONC[self.unit.get()][0]
        except ValueError:
            self.mark(self.conc, bool(self.conc.get().strip()))
            self.problem("The concentration is not a number." if self.conc.get().strip() else "Type the concentration.",
                         bool(self.conc.get().strip()))
            return
        try:
            found = aqueous.salt_ph(self.acid.get(), self.base.get(), conc, self.ion.get(), self.ka.get(), self.kb.get())
        except ValueError as exc:
            self.problem(exc)
            return
        ph, verdict = found.answer.split("\n")
        self.show(ph, verdict, found.steps)
