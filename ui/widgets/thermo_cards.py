"""Enthalpy of reaction three ways: heats of formation, bond energies and Hess's law. Maths lives in engines/thermo.py."""
import tkinter as tk
from tkinter import ttk

from engines import thermo
from ui.panels.widgets import Debounce, hug
from ui.theme import ACTIVE, CARD, EDGE, ERROR, ERROR_BG, INK, MUTED, PURPLE, UI_FONT, WHITE, apply_theme, font
from ui.widgets.flow import Choices, Flow
from ui.widgets.fraction_card import Work


class AnswerCard(tk.Frame):
    """What these cards share: boxes that update as you type, then the answer, the working and the source."""

    source = ""

    def __init__(self, parent, work_lines):
        """work_lines: step sentences -> Work lines."""
        super().__init__(parent, bg=WHITE)
        apply_theme(self)
        self.work_lines = work_lines
        self.columnconfigure(0, weight=1)
        self.live = Debounce(self, self.calculate)
        self.build()
        box = self.box = tk.Frame(self, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=8)
        box.grid(sticky="ew", pady=(6, 0))
        box.columnconfigure(0, weight=1)
        self.answer = hug(tk.Label(box, bg=CARD, fg=PURPLE, font=font(12, "bold"), anchor="w", justify=tk.LEFT))
        self.answer.grid(row=0, column=0, sticky="ew")
        self.copy = ttk.Button(box, text="Copy", command=self.copy_answer, style="Small.TButton", takefocus=False)
        self.copy.grid(row=0, column=1, sticky="ne")
        self.message = hug(tk.Label(box, bg=CARD, fg=INK, font=UI_FONT, anchor="w", justify=tk.LEFT))
        self.message.grid(row=1, column=0, columnspan=2, sticky="ew")
        self.work = Work(self)
        self.work.grid(sticky="ew", pady=(6, 0))
        self.credit = self.note(f"Source: {self.source}." if self.source else "", size=9)
        if self.source:
            self.credit.grid(sticky="ew", pady=(6, 0))
        self.calculate()

    def build(self):
        raise NotImplementedError

    def calculate(self):
        raise NotImplementedError

    def note(self, text, parent=None, size=None):
        parent = parent or self
        return hug(tk.Label(parent, text=text, bg=parent.cget("bg"), fg=MUTED, anchor="w", justify=tk.LEFT,
                            **({"font": font(size)} if size else {})))

    def entry(self, parent, text="", width=10, command=None):
        e = tk.Entry(parent, font=UI_FONT, width=width, relief=tk.FLAT, bd=4, bg=WHITE, fg=INK, highlightthickness=1,
                     highlightbackground=EDGE, highlightcolor=PURPLE)
        e.var = tk.StringVar(e, text)
        e.config(textvariable=e.var)
        e.var.trace_add("write", command or self.live)
        e.bind("<Return>", lambda _e: self.calculate())
        return e

    @staticmethod
    def mark(entry, bad):
        entry.config(bg=ERROR_BG if bad else WHITE, highlightbackground=ERROR if bad else EDGE)

    def equation(self, parent, left, right):
        """Two boxes with an arrow between them."""
        sides = tk.Frame(parent, bg=WHITE)
        sides.columnconfigure((0, 2), weight=1, uniform="side")
        for column, name in ((0, "Reactants"), (2, "Products")):
            tk.Label(sides, text=name, bg=WHITE, fg=MUTED).grid(row=0, column=column, sticky="w")
        tk.Label(sides, text="→", bg=WHITE, fg=PURPLE, font=font(18)).grid(row=1, column=1, padx=6)
        boxes = [self.entry(sides, text) for text in (left, right)]
        for column, box in zip((0, 2), boxes):
            box.grid(row=1, column=column, sticky="ew")
        return sides, boxes

    def show(self, answer, message="", steps=()):
        self.answer.config(text=answer)
        self.message.config(text=message, fg=INK)
        self.message.grid() if message else self.message.grid_remove()
        for widget in (self.answer, self.copy):
            widget.grid() if answer else widget.grid_remove()
        if steps:
            self.work.set(self.work_lines(list(steps)))
            self.work.grid()
        else:
            self.work.grid_remove()

    def problem(self, text, serious=True):
        self.show("", f"⚠ {text}" if serious else text)
        self.message.config(fg=ERROR if serious else INK)

    def copy_answer(self):
        self.clipboard_clear()
        self.clipboard_append(f"{self.answer.cget('text')}\n{self.message.cget('text')}".strip())


class ValueRows(tk.Frame):
    """One line per substance or bond: its name, an editable value and where the value came from."""

    def __init__(self, card, unit):
        super().__init__(card, bg=WHITE)
        self.card, self.unit = card, unit
        self.columnconfigure(0, weight=1)
        self.typed = {}  # name -> your own value, kept while the reaction changes
        self.shape, self.entries, self.tags, self.filling = None, {}, {}, False

    def fill(self, rows, choose=None):
        """rows: (name, label, table value, value, tag, problem, options)."""
        shape = [(r[0], r[1], r[2], r[6]) for r in rows]
        if shape != self.shape:
            self.shape = shape
            self.redraw(rows, choose)
        for name, _, _, value, tag, problem, options in rows:
            if name in self.entries:
                self.card.mark(self.entries[name], bool(problem) and bool(value))
            self.tags[name].config(text=problem or tag, fg=ERROR if problem and value else PURPLE if problem else MUTED)

    def redraw(self, rows, choose):
        for child in self.winfo_children():
            child.destroy()
        self.entries, self.tags, self.filling = {}, {}, True
        for n, (name, label, table, _, _, _, options) in enumerate(rows):
            row = tk.Frame(self, bg=CARD if n % 2 else WHITE, padx=6, pady=3)
            row.grid(sticky="ew")
            row.columnconfigure(0, weight=1)
            bg = row.cget("bg")
            hug(tk.Label(row, text=label, bg=bg, fg=INK, font=UI_FONT, anchor="w", justify=tk.LEFT)).grid(row=0, column=0, sticky="ew")
            self.tags[name] = hug(tk.Label(row, bg=bg, fg=MUTED, font=font(9), anchor="w", justify=tk.LEFT))
            self.tags[name].grid(row=1, column=0, columnspan=3, sticky="ew")
            if options:
                pick = Choices(row, options, bg=bg)
                pick.choice.set("")
                pick.command = lambda p=pick, who=name: choose(who, p.get())
                pick.grid(row=2, column=0, columnspan=3, sticky="ew", pady=(2, 0))
                continue
            entry = self.card.entry(row, self.typed.get(name, table), 10, lambda *_a, who=name, known=table: self.edited(who, known))
            entry.config(justify=tk.RIGHT)
            entry.grid(row=0, column=1, padx=(6, 4))
            tk.Label(row, text=self.unit, bg=bg, fg=MUTED).grid(row=0, column=2)
            self.entries[name] = entry
        self.filling = False

    def edited(self, name, known):
        if self.filling:
            return
        text = self.entries[name].get().strip()
        if text == known:
            self.typed.pop(name, None)
        else:
            self.typed[name] = text
        self.card.live()


class FormationCard(AnswerCard):
    source = thermo.SOURCE

    def build(self):
        self.quantity = Choices(self, list(thermo.QUANTITIES), command=self.calculate)
        self.quantity.grid(sticky="ew", pady=(0, 4))
        sides, self.sides = self.equation(self, "CH4(g) + 2 O2(g)", "CO2(g) + 2 H2O(l)")
        sides.grid(sticky="ew")
        self.note("Add the state, like H2O(l) or H2O(g): the values differ. Coefficients are worked out if you leave them "
                  "out. Type over any value to use your own.").grid(sticky="ew", pady=4)
        self.holder = tk.Frame(self, bg=WHITE)
        self.holder.grid(sticky="ew")
        self.holder.columnconfigure(0, weight=1)
        self.tables = {}  # one list per quantity, so your own ΔH° values aren't used as S°

    def rows(self):
        quantity = self.quantity.get()
        for name, table in self.tables.items():
            table.grid() if name == quantity else table.grid_remove()
        if quantity not in self.tables:
            table = self.tables[quantity] = ValueRows(self, thermo.QUANTITIES[quantity][1])
            table.grid(in_=self.holder, sticky="ew")
        return self.tables[quantity]

    def calculate(self):
        self.live.cancel()
        quantity, rows = self.quantity.get(), self.rows()
        equation = " -> ".join(e.get() for e in self.sides)
        try:
            found = thermo.formation(equation, quantity, rows.typed)
        except ValueError as exc:
            self.problem(exc)
            return
        # the same substance on both sides shares one box
        seen, lines = set(), []
        for r in found.rows:
            if r.raw in seen:
                continue
            seen.add(r.raw)
            label = f"{'Reactant' if r.sign < 0 else 'Product'}  {r.coefficient} × {r.species.text}"
            lines.append((r.raw, label, r.table, r.value, r.note if r.table != r.value or r.note else "from the table",
                          r.problem, r.options))
        rows.fill(lines, self.choose)
        if found.missing:
            self.show("", "Still needed: " + "; ".join(found.missing))
            return
        self.show(found.answer, found.verdict.capitalize(), (*found.steps, *found.notes))

    def load_example(self, raw):
        for table in self.tables.values():
            table.destroy()
        self.tables = {}  # your own values go too
        for box, text in zip(self.sides, raw["eq"][0]):
            box.var.set(text)
        self.quantity.set(raw["quantity"][0])
        self.calculate()

    def choose(self, name, label):
        """Write the chosen state into the equation."""
        for box in self.sides:
            box.var.set(thermo.with_state(box.get(), name, label))
        self.calculate()


class BondCard(AnswerCard):
    source = thermo.BOND_SOURCE
    WAYS = ("Count them from a reaction", "Type the bonds")
    REACTION = ("CH4 + 2 O2", "CO2 + 2 H2O")
    example_start = f"Reaction: {' → '.join(REACTION)}"  # the same example, for the first of the two ways

    def build(self):
        self.way = Choices(self, self.WAYS, command=self.switch)
        self.way.grid(sticky="ew", pady=(0, 4))
        self.reaction = tk.Frame(self, bg=WHITE)
        self.reaction.grid(sticky="ew")
        self.reaction.columnconfigure(0, weight=1)
        sides, self.sides = self.equation(self.reaction, *self.REACTION)
        sides.grid(sticky="ew")
        self.note("Use common formulas like CH4, or SMILES for anything else, like CCO for ethanol.",
                  self.reaction).grid(sticky="ew", pady=4)
        self.lists = tk.Frame(self, bg=WHITE)
        self.lists.grid(sticky="ew")
        self.lists.columnconfigure(0, weight=1)
        self.bonds = []
        for name, text in (("Bonds broken", "4 C-H + 2 O=O"), ("Bonds formed", "2 C=O + 4 O-H")):
            tk.Label(self.lists, text=name, bg=WHITE, fg=MUTED).grid(sticky="w")
            self.bonds.append(self.entry(self.lists, text))
            self.bonds[-1].grid(sticky="ew")
        self.note("Use - for a single bond, = for a double and # for a triple.", self.lists).grid(sticky="ew", pady=4)
        self.values = ValueRows(self, "kJ/mol")
        self.values.grid(sticky="ew")
        self.lists.grid_remove()  # only now: a hidden row's place is given to the next widget

    def load_example(self, raw):
        """Fills in both ways, and stays on the one that is open."""
        for box, text in zip((*self.sides, *self.bonds), (*self.REACTION, raw["broken"][0], raw["formed"][0])):
            box.var.set(text)
        self.values.typed, self.values.shape = {}, None
        self.calculate()

    def switch(self):
        typed = self.way.get() == self.WAYS[1]
        for frame, wanted in ((self.lists, typed), (self.reaction, not typed)):
            frame.grid() if wanted else frame.grid_remove()
        self.calculate()

    def calculate(self):
        self.live.cancel()
        balanced, notes = "", ()
        try:
            if self.way.get() == self.WAYS[1]:
                broken, formed = (thermo.read_bonds(e.get()) for e in self.bonds)
            else:
                broken, formed, balanced, notes = thermo.count_bonds(*(e.get() for e in self.sides))
            found = thermo.bond_energy(broken, formed, self.values.typed, balanced, notes)
        except ValueError as exc:
            self.problem(exc)
            return
        lines = []
        for r in found.rows:
            counts = ", ".join(f"{n} {word}" for n, word in ((r.broken, "broken"), (r.formed, "formed")) if n)
            lines.append((r.bond, f"{r.bond}   {counts}", r.table, r.value, r.note or "from the table", r.problem, ()))
        self.values.fill(lines)
        if found.missing:
            self.show("", "Still needed: " + "; ".join(found.missing))
            return
        self.show(found.answer, found.verdict.capitalize(), (*found.steps, *found.notes))


class HessCard(AnswerCard):
    EXAMPLE = (("C + O2 -> CO2", "-393.5"), ("H2 + 1/2 O2 -> H2O(l)", "-285.8"), ("CH4 + 2 O2 -> CO2 + 2 H2O(l)", "-890.3"))

    def build(self):
        self.note("Type each reaction with the coefficients its ΔH goes with. Reactions are reversed and multiplied for you.").grid(
            sticky="ew", pady=(0, 4))
        self.list = tk.Frame(self, bg=WHITE)
        self.list.grid(sticky="ew")
        self.list.columnconfigure(0, weight=1)
        self.given = []  # (frame, number label, equation box, ΔH box, remove button)
        for equation, dh in self.EXAMPLE:
            self.add(equation, dh, False)
        actions = self.actions = Flow(self)
        actions.grid(sticky="ew", pady=4)
        self.more = ttk.Button(actions, text="Add a reaction", command=self.add, takefocus=False)
        self.clear = ttk.Button(actions, text="Clear all", command=self.clear_all, takefocus=False)
        actions.arrange()
        frame = tk.Frame(self, bg=ACTIVE, padx=6, pady=4)
        frame.grid(sticky="ew")
        frame.columnconfigure(0, weight=1)
        tk.Label(frame, text="Target", bg=ACTIVE, fg=PURPLE, font=font(10, "bold")).grid(sticky="w")
        self.target = self.entry(frame, "C + 2 H2 -> CH4")
        self.target.grid(sticky="ew")

    def add(self, equation="", dh="", update=True):
        row = tk.Frame(self.list, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=6, pady=4)
        row.grid(sticky="ew", pady=2)
        row.columnconfigure(0, weight=1)
        number = hug(tk.Label(row, bg=CARD, fg=MUTED, anchor="w", justify=tk.LEFT))
        number.grid(row=0, column=0, sticky="ew")
        remove = ttk.Button(row, text="Remove", style="Small.TButton", takefocus=False, command=lambda: self.remove(row))
        remove.grid(row=0, column=1, sticky="e")
        box = self.entry(row, equation)
        box.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(2, 4))
        heat = tk.Frame(row, bg=CARD)
        heat.grid(row=2, column=0, columnspan=2, sticky="w")
        tk.Label(heat, text="ΔH =", bg=CARD, fg=INK).pack(side=tk.LEFT)
        value = self.entry(heat, dh)
        value.pack(side=tk.LEFT, padx=4)
        tk.Label(heat, text="kJ", bg=CARD, fg=MUTED).pack(side=tk.LEFT)
        self.given.append((row, number, box, value, remove))
        self.renumber()
        if update:
            self.calculate()

    def remove(self, row):
        self.given = [g for g in self.given if g[0] is not row]
        row.destroy()
        self.renumber()
        self.calculate()

    def load_example(self, raw):
        for row, *_ in self.given:
            row.destroy()
        self.given = []
        for part in raw["given"][0].split(";"):
            equation, _, dh = part.rpartition(":")
            self.add(equation.strip(), dh.strip(), False)
        self.target.var.set(" -> ".join(raw["eq"][0]))
        self.calculate()

    def clear_all(self):
        for row, *_ in self.given:
            row.destroy()
        self.given = []
        self.add(update=False)
        self.add(update=False)
        self.target.var.set("")
        self.calculate()

    def renumber(self):
        for n, (_, number, _, _, remove) in enumerate(self.given, 1):
            number.config(text=f"Reaction {n}")
            remove.grid() if len(self.given) > 1 else remove.grid_remove()
        if hasattr(self, "more"):
            self.more.state(["disabled" if len(self.given) >= thermo.MOST_STEPS else "!disabled"])

    def calculate(self):
        self.live.cancel()
        used = [(box.get(), value.get()) for _, _, box, value, _ in self.given]
        filled = [i for i, (equation, dh) in enumerate(used) if equation.strip() or dh.strip()]
        for _, number, *_ in self.given:
            number.config(fg=MUTED)
        if not filled or not self.target.get().strip():
            self.problem("Type the reactions you have and the target you want.", False)
            return
        try:
            if filled != list(range(len(filled))):
                raise ValueError("Fill in the reactions from the top, or remove the empty ones.")
            found = thermo.hess([used[i] for i in filled], self.target.get())
        except ValueError as exc:
            self.problem(exc)
            return
        for (_, number, *_), m in zip(self.given, found.multipliers):
            how = "not needed" if not m else " and ".join(filter(None, (
                "reversed" if m < 0 else "", f"× {abs(m)}" if abs(m) != 1 else ""))) or "as written"
            number.config(text=f"{number.cget('text').split(':')[0]}: {how}", fg=MUTED if not m else PURPLE)
        self.show(found.answer, found.verdict.capitalize(), (*found.steps, *found.notes))
