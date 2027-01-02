"""Pick two half-reactions from the table of reduction potentials. Maths lives in engines/redox.py."""
import tkinter as tk
from tkinter import ttk

from engines import redox
from ui.theme import (ACTIVE, ACTIVE_EDGE, CARD, EDGE, ERROR, INK, MUTED, PURPLE, SUCCESS, UI_FONT, WARN, WHITE, apply_theme,
                      font)
from ui.widgets.flow import Choices, Flow
from ui.widgets.fraction_card import Work

ROLES = ("Higher E° is the cathode", "1 is the cathode", "2 is the cathode")


class CellCard(tk.Frame):
    def __init__(self, parent, describe, work_lines, to_nernst):
        """describe: Cell -> answer text. work_lines: steps -> Work lines. to_nernst: called with (E°, n)."""
        super().__init__(parent, bg=WHITE)
        apply_theme(self)
        self.describe, self.work_lines, self.to_nernst = describe, work_lines, to_nernst
        self.columnconfigure(0, weight=1)
        self.picked = [redox.find("Cu^2+ + 2 e- -> Cu"), redox.find("Zn^2+ + 2 e- -> Zn")]
        self.result = None

        self.slot = tk.IntVar(self, 0)  # which of the two the next click in the table fills
        self.rows = []
        for i in range(2):
            row = tk.Frame(self, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=6, pady=4)
            row.grid(sticky="ew", pady=2)
            row.columnconfigure(1, weight=1)
            ttk.Radiobutton(row, text=f"Half-reaction {i + 1}", value=i, variable=self.slot, command=self.light,
                            style="Seg.Toolbutton", takefocus=False).grid(row=0, column=0, sticky="w")
            volts = tk.Label(row, bg=CARD, fg=PURPLE, font=font(10, "bold"))
            volts.grid(row=0, column=1, sticky="e")
            text = self.wrapping(tk.Label(row, bg=CARD, fg=INK, font=UI_FONT, anchor="w", justify=tk.LEFT))
            text.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(4, 0))
            self.rows.append((row, text, volts))

        self.hint = self.wrapping(tk.Label(self, bg=WHITE, fg=MUTED, anchor="w", justify=tk.LEFT))
        self.hint.grid(sticky="ew", pady=(6, 2))
        self.query = tk.StringVar(self)
        self.search = tk.Entry(self, textvariable=self.query, font=UI_FONT, width=10, relief=tk.FLAT, bd=4, bg=WHITE, fg=INK,
                               highlightthickness=1, highlightbackground=EDGE, highlightcolor=PURPLE)
        self.search.grid(sticky="ew")
        self.query.trace_add("write", lambda *_a: self.fill())
        self.search.bind("<Return>", lambda _e: self.shown and self.pick(self.shown[0]))

        holder = tk.Frame(self, bg=WHITE)
        holder.grid(sticky="ew", pady=4)
        holder.columnconfigure(0, weight=1)
        self.table = ttk.Treeview(holder, show="headings", height=7, columns=("half", "e0"), selectmode="browse")
        self.table.heading("half", text="Reduction half-reaction", anchor="w")
        self.table.heading("e0", text="E°")
        self.table.column("half", width=200, minwidth=120, anchor="w")
        self.table.column("e0", width=86, minwidth=86, stretch=False, anchor="e")
        self.table.tag_configure("odd", background=CARD)
        self.table.tag_configure("picked", background=ACTIVE, foreground=PURPLE)
        bar = ttk.Scrollbar(holder, orient=tk.VERTICAL, command=self.table.yview)
        self.table.config(yscrollcommand=bar.set)
        self.table.grid(row=0, column=0, sticky="ew")
        bar.grid(row=0, column=1, sticky="ns")
        self.table.bind("<<TreeviewSelect>>", self.chosen)
        for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.table.bind(event, self.wheel)

        self.role = Choices(self, ROLES, command=self.calculate)
        self.role.grid(sticky="ew", pady=(4, 6))
        box = tk.Frame(self, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=8)
        box.grid(sticky="ew")
        box.columnconfigure(0, weight=1)
        self.verdict = self.wrapping(tk.Label(box, bg=CARD, font=font(12, "bold"), anchor="w", justify=tk.LEFT))
        self.verdict.grid(sticky="ew")
        self.answer = self.wrapping(tk.Label(box, bg=CARD, fg=PURPLE, font=font(11, "bold"), anchor="w", justify=tk.LEFT))
        self.answer.grid(sticky="ew")
        actions = self.actions = Flow(self)
        actions.grid(sticky="ew", pady=6)
        self.send = ttk.Button(actions, text="Use E° and n in Nernst →", command=self.nernst, style="Primary.TButton",
                               takefocus=False)
        self.copy = ttk.Button(actions, text="Copy", command=self.copy_answer, takefocus=False)
        actions.arrange()
        self.work = Work(self)
        self.work.grid(sticky="ew")
        self.source = self.wrapping(tk.Label(self, text=f"E° values: {redox.SOURCE}.", bg=WHITE, fg=MUTED, font=font(9),
                                             anchor="w", justify=tk.LEFT))
        self.source.grid(sticky="ew", pady=(6, 0))
        self.fill()
        self.calculate()

    @staticmethod
    def wrapping(label):
        """Keep the label's lines as wide as the label is."""
        label.bind("<Configure>", lambda e: label.config(wraplength=max(120, e.width - 4)), add="+")
        return label

    def wheel(self, event):
        """Scroll the table and not the page behind it."""
        self.table.yview_scroll(-1 if event.num == 4 or event.delta > 0 else 1, "units")
        return "break"

    def fill(self):
        self.shown = redox.search(self.query.get())
        self.table.delete(*self.table.get_children())
        for n, row in enumerate(self.shown):
            tag = "picked" if row in self.picked else "odd" if n % 2 else ""
            self.table.insert("", tk.END, iid=row.text, values=(row.text, row.volts), tags=(tag,) if tag else ())
        self.light()

    def light(self):
        """Mark the half-reaction that the next click will replace."""
        for i, (row, text, volts) in enumerate(self.rows):
            row.config(highlightbackground=ACTIVE_EDGE if i == self.slot.get() else EDGE)
            text.config(text=self.picked[i].text)
            volts.config(text=self.picked[i].volts)
        self.hint.config(text=f"Click a row to use it as half-reaction {self.slot.get() + 1}. "
                              f"Search by symbol, ion or name, like Fe, MnO4 or silver." if self.shown else
                         "Nothing in the table matches. Try a symbol, an ion or a name, like Fe, MnO4 or silver.")

    def chosen(self, _event=None):
        picked = self.table.selection()
        if picked:
            self.table.selection_remove(*picked)  # so the same row can be clicked again
            self.pick(redox.find(picked[0]))

    def pick(self, row):
        at = self.slot.get()
        self.picked[at] = row
        self.slot.set(1 - at)
        top = self.table.yview()[0]
        self.fill()
        self.table.yview_moveto(top)
        self.calculate()

    def calculate(self):
        try:
            self.result = redox.cell(*self.picked, ROLES.index(self.role.get()))
        except ValueError as exc:
            self.result = None
            self.verdict.config(text=f"⚠ {exc}", fg=ERROR)
            self.answer.config(text="")
            self.send.state(["disabled"])
            self.work.grid_remove()
            return
        found = self.result
        words = {"spontaneous": ("Spontaneous: a galvanic cell", SUCCESS), "at equilibrium": ("At equilibrium", INK),
                 "nonspontaneous": ("Not spontaneous: needs a power supply", WARN)}[found.verdict]
        self.verdict.config(text=words[0], fg=words[1])
        self.answer.config(text=self.describe(found))
        self.send.state(["!disabled"])
        self.work.set(self.work_lines([*found.steps, *found.notes, f"Conclusion: {found.verdict}"]))
        self.work.grid()

    def load_example(self, raw):
        self.picked = [redox.find(raw[key][0]) for key in ("a", "b")]
        self.slot.set(0)
        self.role.set(ROLES[0])
        self.query.set("")  # fills the table again
        self.calculate()

    def nernst(self):
        if self.result:
            self.to_nernst(self.result.e_cell, self.result.n)

    def copy_answer(self):
        self.clipboard_clear()
        self.clipboard_append(f"{self.verdict.cget('text')}\n{self.answer.cget('text')}".strip())
