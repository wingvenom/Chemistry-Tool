"""ICE table laid out as on paper. Maths lives in engines/."""
import tkinter as tk
from tkinter import ttk

from engines import calc_engine as ce
from ui.panels.widgets import Debounce, hug
from ui.theme import (BAR, CARD, EDGE, ERROR, ERROR_BG, INK, MUTED, PURPLE, UI_FONT, WHITE, apply_theme,
                      font)
from ui.widgets.fraction_card import Work

BAD, BAD_BG = ERROR, ERROR_BG


class IceTable(tk.Frame):
    def __init__(self, parent):
        super().__init__(parent, bg=WHITE)
        apply_theme(self)
        self.columnconfigure(0, weight=1)
        self.live = Debounce(self, lambda: self.calculate(strict=False))
        self.k_left = False
        top = tk.Frame(self, bg=WHITE)
        top.grid(sticky="ew")
        top.columnconfigure((0, 2), weight=1, uniform="side")
        self.sides = []
        for col, name, example in ((0, "Reactants", "H2(g) + I2(g)"), (2, "Products", "HI(g)")):
            tk.Label(top, text=name, bg=WHITE, fg=MUTED).grid(row=0, column=col, sticky="w")
            e = self.entry(top)
            e.insert(0, example)
            e.grid(row=1, column=col, sticky="ew")
            e.bind("<KeyRelease>", lambda _e: self.build())
            self.sides.append(e)
        tk.Label(top, text="→", bg=WHITE, fg=PURPLE, font=font(18)).grid(row=1, column=1, padx=6)
        hug(tk.Label(self, text="Add (g), (aq), (s) or (l). Fill in initial values (blank = 0), then give K, or one "
                     "equilibrium value to find K.", bg=WHITE, fg=MUTED, anchor="w",
                     justify=tk.LEFT)).grid(sticky="ew", pady=4)
        # the table scrolls sideways when a reaction has many species
        self.view = tk.Canvas(self, bg=WHITE, highlightthickness=0, height=170, width=100)
        self.view.grid(sticky="ew")
        bar = ttk.Scrollbar(self, orient=tk.HORIZONTAL, command=self.view.xview)
        bar.grid(sticky="ew")
        self.view.config(xscrollcommand=bar.set)
        self.grid_frame = tk.Frame(self.view, bg=EDGE)  # the background shows through as grid lines
        self.view.create_window(0, 0, window=self.grid_frame, anchor="nw")
        self.grid_frame.bind("<Configure>", lambda _e: self.view.config(
            scrollregion=self.view.bbox("all"), height=self.grid_frame.winfo_reqheight()))
        below = tk.Frame(self, bg=WHITE)
        below.grid(sticky="ew", pady=6)
        tk.Label(below, text="K =", bg=WHITE, fg=PURPLE, font=font(14, "bold")).pack(side=tk.LEFT)
        self.k = self.entry(below)
        self.k.pack(side=tk.LEFT, padx=6)
        self.k.bind("<FocusOut>", lambda _e: (setattr(self, "k_left", True), self.live()))
        self.message = hug(tk.Label(self, bg=CARD, fg=INK, justify=tk.LEFT, anchor="w",
                                    font=UI_FONT, padx=10, pady=8))
        self.message.grid(sticky="ew")
        self.work = Work(self)
        self.work.grid(sticky="ew", pady=4)
        self.work.grid_remove()
        self.columns, self.initial, self.final, self.shown = [], {}, {}, {}
        self.build()

    def entry(self, parent):
        e = tk.Entry(parent, font=UI_FONT, width=10, justify=tk.CENTER, relief=tk.FLAT,
                     bd=4, fg=INK, highlightthickness=1, highlightbackground=EDGE, highlightcolor=PURPLE)
        e.var = tk.StringVar(e)
        e.config(textvariable=e.var)
        e.var.trace_add("write", self.live)
        e.bind("<Return>", lambda _e: self.calculate())
        return e

    def load_example(self, raw):
        for side, text in zip(self.sides, raw["eq"][0]):
            side.var.set(text)
        self.build()
        start = dict(part.strip().split("=") for part in raw["initial"][0].split(","))
        for species, box in self.initial.items():
            box.var.set(start.get(species.partition("(")[0], ""))
        for box in self.final.values():
            box.var.set("")
        self.k.var.set(raw["k"][0])
        self.calculate()

    def cell(self, row, column, bg=WHITE):
        frame = tk.Frame(self.grid_frame, bg=bg, padx=6, pady=5)
        frame.grid(row=row, column=column, sticky="nsew", padx=1, pady=1)
        return frame

    def build(self):
        """Redraw the columns when the reaction changes; typed values stay with their species."""
        try:
            columns = ce.ice_columns(self.sides[0].get(), self.sides[1].get())
        except ValueError as exc:
            self.message.config(text=f"Finish the reaction: {exc}", fg=INK)
            return
        if columns == self.columns:
            return
        keep = [{s: e.get() for s, e in boxes.items()} for boxes in (self.initial, self.final)]
        self.columns, self.initial, self.final, self.shown = columns, {}, {}, {}
        for child in self.grid_frame.winfo_children():
            child.destroy()
        for row, name in enumerate(("", "Initial (M)", "Change (M)", "Equilibrium (M)")):
            tk.Label(self.cell(row, 0, BAR), text=name, bg=BAR, fg=INK,
                     font=font(11, "bold")).pack(expand=True)
        for i, c in enumerate(columns, 1):
            title = (f"{c.coefficient} " if c.coefficient > 1 else "") + c.species
            tk.Label(self.cell(0, i, BAR), text=title, bg=BAR, fg=PURPLE,
                     font=font(12, "bold")).pack(expand=True)
            change = tk.Label(self.cell(2, i, CARD), text=c.change, bg=CARD, fg=INK, font=UI_FONT)
            change.pack(expand=True)
            if not c.in_k:
                for row in (1, 3):
                    tk.Label(self.cell(row, i), text="not in K", bg=WHITE, fg=MUTED).pack(expand=True)
                continue
            for row, boxes, old in ((1, self.initial, keep[0]), (3, self.final, keep[1])):
                frame = self.cell(row, i)
                box = self.entry(frame)
                box.insert(0, old.get(c.species, ""))
                box.pack()
                box.bind("<KeyRelease>", lambda _e: self.preview())
                boxes[c.species] = box
            result = tk.Label(self.final[c.species].master, bg=WHITE, fg=PURPLE, font=font(11, "bold"))
            result.pack()
            self.shown[c.species] = (change, result)
        self.preview()

    def preview(self):
        """Show the algebra, for example 1 − x, before solving."""
        for c in self.columns:
            if c.species in self.shown:
                change, result = self.shown[c.species]
                change.config(text=c.change)
                result.config(text=f"{self.initial[c.species].get().strip() or 0} {c.change[0]} {c.change[1:]}")
        self.message.config(text="x is the change for a coefficient of 1.", fg=INK)
        self.work.grid_remove()

    def calculate(self, strict=True):
        self.live.cancel()
        self.build()
        result = ce.ice_problem(self.sides[0].get(), self.sides[1].get(),
                                {s: e.get() for s, e in self.initial.items()},
                                {s: e.get() for s, e in self.final.items()}, self.k.get())
        boxes = {("I", s): e for s, e in self.initial.items()}
        boxes.update({("E", s): e for s, e in self.final.items()})
        boxes[("K", "")] = self.k
        for tag, box in boxes.items():
            # a missing K is only flagged once you have left the box or pressed Enter
            red = tag in result.bad and (strict or bool(box.get().strip()) or (tag[0] == "K" and self.k_left))
            box.config(bg=BAD_BG if red else WHITE, highlightbackground=BAD if red else EDGE)
        self.preview()
        if result.error:
            self.message.config(text=f"⚠ {result.error}", fg=BAD if strict else INK)
            return
        for species, (change, shown) in self.shown.items():
            change.config(text=f"{change.cget('text')} = {result.change[species]}")
            shown.config(text=f"= {result.equilibrium[species]}")
        self.message.config(text=f"K = {result.k}", fg=PURPLE)
        self.work.set(result.work)
        self.work.grid()
