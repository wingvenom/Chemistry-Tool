"""Fill-in-the-boxes fraction: target = numerator / denominator. Maths lives in engines/."""
import tkinter as tk
from tkinter import ttk

from engines import calc_engine as ce
from ui.theme import (ACTIVE, BAR, CARD, EDGE, ERROR, ERROR_BG, HOVER, INK, MUTED, PURPLE, UI_FONT, WHITE,
                      apply_theme, font)
from ui.panels.widgets import squeeze
from ui.widgets.flow import Choices, fit

BAD, BAD_BG = ERROR, ERROR_BG


def word(parent, text, bg, fg, size=13):
    return tk.Label(parent, text=text, bg=bg, fg=fg, font=font(size, "bold"))


def render_tokens(parent, tokens, bg, leaf=None, slots=(), size=13):
    """Pack tokens left to right. "[ a | b ]" is a stacked fraction and "//" starts a new line."""
    colour = INK if bg == WHITE else PURPLE
    if "//" in tokens:
        line = []
        for token in [*tokens, "//"]:
            if token != "//":
                line.append(token)
                continue
            row = tk.Frame(parent, bg=bg)
            row.pack(side=tk.TOP)
            render_tokens(row, line, bg, leaf, slots, size)
            line = []
        return
    i = 0
    while i < len(tokens):
        token = tokens[i]
        if tokens[i:i + 2] in (["^", "2"], ["^", "3"]):
            word(parent, {"2": "²", "3": "³"}[tokens[i + 1]], bg, colour, size).pack(side=tk.LEFT, anchor="n")
            i += 2
            continue
        if token == "[":
            depth, bar, j = 1, None, i
            while depth:
                j += 1
                depth += {"[": 1, "]": -1}.get(tokens[j], 0)
                if tokens[j] == "|" and depth == 1:
                    bar = j
            stack = tk.Frame(parent, bg=bg)
            stack.pack(side=tk.LEFT, padx=2)
            for part in (tokens[i + 1:bar], None, tokens[bar + 1:j]):
                if part is None:
                    tk.Frame(stack, bg=INK, height=2).pack(fill=tk.X, pady=2)
                    continue
                row = tk.Frame(stack, bg=bg)
                row.pack()
                render_tokens(row, part, bg, leaf, slots, size)
            i = j
        elif leaf and token in slots:
            leaf(parent, token).pack(side=tk.LEFT)
        else:
            word(parent, token, bg, colour, size).pack(side=tk.LEFT, padx=1)
        i += 1


class Work(tk.Frame):
    """"Show your work", laid out like the cards. Long lines scroll sideways."""

    def __init__(self, parent):
        super().__init__(parent, bg=CARD, highlightthickness=1, highlightbackground=EDGE)
        apply_theme(self)
        self.columnconfigure(0, weight=1)
        self.view = tk.Canvas(self, bg=CARD, highlightthickness=0, width=100, height=10)
        self.view.grid(row=0, column=0, sticky="ew")
        self.bar = ttk.Scrollbar(self, orient=tk.HORIZONTAL, command=self.view.xview)
        self.view.config(xscrollcommand=self.bar.set)
        self.body = tk.Frame(self.view, bg=CARD, padx=10, pady=6)
        self.view.create_window(0, 0, window=self.body, anchor="nw")
        self.body.bind("<Configure>", self.fit)
        self.view.bind("<Configure>", self.fit)
        self.text = ""

    def fit(self, _event=None):
        room = max(160, self.view.winfo_width() - 48)
        for label in self.body.winfo_children():  # sentences wrap to the view; only formulas scroll sideways
            if label.winfo_class() == "Label" and self.view.winfo_width() > 1 and int(str(label.cget("wraplength"))) != room:
                label.config(wraplength=room)
        width, height = self.body.winfo_reqwidth(), self.body.winfo_reqheight()
        self.view.config(scrollregion=(0, 0, width, height), height=height)
        if width > self.view.winfo_width() > 1:
            self.bar.grid(row=1, column=0, sticky="ew")
        else:
            self.bar.grid_remove()

    def set(self, lines):
        """lines: ("head", text), ("text", text) or ("eq", tokens)."""
        for child in self.body.winfo_children():
            child.destroy()
        for kind, value in lines:
            if kind == "eq":
                row = tk.Frame(self.body, bg=CARD)
                row.pack(anchor="w", padx=12, pady=3)
                render_tokens(row, list(value), CARD, size=12)
            else:
                head = kind == "head"
                tk.Label(self.body, text=value, bg=CARD, fg=PURPLE if head else INK, justify=tk.LEFT,
                         font=font(11, "bold") if head else UI_FONT, wraplength=440).pack(
                    anchor="w", padx=0 if head else 12, pady=(6, 0) if head else 0)
        self.text = "\n".join(v if k != "eq" else " ".join(v) for k, v in lines)


class FractionCard(tk.Frame):
    def __init__(self, parent, formula="solution_prep"):
        super().__init__(parent, bg=WHITE)
        apply_theme(self)
        self.columnconfigure(0, weight=1)
        self.header = tk.Frame(self, bg=CARD, pady=8)
        self.header.grid(sticky="ew")
        tk.Label(self, text="Click a box’s name to solve for it.", bg=WHITE,
                 fg=MUTED).grid(sticky="w", pady=4)
        self.presets = Choices(self, command=self.use_preset)
        self.presets.grid(sticky="ew", pady=(0, 4))
        self.stage = tk.Frame(self, bg=WHITE, highlightthickness=1, highlightbackground=EDGE,
                              padx=12, pady=12)
        self.stage.grid(sticky="ew")
        self.message = tk.Label(self, bg=CARD, fg=INK, justify=tk.LEFT, anchor="w", font=UI_FONT,
                                padx=10, pady=8)
        self.message.grid(sticky="ew", pady=(8, 0))
        self.work = Work(self)
        self.work.grid(sticky="ew", pady=(8, 0))
        self.work.grid_remove()
        self.bind("<Configure>", lambda e: self.fit(e.width))
        self.fitted = None
        self.set_formula(formula)

    def set_formula(self, formula):
        self.formula = formula
        self.slots = {slot["key"]: slot for slot in ce.FORMULAS[formula]["slots"]}
        self.text, self.unit = {}, {}
        for key, slot in self.slots.items():
            self.text[key] = tk.StringVar(self, slot["default"])
            self.unit[key] = tk.StringVar(self, next(iter(slot["units"])))
            for var in (self.text[key], self.unit[key]):
                var.trace_add("write", lambda *_a, k=key: self.changed(k))
        self.set_target(ce.targets(formula)[0])
        names = list(ce.FORMULAS[formula].get("presets", ()))
        self.presets.set_values(names)
        self.presets.grid() if names else self.presets.grid_remove()
        self.presets.set("")  # nothing is filled in until a button is pressed

    def use_preset(self):
        """Fill the boxes that go with the chosen preset, such as a gas's a and b."""
        for key, value in ce.FORMULAS[self.formula]["presets"][self.presets.get()].items():
            if key != self.target:
                self.text[key].set(str(value))

    def load_example(self, raw, target):
        """Fill every box. raw: {slot key: (text, unit)}; a box that isn't in it goes back to its starting value."""
        for key, slot in self.slots.items():
            text, unit = raw.get(key, (slot["default"], next(iter(slot["units"]))))
            self.unit[key].set(unit)
            self.text[key].set(text)
        self.presets.set("")
        self.set_target(target)

    def set_target(self, target):
        """Rebuild the fraction with `target` alone on the left."""
        self.target, self.fitted = target, None
        for child in (*self.stage.winfo_children(), *self.header.winfo_children()):
            child.destroy()
        self.boxes, self.copies = {}, {}  # a variable can appear in more than one place
        self.touched = set()
        tokens = ce.layout(self.formula, target)
        symbolic = self.symbolic = tk.Frame(self.header, bg=CARD)
        symbolic.pack()
        wrapped = target in ce.FORMULAS[self.formula].get("wrap", ())
        head = ["ln(", target, ")"] if wrapped else [target]
        self.render(symbolic, [*head, "=", *tokens], CARD,
                    lambda parent, key: self.word(parent, self.slots[key]["symbol"], CARD, PURPLE))
        for note in ce.constants_used(self.formula):
            tk.Label(self.header, text=note, bg=CARD, fg=INK, wraplength=480).pack()
        self.left = tk.Frame(self.stage, bg=WHITE)
        self.equals = tk.Label(self.stage, text="=", bg=WHITE, fg=PURPLE, font=font(20, "bold"))
        self.right = tk.Frame(self.stage, bg=WHITE)
        if wrapped:
            self.word(self.left, "ln(", WHITE, INK).pack(side=tk.LEFT)
        self.slot(self.left, target).pack(side=tk.LEFT)
        if wrapped:
            self.word(self.left, ")", WHITE, INK).pack(side=tk.LEFT)
        self.render(self.right, tokens, WHITE, self.slot)
        self.wide = None
        self.fit(self.winfo_width())
        self.update_result()

    def word(self, parent, text, bg, fg):
        return word(parent, text, bg, fg)

    def render(self, parent, tokens, bg, leaf):
        render_tokens(parent, tokens, bg, leaf, self.slots)

    def slot(self, parent, key):
        symbol, units = self.slots[key]["symbol"], self.slots[key]["units"]
        solved = key == self.target
        frame = tk.Frame(parent, bg=WHITE)
        name = tk.Button(frame, text=symbol, relief=tk.FLAT, bd=0, highlightthickness=0,
                         bg=ACTIVE if solved else BAR, fg=PURPLE if solved else INK,
                         activebackground=HOVER, pady=3, padx=4)
        if key in ce.targets(self.formula):
            name.config(command=lambda: self.set_target(key), cursor="hand2")
        name.pack(fill=tk.X)
        shown = tk.StringVar(self) if solved else self.text[key]
        box = tk.Entry(frame, textvariable=shown, width=10 if solved else 7, justify=tk.CENTER, font=UI_FONT, relief=tk.FLAT,
                       highlightthickness=1, highlightbackground=PURPLE if solved else EDGE,
                       fg=INK, highlightcolor=PURPLE, readonlybackground=CARD)
        if solved:
            box.config(state="readonly")
            box.output = shown
        box.pack(fill=tk.X, ipady=4, pady=2)
        box.bind("<Return>", lambda _e: self.update_result(strict=True))
        if not solved:
            box.bind("<FocusOut>", lambda _e: self.leave(key))
        if len(units) > 1:
            fit(ttk.Combobox(frame, textvariable=self.unit[key], values=list(units), state="readonly")).pack()
        else:
            tk.Label(frame, text=next(iter(units)) or " ", bg=WHITE, fg=MUTED).pack()
        self.boxes[key] = box
        self.copies.setdefault(key, []).append(box)
        return frame

    def fit(self, width):
        """Put the result on its own line when the card is too narrow for one row, then shrink what still sticks out."""
        if width > 1 and (width, self.target, self.formula) != self.fitted:
            self.fitted = width, self.target, self.formula
            squeeze(self.right, width - 40)
            squeeze(self.symbolic, width - 8)
            for note in self.header.winfo_children()[1:]:
                note.config(wraplength=max(120, width - 16))
        needed = self.left.winfo_reqwidth() + self.right.winfo_reqwidth() + 70
        wide = width <= 1 or needed <= width
        self.message.config(wraplength=max(220, width - 30))
        if wide == self.wide:
            return
        self.wide = wide
        for widget in (self.left, self.equals, self.right):
            widget.grid_forget()
        self.stage.columnconfigure(2, weight=1 if wide else 0)
        self.stage.columnconfigure(0, weight=0 if wide else 1)
        if wide:
            self.left.grid(row=0, column=0)
            self.equals.grid(row=0, column=1, padx=8)
            self.right.grid(row=0, column=2, sticky="ew")
        else:
            self.left.grid(row=0, column=0)
            self.equals.grid(row=1, column=0)
            self.right.grid(row=2, column=0, sticky="ew")

    def changed(self, key):
        if key in self.boxes:
            self.update_result()

    def leave(self, key):
        """A box visited and left empty counts as missing."""
        self.touched.add(key)
        self.update_result()

    def update_result(self, strict=False):
        """Live while typing; `strict` also marks the empty boxes red."""
        raw = {k: (self.text[k].get(), self.unit[k].get()) for k in self.text}
        result = ce.solve_formula(self.formula, self.target, raw)
        if result.work:  # formatted working replaces the one-line message
            self.work.set(result.work)
            self.work.grid()
            self.message.grid_remove()
        else:
            self.work.grid_remove()
            self.message.grid()
        names = {k: s["symbol"] for k, s in self.slots.items()}
        for key, box in ((k, b) for k, boxes in self.copies.items() for b in boxes):
            if key != self.target:
                why = result.bad.get(key)
                red = why is not None and (strict or why != "missing" or key in self.touched)
                box.config(bg=BAD_BG if red else WHITE, highlightbackground=BAD if red else EDGE)
        self.boxes[self.target].output.set(result.rounded)
        if result.error:
            self.message.config(text=f"⚠ {result.error}", fg=BAD)
        elif result.bad:
            wrong = [f"{names[k]} {why}" for k, why in result.bad.items() if strict or why != "missing"]
            waiting = ", ".join(names[k] for k in result.bad)
            self.message.config(text="⚠ " + "; ".join(wrong) if wrong else f"Fill in: {waiting}",
                                fg=BAD if wrong else INK)
        else:
            self.message.config(text="\n".join(result.steps), fg=INK)


class SolubilityCard(FractionCard):
    example_salt = "CaF2"

    def __init__(self, parent, salt="CaF2"):
        super().__init__(parent, ce.ksp_card(salt))
        for widget in self.grid_slaves():
            widget.grid_configure(row=int(widget.grid_info()["row"]) + 1)
        row = tk.Frame(self, bg=WHITE)
        row.grid(row=0, sticky="w", pady=4)
        tk.Label(row, text="Salt formula", bg=WHITE, fg=INK).pack(side=tk.LEFT)
        self.salt = tk.Entry(row, font=UI_FONT, width=12, relief=tk.FLAT, bd=4, fg=INK, highlightthickness=1,
                             highlightbackground=EDGE, highlightcolor=PURPLE)
        self.salt.insert(0, salt)
        self.salt.pack(side=tk.LEFT, padx=6)
        self.salt.bind("<KeyRelease>", lambda _e: self.use_salt())
        self.ions = tk.Label(row, bg=CARD, fg=PURPLE, padx=8, text=ce.FORMULAS[self.formula]["note"])
        self.ions.pack(side=tk.LEFT)

    def load_example(self, raw, target):
        self.salt.delete(0, tk.END)
        self.salt.insert(0, self.example_salt)
        self.use_salt()
        super().load_example(raw, target)

    def use_salt(self):
        """Switch the equation to match the salt, keeping what has been typed."""
        try:
            formula = ce.ksp_card(self.salt.get().strip())
        except ValueError as exc:
            self.ions.config(text=str(exc), fg=BAD)
            return
        self.ions.config(text=ce.FORMULAS[formula]["note"], fg=PURPLE)
        if formula == self.formula:
            return
        target, kept = self.target, {k: v.get() for k, v in self.text.items()}
        self.set_formula(formula)
        for key, value in kept.items():
            self.text[key].set(value)
        self.set_target(target)
