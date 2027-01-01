"""Fill-in-the-boxes fraction: target = numerator / denominator. Maths lives in engines/."""
import tkinter as tk
from tkinter import ttk

from engines import calc_engine as ce
from ui.panels.widgets import Segmented
from ui.theme import BAR, CARD, EDGE, HOVER, INK, PURPLE, UI_FONT

BAD, BAD_BG, WHITE = "#d11f1f", "#ffe3e3", "#ffffff"


class FractionCard(tk.Frame):
    def __init__(self, parent, formula="solution_prep"):
        super().__init__(parent, bg=WHITE)
        self.columnconfigure(0, weight=1)
        self.header = tk.Frame(self, bg=CARD, pady=8)
        self.header.grid(sticky="ew")
        tk.Label(self, text="Click a box’s name to solve for it.", bg=WHITE,
                 fg="#6b7280").grid(sticky="w", pady=4)
        self.presets = Segmented(self, command=self.use_preset, columns=5)
        self.presets.grid(sticky="ew", pady=(0, 4))
        self.stage = tk.Frame(self, bg=WHITE, highlightthickness=1, highlightbackground=EDGE,
                              padx=10, pady=10)
        self.stage.grid(sticky="ew")
        tk.Button(self, text="Calculate", command=lambda: self.update_result(strict=True),
                  bg=PURPLE, fg=WHITE, activebackground=EDGE, relief=tk.FLAT, padx=16).grid(sticky="e", pady=6)
        self.message = tk.Label(self, bg=CARD, fg=INK, justify=tk.LEFT, anchor="w", font=UI_FONT,
                                padx=10, pady=8)
        self.message.grid(sticky="ew")
        self.bind("<Configure>", lambda e: self.fit(e.width))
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

    def set_target(self, target):
        """Rebuild the fraction with `target` alone on the left."""
        self.target = target
        for child in (*self.stage.winfo_children(), *self.header.winfo_children()):
            child.destroy()
        self.boxes, self.copies = {}, {}  # a variable can appear in more than one place
        tokens = ce.layout(self.formula, target)
        symbolic = tk.Frame(self.header, bg=CARD)
        symbolic.pack()
        wrapped = target in ce.FORMULAS[self.formula].get("wrap", ())
        head = ["ln(", target, ")"] if wrapped else [target]
        self.render(symbolic, [*head, "=", *tokens], CARD,
                    lambda parent, key: self.word(parent, self.slots[key]["symbol"], CARD, PURPLE))
        for note in ce.constants_used(self.formula):
            tk.Label(self.header, text=note, bg=CARD, fg=INK, wraplength=480).pack()
        self.left = tk.Frame(self.stage, bg=WHITE)
        self.equals = tk.Label(self.stage, text="=", bg=WHITE, fg=PURPLE, font=("Helvetica", 20, "bold"))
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
        return tk.Label(parent, text=text, bg=bg, fg=fg, font=("Helvetica", 13, "bold"))

    def render(self, parent, tokens, bg, leaf):
        """Pack layout tokens left to right; "[ a | b ]" becomes a stacked fraction."""
        i = 0
        while i < len(tokens):
            token = tokens[i]
            if tokens[i:i + 2] == ["^", "2"]:
                self.word(parent, "²", bg, INK if bg == WHITE else PURPLE).pack(side=tk.LEFT, anchor="n")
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
                        tk.Frame(stack, bg=INK, height=3).pack(fill=tk.X, pady=3)
                        continue
                    row = tk.Frame(stack, bg=bg)
                    row.pack()
                    self.render(row, part, bg, leaf)
                i = j
            elif token in self.slots:
                leaf(parent, token).pack(side=tk.LEFT)
            else:
                self.word(parent, token, bg, INK if bg == WHITE else PURPLE).pack(side=tk.LEFT, padx=1)
            i += 1

    def slot(self, parent, key):
        symbol, units = self.slots[key]["symbol"], self.slots[key]["units"]
        solved = key == self.target
        frame = tk.Frame(parent, bg=WHITE)
        name = tk.Button(frame, text=symbol, relief=tk.FLAT, bg=HOVER if solved else BAR, fg=INK,
                         activebackground=HOVER, pady=0, padx=2)
        if key in ce.targets(self.formula):
            name.config(command=lambda: self.set_target(key), cursor="hand2")
        name.pack(fill=tk.X)
        shown = tk.StringVar(self) if solved else self.text[key]
        box = tk.Entry(frame, textvariable=shown, width=7, justify=tk.CENTER, font=UI_FONT, relief=tk.FLAT,
                       highlightthickness=2, highlightbackground=PURPLE if solved else EDGE,
                       highlightcolor=PURPLE, readonlybackground=HOVER)
        if solved:
            box.config(state="readonly")
            box.output = shown
        box.pack(fill=tk.X, ipady=4, pady=2)
        box.bind("<Return>", lambda _e: self.update_result(strict=True))
        if len(units) > 1:
            ttk.Combobox(frame, textvariable=self.unit[key], values=list(units), state="readonly",
                         width=6).pack()
        else:
            tk.Label(frame, text=next(iter(units)) or " ", bg=WHITE, fg="#6b7280").pack()
        self.boxes[key] = box
        self.copies.setdefault(key, []).append(box)
        return frame

    def fit(self, width):
        """Put the result on its own line when the card is too narrow for one row."""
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

    def update_result(self, strict=False):
        """Live while typing; `strict` also marks the empty boxes red."""
        raw = {k: (self.text[k].get(), self.unit[k].get()) for k in self.text}
        result = ce.solve_formula(self.formula, self.target, raw)
        names = {k: s["symbol"] for k, s in self.slots.items()}
        for key, box in ((k, b) for k, boxes in self.copies.items() for b in boxes):
            if key != self.target:
                why = result.bad.get(key)
                red = why is not None and (strict or why != "missing")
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
