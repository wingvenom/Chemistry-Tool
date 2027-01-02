"""Small display widgets for the calculator panels."""
import tkinter as tk

from ui.theme import ACTIVE, BAR, HOVER, INK, WHITE, font


class FractionEq(tk.Frame):
    """Shows an equation, drawing each "a ÷ b" side as a stacked fraction."""

    def __init__(self, parent, bg, fg, font=font(14, "bold")):
        super().__init__(parent, bg=bg, pady=8)
        self.style = dict(bg=bg, fg=fg, font=font)

    def set(self, text):
        for child in self.winfo_children():
            child.destroy()
        for chunk in filter(None, (c.strip() for c in text.split("      "))):
            row = tk.Frame(self, bg=self.style["bg"])
            row.pack()
            for i, side in enumerate(chunk.split(" = ")):
                if i:
                    tk.Label(row, text=" = ", **self.style).pack(side=tk.LEFT)
                top, sep, bottom = side.partition(" ÷ ")
                if not sep or " ÷ " in bottom:
                    tk.Label(row, text=side, wraplength=420, **self.style).pack(side=tk.LEFT)
                    continue
                stack = tk.Frame(row, bg=self.style["bg"])
                stack.pack(side=tk.LEFT)
                tk.Label(stack, text=top, **self.style).pack()
                tk.Frame(stack, bg=self.style["fg"], height=2).pack(fill=tk.X)
                tk.Label(stack, text=bottom, **self.style).pack()


class Segmented(tk.Frame):
    """A row of toggle buttons used in place of a short dropdown."""

    def __init__(self, parent, values=(), command=None, columns=3):
        super().__init__(parent, bg=WHITE)
        self.command, self.columns = command, columns
        self.choice = tk.StringVar(self)
        self.values = []
        self.set_values(values)

    def set_values(self, values):
        for child in self.winfo_children():
            child.destroy()
        self.values = list(values)
        for i, value in enumerate(self.values):
            tk.Radiobutton(self, text=value, value=value, variable=self.choice, command=self.command,
                           indicatoron=False, relief=tk.FLAT, offrelief=tk.FLAT, bd=0,
                           highlightthickness=0, bg=BAR, fg=INK, selectcolor=ACTIVE,
                           activebackground=HOVER, padx=8, pady=4).grid(
                row=i // self.columns, column=i % self.columns, sticky="ew", padx=1, pady=1)
        for column in range(min(self.columns, len(self.values))):
            self.columnconfigure(column, weight=1)
        if self.values:
            self.choice.set(self.values[0])

    def get(self):
        return self.choice.get()

    def set(self, value):
        self.choice.set(value)

    def current(self, index=None):
        if index is None:
            return self.values.index(self.get())
        self.choice.set(self.values[index])


class Debounce:
    """Runs `action` once typing pauses, so half-typed values are not worked on."""

    def __init__(self, widget, action, delay=250):
        self.widget, self.action, self.delay, self.job = widget, action, delay, None
        widget.bind("<Destroy>", lambda e: self.cancel() if e.widget is widget else None, add="+")

    def __call__(self, *_event):
        self.cancel()
        self.job = self.widget.after(self.delay, self.run)

    def cancel(self):
        if self.job:
            self.widget.after_cancel(self.job)
            self.job = None

    def run(self):
        self.job = None
        self.action()
