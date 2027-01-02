"""Small display widgets for the calculator panels."""
import tkinter as tk
from tkinter import font as tkfont

from ui.theme import ACTIVE, BAR, HOVER, INK, WHITE, font


def hug(label):
    """Wrap a label's text to the label's own width, whatever its padding, so no letter is cut at the edge."""
    edge = 2 * sum(int(str(label.cget(o))) for o in ("padx", "bd", "highlightthickness"))
    label.bind("<Configure>", lambda e: label.config(wraplength=max(60, e.width - edge - 2)), add="+")
    return label


def squeeze(frame, room):
    """Shrink the words and boxes in `frame`, in place, just enough for it to be `room` pixels wide."""
    if room <= 1 or getattr(frame, "squeezing", False):
        return
    frame.squeezing = True
    parts, queue = [], list(frame.winfo_children())
    while queue:
        widget = queue.pop()
        queue += widget.winfo_children()
        if widget.winfo_class() in ("Label", "Button"):
            if not hasattr(widget, "full"):
                face = tkfont.Font(widget, font=str(widget.cget("font"))).actual()  # a tuple or a named font
                widget.full = (face["family"], face["size"], face["weight"])
            parts.append(widget)
        elif widget.winfo_class() == "Entry":  # dropdowns keep their width, or their units would be cut off
            if not hasattr(widget, "full"):
                widget.full = int(str(widget.cget("width")))
            parts.append(widget)
    for factor in (1, .9, .8, .7, .6, .5):
        for widget in parts:
            if isinstance(widget.full, int):
                widget.config(width=max(min(4, widget.full), round(widget.full * factor)))
            else:
                family, size, *styles = widget.full
                widget.config(font=(family, max(7, round(size * factor)), *styles))
        frame.update_idletasks()
        if frame.winfo_reqwidth() <= room:
            break
    frame.squeezing = False


class FractionEq(tk.Frame):
    """Shows an equation, drawing each "a ÷ b" side as a stacked fraction."""

    def __init__(self, parent, bg, fg, font=font(14, "bold")):
        super().__init__(parent, bg=bg, pady=8)
        self.style = dict(bg=bg, fg=fg, font=font)
        self.inner = tk.Frame(self, bg=bg)
        self.inner.pack()
        self.bind("<Configure>", lambda e: squeeze(self.inner, e.width), add="+")

    def set(self, text):
        for child in self.inner.winfo_children():
            child.destroy()
        for chunk in filter(None, (c.strip() for c in text.split("      "))):
            row = tk.Frame(self.inner, bg=self.style["bg"])
            row.pack()
            for i, side in enumerate(chunk.split(" = ")):
                if i:
                    tk.Label(row, text=" = ", **self.style).pack(side=tk.LEFT)
                top, sep, bottom = side.partition(" ÷ ")
                if not sep or " ÷ " in bottom:
                    tk.Label(row, text=side, **self.style).pack(side=tk.LEFT)
                    continue
                stack = tk.Frame(row, bg=self.style["bg"])
                stack.pack(side=tk.LEFT)
                tk.Label(stack, text=top, **self.style).pack()
                tk.Frame(stack, bg=self.style["fg"], height=2).pack(fill=tk.X)
                tk.Label(stack, text=bottom, **self.style).pack()
        squeeze(self.inner, self.winfo_width())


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
