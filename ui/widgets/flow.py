"""Layouts for panels of any width: a row that wraps, and a page that scrolls."""
import tkinter as tk
from tkinter import font as tkfont
from tkinter import ttk

from ui.panels.widgets import Segmented
from ui.theme import WHITE, apply_theme


class Flow(tk.Frame):
    """Create children with this as their parent, then call arrange() once."""

    gap = 4

    def __init__(self, parent, bg=None, gap=4, **options):
        super().__init__(parent, bg=bg or parent.cget("bg"), height=1, width=1, **options)
        self.gap = gap
        self.bind("<Configure>", self.arrange, add="+")

    def arrange(self, _event=None):
        room = self.winfo_width()
        if room <= 1:  # not on screen yet; <Configure> will call again
            room = 10_000
        x = y = tallest = 0
        for child in self.winfo_children():
            wide, tall = child.winfo_reqwidth(), child.winfo_reqheight()
            if x and x + wide > room:
                x, y, tallest = 0, y + tallest + self.gap, 0
            child.place(x=x, y=y, width=min(wide, room), height=tall)
            x += wide + self.gap
            tallest = max(tallest, tall)
        if y + tallest != self.winfo_reqheight():
            self.config(height=max(1, y + tallest))


class Choices(Segmented, Flow):
    """Segmented, but every button is as wide as its words and the row wraps. Same methods."""

    def __init__(self, parent, values=(), command=None, columns=0, bg=WHITE):
        Flow.__init__(self, parent, bg)
        self.command, self.columns = command, columns
        self.choice = tk.StringVar(self)
        self.values = []
        self.set_values(values)

    def set_values(self, values):
        for child in self.winfo_children():
            child.destroy()
        self.values = list(values)
        for value in self.values:
            ttk.Radiobutton(self, text=value, value=value, variable=self.choice, command=self.pressed,
                            style="Seg.Toolbutton", takefocus=False)
        if self.values:
            self.choice.set(self.values[0])
        self.arrange()

    def pressed(self):
        if self.command:
            self.command()


def tile(bar, most):
    """Lay out the buttons gridded in `bar` in even rows of up to `most`, and fewer when words wouldn't fit."""
    bar.tiled = None

    def arrange(_event=None):
        buttons = [b for b in bar.winfo_children() if b.winfo_manager() == "grid"]
        room = bar.winfo_width() - 2 * int(str(bar.cget("padx")))
        if not buttons or room <= 1:
            return
        sizes = [b.winfo_reqwidth() + 2 for b in buttons]
        count = len(buttons)
        one_row = count <= most and sum(sizes) <= room
        columns = count if one_row else max(1, min(most, count, room // max(sizes)))
        columns = -(-count // -(-count // columns))  # share the buttons out evenly over the rows
        if bar.tiled == (columns, one_row, count):
            return
        bar.tiled = (columns, one_row, count)
        for column in range(bar.grid_size()[0]):
            bar.columnconfigure(column, weight=0, uniform="")
        for n, button in enumerate(buttons):
            alone = n == count - 1 and n % columns == 0  # a single last button fills its row
            button.grid(row=n // columns, column=n % columns, columnspan=columns if alone else 1, sticky="ew", padx=1, pady=1)
        for column in range(columns):
            bar.columnconfigure(column, weight=1, uniform="" if one_row else "tab")

    bar.bind("<Configure>", arrange, add="+")
    arrange()


def fit(box):
    """Make a dropdown as wide as its longest entry, so neither it nor its list is cut off."""
    face = tkfont.Font(box, font=str(box.cget("font")) or "TkTextFont")  # measured, as "mmHg" is wider than four digits
    box.config(width=max([4, *(max(len(str(v)), -(-face.measure(str(v)) // face.measure("0"))) + 1 for v in box["values"])]))
    return box


class Page(tk.Frame):
    """A view that scrolls. Put widgets in .body."""

    def __init__(self, parent):
        super().__init__(parent, bg=WHITE)
        apply_theme(self)
        view = self.view = tk.Canvas(self, bg=WHITE, highlightthickness=0, width=50, height=50)
        bar = ttk.Scrollbar(self, orient=tk.VERTICAL, command=view.yview)
        view.config(yscrollcommand=bar.set)
        bar.pack(side=tk.RIGHT, fill=tk.Y)
        view.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.body = tk.Frame(view, bg=WHITE, padx=14, pady=8)
        self.body.columnconfigure(0, weight=1)
        window = view.create_window(0, 0, window=self.body, anchor="nw")
        view.bind("<Configure>", lambda e: view.itemconfig(window, width=e.width))
        self.body.bind("<Configure>", lambda _e: view.config(scrollregion=view.bbox("all")))

        def wheel(e):
            if self.body.winfo_height() > view.winfo_height():
                view.yview_scroll(-1 if e.num == 4 or e.delta > 0 else 1, "units")

        for event in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.bind("<Enter>", lambda _e, s=event: self.bind_all(s, wheel), add="+")
        # hand the wheel back to the panel, so the calculators still scroll afterwards
        self.bind("<Leave>", lambda _e: self.master.event_generate("<Enter>"), add="+")
