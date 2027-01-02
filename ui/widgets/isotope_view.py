"""Every isotope of one element in a table, shown beside the periodic table. Data comes from engines/nuclear.py."""
import tkinter as tk
from tkinter import font as tkfont
from tkinter import ttk

from engines import nuclear
from ui.panels.widgets import hug
from ui.theme import CARD, EDGE, INK, MUTED, PURPLE, WHITE, font
from ui.widgets.flow import Choices


class IsotopeView(tk.Frame):
    """Buttons to choose which isotopes, the table, and the details of whichever one is clicked."""

    COLUMNS = {"name": "Isotope", "share": "Natural", "half": "Half-life", "decay": "Decay"}
    SHOW = {"All": lambda i: True, "Natural": lambda i: i.abundance, "Radioactive": lambda i: not i.stable}

    def __init__(self, parent, width=390):
        super().__init__(parent, bg=WHITE, width=width, highlightthickness=1, highlightbackground=EDGE)
        self.pack_propagate(False)
        self.element, self.found = None, ()
        self.face = tkfont.Font(self, font=font(10, "bold"))
        head = tk.Frame(self, bg=WHITE, padx=12, pady=6)
        head.pack(fill=tk.X)
        self.name = tk.Label(head, bg=WHITE, fg=INK, font=font(12, "bold"))
        self.name.pack(side=tk.LEFT)
        self.count = tk.Label(head, bg=WHITE, fg=MUTED, font=font(9))
        self.count.pack(side=tk.RIGHT)
        holder = tk.Frame(self, bg=WHITE, padx=12)
        holder.pack(fill=tk.X, pady=(0, 6))
        self.pick = Choices(holder, self.SHOW, command=self.fill)
        self.pick.pack(fill=tk.X)
        foot = tk.Frame(self, bg=CARD, padx=12, pady=6)
        foot.pack(side=tk.BOTTOM, fill=tk.X)
        self.details = hug(tk.Label(foot, bg=CARD, fg=INK, anchor="w", justify=tk.LEFT, font=font(9)))
        self.details.pack(fill=tk.X)
        hug(tk.Label(foot, bg=CARD, fg=MUTED, anchor="w", justify=tk.LEFT, font=font(8),
                     text="β⁺/EC: positron emission or electron capture. Source: mendeleev 1.5.0.")).pack(fill=tk.X)
        middle = tk.Frame(self, bg=WHITE)
        middle.pack(fill=tk.BOTH, expand=True)
        bar = ttk.Scrollbar(middle, orient=tk.VERTICAL)
        bar.pack(side=tk.RIGHT, fill=tk.Y)
        table = self.table = ttk.Treeview(middle, show="headings", height=3, columns=list(self.COLUMNS), selectmode="browse",
                                          yscrollcommand=bar.set)
        table.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        bar.config(command=table.yview)
        for key, title in self.COLUMNS.items():
            table.heading(key, text=title, anchor="w")
            table.column(key, anchor="w")
        table.tag_configure("odd", background=CARD)
        table.tag_configure("natural", foreground=PURPLE, font=font(10, "bold"))
        table.bind("<<TreeviewSelect>>", lambda _e: self.describe())

    def set_element(self, element):
        if self.element is not element:
            self.element = element
            self.found = nuclear.isotopes(element["symbol"])
            self.fill()

    @staticmethod
    def cells(isotope):
        half = "Stable" if isotope.stable else nuclear.show_time(isotope.half_life) if isotope.half_life else "Not listed"
        return (isotope.nuclide.name, f"{isotope.abundance:.4g} %" if isotope.abundance else "–", half, ", ".join(isotope.decays) or "–")

    def fill(self):
        table, chosen = self.table, [i for i in self.found if self.SHOW[self.pick.get()](i)]
        table.delete(*table.get_children())
        self.name.config(text=self.element["name"])
        natural = sum(bool(i.abundance) for i in self.found)
        self.count.config(text=f"{len(self.found)} isotopes, {natural or 'none'} natural")
        for n, isotope in enumerate(chosen):
            table.insert("", tk.END, iid=str(isotope.nuclide.a), values=self.cells(isotope),
                         tags=(*(("natural",) if isotope.abundance else ()), *(("odd",) if n % 2 else ())))
        self.fit_columns([self.cells(i) for i in chosen])
        if not chosen:
            self.details.config(text=f"{self.element['name']} has no natural isotopes.")
            return
        # start at the commonest one, or else the one that lasts longest
        first = max(chosen, key=lambda i: (i.abundance or 0, i.half_life or 0))
        table.selection_set(str(first.nuclide.a))
        rows = [i.nuclide.a for i in chosen]
        table.yview_moveto(max(0, rows.index(first.nuclide.a) - 2) / len(rows))
        self.describe()

    def fit_columns(self, rows):
        """Each column is as wide as its longest entry; what is left over is shared out."""
        for k, (key, heading) in enumerate(self.COLUMNS.items()):
            longest = sorted({r[k] for r in rows}, key=len)[-3:]  # measuring is slow, so only the likely ones, in bold
            widest = max(map(self.face.measure, (heading, *longest)))
            self.table.column(key, width=widest + 12, minwidth=widest + 12, stretch=True)

    def describe(self):
        picked = self.table.selection()
        if not picked:
            return
        isotope = next(i for i in self.found if str(i.nuclide.a) == picked[0])
        z, a = isotope.nuclide.z, isotope.nuclide.a
        each = nuclear.binding(isotope.nuclide.name).per_nucleon
        self.details.config(text=f"{isotope.nuclide.name}:  {z} protons, {a - z} neutrons  ·  mass {isotope.mass:.5f} u"
                                 + (f"  ·  binding energy {each:.3g} MeV per nucleon" if a > 1 else ""))
