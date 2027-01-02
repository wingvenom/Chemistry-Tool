"""Interactive titration curve. Maths lives in engines/phpka.py."""
import tkinter as tk
from tkinter import ttk

from engines import phpka
from ui.panels.widgets import Debounce
from ui.theme import (CARD, EDGE, ERROR, ERROR_BG, GOLD, INK, MUTED, NOTE, PURPLE, UI_FONT, WHITE, apply_theme,
                      font)

# name: (analyte kind, analyte pKs, titrant kind, titrant pKs); () means strong
TYPES = {
    "Strong acid + strong base": ("acid", (), "base", ()),
    "Weak acid + strong base": ("acid", (4.76,), "base", ()),
    "Diprotic acid + strong base": ("acid", (1.25, 4.27), "base", ()),
    "Triprotic acid + strong base": ("acid", (2.15, 7.2, 12.35), "base", ()),
    "Strong base + strong acid": ("base", (), "acid", ()),
    "Weak base + strong acid": ("base", (4.75,), "acid", ()),
    "Dibasic base (carbonate) + strong acid": ("base", (3.67, 7.65), "acid", ()),
    "Weak acid + weak base": ("acid", (4.76,), "base", (4.75,)),
    "Weak base + weak acid": ("base", (4.75,), "acid", (4.76,)),
}


class TitrationView(tk.Frame):
    def __init__(self, parent):
        super().__init__(parent, bg="white", padx=14, pady=8)
        apply_theme(self)
        self.curve = None
        self.live = Debounce(self, lambda: self.plot(strict=False))
        self.columnconfigure(1, weight=1)
        self.rowconfigure(8, weight=1)
        self.type = ttk.Combobox(self, values=list(TYPES), state="readonly", font=UI_FONT)
        self.type.grid(row=0, column=0, columnspan=2, sticky="ew", pady=(0, 6))
        self.type.bind("<<ComboboxSelected>>", lambda _e: self.load())
        labels = {"ca": "Analyte concentration (M)", "va": "Analyte volume (mL)",
                  "ct": "Titrant concentration (M)", "pa": "Analyte pK value(s)", "pt": "Titrant pK"}
        self.entries, self.labels = {}, {}
        for row, (key, text) in enumerate(labels.items(), 1):
            self.labels[key] = tk.Label(self, text=text, bg="white", fg=INK, anchor="w")
            self.labels[key].grid(row=row, column=0, sticky="w")
            e = tk.Entry(self, font=UI_FONT, width=10, relief=tk.FLAT, bd=4, fg=INK, highlightthickness=1,
                         highlightbackground=EDGE, highlightcolor=PURPLE)
            e.grid(row=row, column=1, sticky="ew", padx=(8, 0), pady=2)
            e.var = tk.StringVar(e)
            e.config(textvariable=e.var)
            e.var.trace_add("write", self.live)
            e.bind("<Return>", lambda _e: self.plot())
            self.entries[key] = e
        self.canvas = tk.Canvas(self, bg=CARD, height=260, width=50, highlightthickness=1,
                                highlightbackground=EDGE, highlightcolor=EDGE)
        self.canvas.grid(row=8, column=0, columnspan=2, sticky="nsew", pady=(8, 0))
        self.canvas.bind("<Configure>", lambda _e: self.draw())
        self.canvas.bind("<Motion>", lambda e: self.hover(e.x))
        self.canvas.bind("<B1-Motion>", lambda e: self.hover(e.x))
        self.info = tk.Label(self, bg=NOTE, fg=INK, justify=tk.LEFT, anchor="nw", height=6, padx=12, pady=8)
        self.info.grid(row=9, column=0, columnspan=2, sticky="ew", pady=(8, 0))
        self.info.bind("<Configure>", lambda e: self.info.config(wraplength=max(200, e.width - 20)))
        self.type.current(1)
        self.load()

    def load(self):
        """Fill in a typical example for the chosen titration type, then draw it."""
        kind, pks, other, other_pks = TYPES[self.type.get()]
        letter = {"acid": "pKa", "base": "pKb"}
        values = {"ca": "0.1", "va": "25", "ct": "0.1", "pa": ", ".join(map(str, pks)),
                  "pt": ", ".join(map(str, other_pks))}
        self.labels["pa"].config(text=f"Analyte {letter[kind]} value(s)")
        self.labels["pt"].config(text=f"Titrant {letter[other]}")
        for key, e in self.entries.items():
            e.config(state=tk.NORMAL)
            e.delete(0, tk.END)
            e.insert(0, values[key])
            show = values[key] != ""
            for widget in (e, self.labels[key]):
                widget.grid() if show else widget.grid_remove()
        self.plot()

    def plot(self, strict=True):
        self.live.cancel()
        kind, pks, other, other_pks = TYPES[self.type.get()]
        needed = ["ca", "va", "ct"] + (["pa"] if pks else []) + (["pt"] if other_pks else [])
        values, bad = {}, False
        for key in needed:
            e = self.entries[key]
            try:
                values[key] = [float(x) for x in e.get().split(",")]
                e.config(bg="white", highlightbackground=EDGE)
            except ValueError:
                if strict or e.get().strip():
                    e.config(bg=ERROR_BG, highlightbackground=ERROR)
                bad = True
        self.curve = None
        try:
            if bad:
                raise ValueError("Fill in the boxes marked red.")
            self.analyte = phpka.Solution(kind, values["ca"][0], tuple(values.get("pa", ())))
            titrant = phpka.Solution(other, values["ct"][0], tuple(values.get("pt", ())))
            self.curve = phpka.titration_curve(self.analyte, titrant, values["va"][0])
            self.info.config(text=self.summary(), fg=INK)
        except ValueError as exc:
            self.info.config(text=f"⚠ {exc}", fg=ERROR)
        self.draw()

    def summary(self):
        c = self.curve
        lines = [f"Start pH {c.phs[0]:.2f}.  Move over the graph to explore."]
        for i, (p, half) in enumerate(zip(c.equivalence, c.half), 1):
            note = (f"indicator: {phpka.best_indicator(p.ph)}" if p.sharp
                    else "no sharp jump, hard to detect")
            lines.append(f"EP{i}: {p.volume:.2f} mL, pH {p.ph:.2f} ({note}).  "
                         f"Half-way: {half.volume:.2f} mL, pH {half.ph:.2f}")
        return "\n".join(lines)

    def xy(self, volume, ph):
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        return (40 + volume / self.curve.volumes[-1] * (w - 55), h - 40 - ph / 14 * (h - 62))

    def draw(self):
        c = self.canvas
        c.delete("all")
        if not self.curve:
            return
        end = self.curve.volumes[-1]
        for ph in range(0, 15, 2):
            x, y = self.xy(0, ph)
            c.create_line(x, y, self.xy(end, ph)[0], y, fill=EDGE)
            c.create_text(x - 8, y, text=ph, anchor="e", fill=MUTED, font=font(9))
        for i in range(6):
            x, y = self.xy(end * i / 5, 0)
            c.create_text(x, y + 10, text=f"{end * i / 5:.3g}", fill=MUTED, font=font(9))
        c.create_text(c.winfo_width() / 2, c.winfo_height() - 10, text="Titrant added (mL)", fill=MUTED,
                      font=font(9))
        c.create_text(8, 11, text="pH", anchor="w", fill=MUTED, font=font(9))
        c.create_line([k for v, p in zip(self.curve.volumes, self.curve.phs) for k in self.xy(v, p)],
                      fill=PURPLE, width=3)
        for points, colour, name in ((self.curve.equivalence, ERROR, "EP"), (self.curve.half, GOLD, "½")):
            for p in points:
                x, y = self.xy(p.volume, p.ph)
                c.create_oval(x - 5, y - 5, x + 5, y + 5, fill=colour, outline=PURPLE)
                c.create_text(x + 8, y + 9, text=name, anchor="w", fill=INK, font=font(9, "bold"))

    def hover(self, x):
        if not self.curve:
            return
        end = self.curve.volumes[-1]
        volume = min(end, max(0, (x - 40) / (self.canvas.winfo_width() - 55) * end))
        # snap to a marked point when the pointer is close to it
        for p in self.curve.equivalence + self.curve.half:
            if abs(self.xy(p.volume, 0)[0] - x) < 5:
                volume = p.volume
        i = min(range(len(self.curve.volumes)), key=lambda j: abs(self.curve.volumes[j] - volume))
        volume, ph = self.curve.volumes[i], self.curve.phs[i]
        self.canvas.delete("cursor")
        px, py = self.xy(volume, ph)
        self.canvas.create_line(px, self.xy(0, 0)[1], px, self.xy(0, 14)[1], dash=(3, 3), fill=MUTED, tags="cursor")
        self.canvas.create_oval(px - 4, py - 4, px + 4, py + 4, fill=INK, outline=WHITE, tags="cursor")
        self.info.config(fg=INK, text=f"{volume:.2f} mL added   pH {ph:.2f}\n"
                         + phpka.titration_region(self.curve, self.analyte, volume))
