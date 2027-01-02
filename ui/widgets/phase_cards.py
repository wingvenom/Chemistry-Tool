"""Heating curve and phase diagram. Maths lives in engines/phases.py."""
import math
import tkinter as tk
from tkinter import ttk
from types import SimpleNamespace

import numpy as np

from engines import phases
from engines.calc_engine import PRES, TEMP
from ui.panels.widgets import hug
from ui.theme import CARD, INK, MUTED, PURPLE, UI_FONT, WHITE, font
from ui.widgets.flow import Choices, Flow, fit
from ui.widgets.plot import Plot
from ui.widgets.thermo_cards import AnswerCard

C = phases.ZERO_C


def read_number(entry, name):
    try:
        value = float(entry.get().strip().replace("−", "-"))
        if math.isfinite(value):
            return value
    except ValueError:
        pass
    raise ValueError(f"{name} is not a number." if entry.get().strip() else f"{name} is missing.")


class CurvePlot(Plot):
    """A heating curve with its flat parts named."""

    flats = ()  # (x at the left end, x at the right end, y, words)

    def draw(self):
        super().draw()
        if not self.series:
            return
        left, top, right, bottom = self.box()
        rising = self.series[0][2][-1] >= self.series[0][2][0]
        for x0, x1, y, words in self.flats:
            # below the line there is always room: to the right when heating, to the left when cooling
            px, py = self.to_screen(x0 if rising else x1, y)
            if left - 1 <= px <= right + 1 and top <= py <= bottom:
                item = self.create_text(px + (6 if rising else -6), py + 5, text=words, anchor="nw" if rising else "ne",
                                        fill=PURPLE, font=font(9, "bold"))
                box = self.bbox(item)
                if box[2] > right:
                    self.move(item, right - box[2], 0)
                elif box[0] < left:
                    self.move(item, left - box[0], 0)
                if self.bbox(item)[3] > bottom:  # flat part at the very bottom
                    self.move(item, 0, py - 5 - self.bbox(item)[3])


class HeatingCard(AnswerCard):
    source = phases.WATER_SOURCE

    def build(self):
        top = Flow(self, gap=10)
        top.grid(sticky="ew")
        self.boxes, self.units = {}, {}
        for key, name, text, units in (("mass", "Mass", "10.0", None), ("start", "From", "-10", ("°C", "K")),
                                       ("end", "To", "110", ("°C", "K"))):
            part = tk.Frame(top, bg=WHITE)
            tk.Label(part, text=name, bg=WHITE, fg=INK).pack(side=tk.LEFT, padx=(0, 4))
            self.boxes[key] = self.entry(part, text, 8)
            self.boxes[key].pack(side=tk.LEFT)
            if units:
                self.units[key] = fit(ttk.Combobox(part, values=units, state="readonly"))
                self.units[key].current(0)
                self.units[key].bind("<<ComboboxSelected>>", self.live)
                self.units[key].pack(side=tk.LEFT, padx=(4, 0))
            else:
                tk.Label(part, text="g", bg=WHITE, fg=MUTED).pack(side=tk.LEFT, padx=(4, 0))
        top.arrange()
        # only asked when an end is exactly at the melting or boiling point
        self.ends = {}
        for key, name in (("start", "Starts as"), ("end", "Ends as")):
            row = tk.Frame(self, bg=WHITE)
            row.grid(sticky="ew", pady=(4, 0))
            row.columnconfigure(1, weight=1)
            tk.Label(row, text=name, bg=WHITE, fg=MUTED).grid(row=0, column=0, padx=(0, 6))
            pick = Choices(row, (), command=self.calculate)
            pick.grid(row=0, column=1, sticky="ew")
            self.ends[key] = (row, pick)
        self.plot = CurvePlot(self, height=250)
        self.plot.style = "Line"
        self.plot.empty_text = "The curve appears here."
        self.plot.grid(sticky="ew", pady=6)
        head = Flow(self)
        head.grid(sticky="ew")
        tk.Label(head, text="Constants (filled in for water)", bg=WHITE, fg=PURPLE, font=font(10, "bold"))
        self.reset = ttk.Button(head, text="Reset to water", style="Small.TButton", command=self.use_water, takefocus=False)
        head.arrange()
        grid = tk.Frame(self, bg=WHITE)
        grid.grid(sticky="ew")
        grid.columnconfigure(0, weight=1)
        for n, (key, (name, unit, value)) in enumerate(phases.CONSTANTS.items()):
            tk.Label(grid, text=name, bg=WHITE, fg=INK, anchor="w").grid(row=n, column=0, sticky="w")
            self.boxes[key] = self.entry(grid, value, 8)
            self.boxes[key].config(justify=tk.RIGHT)
            self.boxes[key].grid(row=n, column=1, padx=6, pady=1)
            tk.Label(grid, text=unit, bg=WHITE, fg=MUTED, anchor="w").grid(row=n, column=2, sticky="w")
        for row, _pick in self.ends.values():  # only now: a hidden row's place is given to the next widget
            row.grid_remove()

    def load_example(self, raw):
        for key, name in (("mass", "m"), ("start", "t1"), ("end", "t2")):
            text, unit = raw[name]
            self.boxes[key].var.set(text)
            if key in self.units:
                self.units[key].set(unit)
        self.use_water()

    def use_water(self):
        for key, (_, _, value) in phases.CONSTANTS.items():
            self.boxes[key].var.set(value)
        self.calculate()

    def temperature(self, key):
        value = read_number(self.boxes[key], {"start": "The first temperature", "end": "The last temperature"}[key])
        return round(value - C, 9) if self.units[key].get() == "K" else value

    def phase_choice(self, key, temperature, constants):
        """Show the question when it matters. Returns the phase picked, or "" for the usual one."""
        row, pick = self.ends[key]
        options = phases.choices_at(temperature, constants)
        if tuple(pick.values) != options:
            pick.set_values(options)
            pick.choice.set("")
        row.grid() if options else row.grid_remove()
        return pick.get() if options else ""

    def calculate(self):
        self.live.cancel()
        for key, box in self.boxes.items():
            try:
                float(box.get().strip().replace("−", "-") or 0)
                self.mark(box, False)
            except ValueError:
                self.mark(box, True)
        try:
            mass = read_number(self.boxes["mass"], "The mass")
            start, end = self.temperature("start"), self.temperature("end")
            constants = {k: read_number(self.boxes[k], name) for k, (name, _, _) in phases.CONSTANTS.items()}
            picked = [self.phase_choice(k, t, constants) for k, t in (("start", start), ("end", end))]
            found = phases.heating(mass, start, end, constants, *picked)
        except ValueError as exc:
            self.plot.flats = ()
            self.plot.set_data([])
            self.problem(exc)
            return
        sign = 1 if found.total > 0 else -1
        x, y, flats = [0.0], [found.stages[0].start], []
        for stage in found.stages:
            x.append(x[-1] + sign * stage.heat / 1000)
            y.append(stage.end)
            if stage.flat:
                flats.append((x[-2], x[-1], stage.end, f"{stage.name.capitalize()}, {abs(stage.heat) / 1000:.4g} kJ"))
        self.plot.flats = flats
        self.plot.set_data([SimpleNamespace(name="Temperature", x=x, y=y, error=None)],
                           f"Heat {'added' if sign > 0 else 'removed'} (kJ)", "Temperature (°C)")
        self.show(found.answer, "", (*found.steps, *found.notes))


# quiet fills, kept away from the status colours
FILLS = {"solid": "#dfe5f1", "liquid": "#cfe6ee", "gas": "#f7f3e6", "supercritical fluid": "#eadff0"}
SLACK = 4  # pixels the mouse may move during a click


class PhasePlot(Plot):
    """The phase diagram of one substance. A click gives a temperature and pressure; a drag zooms in."""

    def __init__(self, parent, on_pick, **options):
        super().__init__(parent, **options)
        self.on_pick, self.substance = on_pick, "Water"
        self.t_unit, self.p_unit, self.points = "°C", "atm", []
        self.style, self.log_y = "Line", True

    # the graph shows the chosen units; the engine works in K and atm
    def shown(self, t, p):
        return (t - TEMP[self.t_unit][1]) / TEMP[self.t_unit][0], p / PRES[self.p_unit][0]

    def real(self, x, y):
        return x * TEMP[self.t_unit][0] + TEMP[self.t_unit][1], y * PRES[self.p_unit][0]

    def temperatures(self, low, high):
        """Enough temperatures to follow every line, packed close together where the lines are steep."""
        s = phases.SUBSTANCES[self.substance]
        near = np.geomspace(1e-5, 5, 30)
        extra = [s.triple[0] - near, s.triple[0] + near, [s.triple[0], s.critical[0], s.critical[0] + 1e-6, 251.165 - 1e-6, 251.165]]
        every = np.unique(np.concatenate([np.linspace(low, high, 160), *extra]))
        return every[(every >= low) & (every <= high)]

    def set_substance(self, name, t_unit, p_unit):
        self.substance, self.t_unit, self.p_unit = name, t_unit, p_unit
        s, series = phases.SUBSTANCES[name], []
        low, high, _ = s.view
        every = self.temperatures(low, high)
        for title, line, keep in (("Sublimation", phases.sublimation, every <= s.triple[0]),
                                  ("Melting", phases.melting, every > 0),
                                  ("Boiling", phases.vaporization, (every >= s.triple[0]) & (every <= s.critical[0]))):
            found = [(t, p) for t in every[keep] if (p := line(name, float(t))) is not None]
            x, y = zip(*(self.shown(*point) for point in found))
            series.append(SimpleNamespace(name=title, x=x, y=y, error=None))
        self.set_data(series, f"Temperature ({t_unit})", f"Pressure ({p_unit}, log scale)")

    def reset(self):
        """Back to the whole diagram."""
        s = phases.SUBSTANCES[self.substance]
        low, high, bottom = s.view
        (x0, y0), (x1, y1) = self.shown(low, bottom), self.shown(high, phases.TOP)
        self.view = (x0, x1, math.log10(y0), math.log10(y1))
        self.changed()

    def double_click(self, _event):
        self.start = None  # two quick clicks are two clicks here

    def draw(self):
        super().draw()
        if self.find_all() and self.series and self.view:
            self.draw_points()
            self.draw_regions()

    def spot(self, t, p):
        x, y = self.shown(t, p)
        return self.to_screen(x, math.log10(y))

    def draw_regions(self):
        left, top, right, bottom = self.box()
        (low, _), (high, _) = (self.real(x, 1) for x in self.limits()[:2])
        s = phases.SUBSTANCES[self.substance]
        low, high = max(low, s.coldest), min(high, phases.HOTTEST)
        if low >= high:
            return
        edges = {}
        for t in self.temperatures(low, high):
            for name, p0, p1 in phases.column(self.substance, float(t)):
                px, y1 = self.spot(t, p1)
                y0 = self.spot(t, p0)[1] if p0 else bottom
                edges.setdefault(name, []).append((px, *(min(bottom, max(top, y)) for y in (y0, y1))))
        for name, found in edges.items():
            # water is solid only on one side, so each phase is one unbroken run of temperatures
            outline = [(px, y0) for px, y0, _ in found] + [(px, y1) for px, _, y1 in reversed(found)]
            if len(found) > 1:
                self.tag_lower(self.create_polygon(*outline, fill=FILLS[name], outline="", tags="region"))
            tall = [e for e in found if e[1] - e[2] > 22]
            if tall:  # the name goes in the middle of where the region is tall enough for it
                middle = (tall[0][0] + tall[-1][0]) / 2
                px, y0, y1 = min(tall, key=lambda e: abs(e[0] - middle))
                room = tall[-1][0] - tall[0][0]
                item = self.create_text(px, 0, text=name.capitalize().replace(" ", "\n"), fill=INK, justify=tk.CENTER,
                                        font=font(10, "bold"), tags="name")
                box = self.bbox(item)
                wide, tall_enough = box[2] - box[0] <= room + 4, box[3] - box[1] <= y0 - y1
                for share in (.5, .3, .7, .15, .85) if wide and tall_enough else ():  # clear of the points and their words
                    self.coords(item, px, y1 + (y0 - y1) * share)
                    under = self.find_overlapping(*self.bbox(item))
                    if not any("mark" in self.gettags(i) for i in under):
                        break
                else:
                    self.delete(item)

    def label(self, px, py, text, colour):
        """Words below and right of a point, or wherever there is room."""
        left, top, right, bottom = self.box()
        item = self.create_text(px + 7, py + 4, text=text, anchor="nw", fill=colour, font=font(8, "bold"), tags="mark")
        if self.bbox(item)[2] > right:
            self.move(item, right - 2 - self.bbox(item)[2], 7)
        if self.bbox(item)[3] > bottom:
            self.move(item, 0, -20)

    def draw_points(self):
        left, top, right, bottom = self.box()

        def inside(px, py):
            return left - 1 <= px <= right + 1 and top - 1 <= py <= bottom + 1

        s = phases.SUBSTANCES[self.substance]
        for point, words in ((s.triple, "Triple point"), (s.critical, "Critical point")):
            px, py = self.spot(*point)
            if inside(px, py):
                self.create_oval(px - 4, py - 4, px + 4, py + 4, fill=INK, outline=WHITE, tags="mark")
                self.label(px, py, words, INK)
        places = [self.spot(*point) for point in self.points]
        if len(places) == 2 and all(inside(*p) for p in places) and math.dist(*places) > 24:
            (ax, ay), (bx, by) = places
            cut = 11 / math.dist(*places)
            self.create_line(ax + (bx - ax) * cut, ay + (by - ay) * cut, bx - (bx - ax) * cut, by - (by - ay) * cut,
                             fill=PURPLE, width=2, dash=(5, 3), arrow=tk.LAST, tags="mark")
        for (px, py), name in zip(places, "AB"):
            if inside(px, py):
                self.create_oval(px - 9, py - 9, px + 9, py + 9, fill=PURPLE, outline=WHITE, width=2, tags="mark")
                self.create_text(px, py, text=name, fill=WHITE, font=font(9, "bold"), tags="mark")

    def release(self, e):
        start = self.start
        if start and abs(e.x - start[0]) <= SLACK and abs(e.y - start[1]) <= SLACK:
            self.start = None
            self.delete("cursor")
            left, top, right, bottom = self.box()
            if left <= e.x <= right and top <= e.y <= bottom:
                x, y = self.to_axis(e.x, e.y)
                self.on_pick(*self.real(x, 10 ** y))
            return
        super().release(e)


class PhaseCard(AnswerCard):
    source = phases.SUBSTANCES["Water"].source

    def build(self):
        self.substance = Choices(self, list(phases.SUBSTANCES), command=self.change_substance)
        self.substance.grid(sticky="ew", pady=(0, 4))
        self.note("Click the diagram to place the chosen point, or type it. Drag a box to zoom in.").grid(sticky="ew")
        self.plot = PhasePlot(self, self.pick, height=330)
        self.plot.grid(sticky="ew", pady=4)
        row = Flow(self, gap=10)
        row.grid(sticky="ew")
        self.whole = ttk.Button(row, text="Show the whole diagram", style="Small.TButton", command=self.plot.reset, takefocus=False)
        self.units = []
        for name, units, first in (("Temperature in", TEMP, "°C"), ("Pressure in", PRES, "atm")):
            part = tk.Frame(row, bg=WHITE)
            tk.Label(part, text=name, bg=WHITE, fg=MUTED).pack(side=tk.LEFT, padx=(0, 4))
            box = fit(ttk.Combobox(part, values=list(units), state="readonly"))
            box.set(first)
            box.bind("<<ComboboxSelected>>", lambda _e: self.change_units())
            box.pack(side=tk.LEFT)
            self.units.append(box)
        row.arrange()
        self.shown_units = ["°C", "atm"]
        self.slot = tk.IntVar(self, 0)  # which point the next click places
        self.boxes, self.unit_labels, self.spots = [], [], []
        for i, (t, p) in enumerate((("-10", "1"), ("110", "1"))):
            part = tk.Frame(self, bg=CARD, padx=6, pady=4)
            part.grid(sticky="ew", pady=2)
            part.columnconfigure(0, weight=1)
            line = Flow(part, gap=6)
            line.grid(sticky="ew")
            ttk.Radiobutton(line, text=f"Point {'AB'[i]}", value=i, variable=self.slot, style="Seg.Toolbutton", takefocus=False)
            for value, unit in ((t, "°C"), (p, "atm")):
                group = tk.Frame(line, bg=CARD)
                self.boxes.append(self.entry(group, value, 9))
                self.boxes[-1].pack(side=tk.LEFT)
                label = tk.Label(group, text=unit, bg=CARD, fg=MUTED)
                label.pack(side=tk.LEFT, padx=(3, 0))
                self.unit_labels.append(label)
            line.arrange()
            self.lines = [*getattr(self, "lines", ()), line]
            self.spots.append(hug(tk.Label(part, bg=CARD, fg=INK, font=UI_FONT, anchor="w", justify=tk.LEFT)))
            self.spots[-1].grid(sticky="ew", pady=(3, 0))
        self.plot.set_substance("Water", *self.shown_units)

    def draw_diagram(self):
        name = self.substance.get()
        self.plot.set_substance(name, *self.shown_units)
        self.credit.config(text=f"Source: {phases.SUBSTANCES[name].source}.")

    def change_substance(self):
        t, p = ("-10", "110"), "1"
        if self.substance.get() == "CO2":
            t = ("-100", "25")
        self.shown_units = ["°C", "atm"]
        for box, unit in zip(self.units, self.shown_units):
            box.set(unit)
        for label, unit in zip(self.unit_labels, self.shown_units * 2):
            label.config(text=unit)
        for box, value in zip(self.boxes, (t[0], p, t[1], p)):
            box.var.set(value)
        self.draw_diagram()
        self.calculate()

    def load_example(self, raw):
        self.substance.set(raw["substance"][0])
        self.slot.set(0)
        self.change_substance()  # fills in the example points

    def change_units(self):
        """Keep the same points, written in the new units."""
        try:
            points = [self.point(i) for i in (0, 1)]
        except ValueError:
            points = None
        self.shown_units = [box.get() for box in self.units]
        for label, unit in zip(self.unit_labels, self.shown_units * 2):
            label.config(text=unit)
        for line in self.lines:
            line.arrange()
        self.draw_diagram()
        if points:
            for i, point in enumerate(points):
                self.write(i, *point)
        self.calculate()

    def write(self, i, t, p):
        (ts, t0), (ps, _) = TEMP[self.shown_units[0]], PRES[self.shown_units[1]]
        x = round((t - t0) / ts, 2)
        self.boxes[2 * i].var.set(f"{x + 0:g}" if abs(x) < 1e5 else str(x))
        self.boxes[2 * i + 1].var.set(f"{p / ps:.5g}")

    def point(self, i):
        t, p = (read_number(self.boxes[2 * i + n], f"The {word} of point {'AB'[i]}") for n, word in enumerate(("temperature", "pressure")))
        scale, offset = TEMP[self.shown_units[0]]
        return t * scale + offset, p * PRES[self.shown_units[1]][0]

    def pick(self, t, p):
        i = self.slot.get()
        self.write(i, round(t, 1), float(f"{p:.3g}"))
        self.slot.set(1 - i)
        self.calculate()

    def words(self, t, p):
        (ts, t0), (ps, _) = TEMP[self.shown_units[0]], PRES[self.shown_units[1]]
        x = round((t - t0) / ts, 1) + 0.0
        return f"{x:.1f} {self.shown_units[0]} and {p / ps:.4g} {self.shown_units[1]}"

    def calculate(self):
        self.live.cancel()
        name, points, trouble = self.substance.get(), [], ""
        for i in (0, 1):
            try:
                point = self.point(i)
                found = phases.phase_at(name, *point)
                self.spots[i].config(text=f"{found.text}.", fg=INK)
                points.append(point)
            except ValueError as exc:
                trouble = trouble or str(exc)
                self.spots[i].config(text=f"⚠ {exc}", fg=MUTED)
        self.plot.points = points if len(points) == 2 else []
        self.plot.draw()
        if trouble:
            self.problem(trouble)
            return
        summary, lines = phases.journey(name, *points, self.words)
        self.show(f"A to B: {summary[0].lower() + summary[1:] if summary[0] != 'A' else summary}", "",
                  (*lines, "This follows the straight arrow on the diagram, whose pressure scale is logarithmic.") if lines else ())
