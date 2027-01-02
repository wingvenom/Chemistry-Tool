"""Nuclear decay, binding energy, hydrogen's lines and the photoelectric effect. Maths lives in engines/nuclear.py and atoms.py."""
import tkinter as tk
from tkinter import ttk
from types import SimpleNamespace

from engines import atoms, nuclear
from ui.theme import EDGE, ERROR, INK, MUTED, PURPLE, SUCCESS, WHITE, font
from ui.widgets.flow import Choices, Flow, fit
from ui.widgets.phase_cards import read_number
from ui.widgets.plot import Plot, save_picture, tick_text, ticks
from ui.widgets.thermo_cards import AnswerCard


class PictureCard(AnswerCard):
    """A card whose pictures sit between the answer and the working."""

    def __init__(self, parent, work_lines):
        self.pictures = []
        super().__init__(parent, work_lines)
        row = int(self.box.grid_info()["row"]) + 1
        for widget in (*self.pictures, self.work, self.credit):
            widget.grid(row=row, column=0, sticky="ew", pady=(6, 0))
            row += 1

    def row(self, title, text="", units=(), width=10):
        """A labelled box, and its units when there are any. Returns (row, box, units)."""
        line = tk.Frame(self, bg=WHITE)
        line.grid(sticky="ew", pady=2)
        line.columnconfigure(1, weight=1)
        tk.Label(line, text=title, bg=WHITE, fg=INK, anchor="w").grid(row=0, column=0, sticky="w", padx=(0, 6))
        box = self.entry(line, text, width)
        box.grid(row=0, column=1, sticky="ew")
        pick = None
        if units:
            pick = fit(ttk.Combobox(line, values=list(units), state="readonly"))
            pick.current(0)
            pick.bind("<<ComboboxSelected>>", self.live)
            pick.grid(row=0, column=2, padx=(6, 0))
        return line, box, pick

    def choice(self, title, values, command):
        line = tk.Frame(self, bg=WHITE)
        line.grid(sticky="ew", pady=2)
        line.columnconfigure(1, weight=1)
        tk.Label(line, text=title, bg=WHITE, fg=MUTED).grid(row=0, column=0, sticky="n", padx=(0, 6), pady=(5, 0))
        pick = Choices(line, values, command=command)
        pick.grid(row=0, column=1, sticky="ew")
        return pick


# ---------- nuclei ----------
class DecayCard(PictureCard):
    source = nuclear.SOURCE

    def build(self):
        _, self.nuclide, _ = self.row("Nuclide", "U-238")
        self.mode = self.choice("Decay", nuclear.DECAYS, self.calculate)
        self.note("Write the symbol and mass number, such as C-14, or Tc-99m for an excited state.").grid(sticky="ew", pady=(4, 0))

    def load_example(self, raw):
        self.nuclide.var.set(raw["nuclide"][0])
        self.mode.set(raw["mode"][0])
        self.calculate()

    def calculate(self):
        self.live.cancel()
        self.mark(self.nuclide, False)
        try:
            found = nuclear.decay(self.nuclide.get(), self.mode.get())
        except ValueError as exc:
            self.mark(self.nuclide, bool(self.nuclide.get().strip()))
            self.problem(exc, bool(self.nuclide.get().strip()))
            return
        self.show(found.answer, found.note, found.steps)


class DecayTimeCard(PictureCard):
    source = nuclear.SOURCE
    TARGETS = {"Amount left": "left", "Time passed": "time", "Starting amount": "start", "Half-life": "half"}
    WAYS = ("From the isotope table", "Type my own")

    def build(self):
        self.target = self.choice("Solve for", self.TARGETS, self.switch)
        self.way = self.choice("Half-life", self.WAYS, self.switch)
        self.rows, self.boxes, self.units = {}, {}, {}
        for key, title, text, units in (
                ("nuclide", "Nuclide", "C-14", ()), ("half", "Half-life", "", nuclear.DECAY_TIME),
                ("start", "Starting amount", "100", ()), ("left", "Amount left", "", ()),
                ("time", "Time passed", "11400", nuclear.DECAY_TIME)):
            self.rows[key], self.boxes[key], self.units[key] = self.row(title, text, units)
        self.units["time"].set("years")
        self.units["half"].set("years")
        self.note("Use any unit for the amounts (g, mol, atoms, Bq or %), as long as both are the same.").grid(sticky="ew", pady=(4, 0))
        holder = tk.Frame(self, bg=WHITE)
        holder.columnconfigure(0, weight=1)
        tools = tk.Frame(holder, bg=WHITE)
        tools.grid(sticky="ew")
        tools.columnconfigure(0, weight=1)
        self.scale = Choices(tools, ("Normal axis", "Semi-log axis"), command=self.draw)
        self.scale.grid(row=0, column=0, sticky="ew")
        self.save = ttk.Button(tools, text="Save picture", command=self.export, style="Small.TButton", takefocus=False)
        self.save.grid(row=0, column=1, sticky="ne", padx=(6, 0))
        self.plot = Plot(holder, height=230)
        self.plot.style, self.plot.empty_text = "Line", "The decay curve appears here."
        self.plot.grid(sticky="ew", pady=(4, 0))
        self.saved = self.note("", holder, 9)
        self.saved.grid(sticky="ew")
        self.saved.grid_remove()
        self.pictures, self.found = [holder], None
        self.arrange()

    def arrange(self):
        """Show only the boxes that are needed."""
        target = self.TARGETS[self.target.get()]
        table = self.way.get() == self.WAYS[0]
        wanted = {"nuclide": target != "half" and table, "half": target != "half" and not table}
        for key, row in self.rows.items():
            row.grid() if wanted.get(key, key != target) else row.grid_remove()
        self.way.master.grid() if target != "half" else self.way.master.grid_remove()

    def switch(self):
        self.arrange()
        self.calculate()

    def load_example(self, raw):
        self.target.choice.set("Amount left")
        self.way.choice.set(self.WAYS[0])
        for key, (text, unit) in raw.items():
            self.boxes[key].var.set(text)
            if self.units[key]:
                self.units[key].set(unit)
        self.switch()

    def calculate(self):
        self.live.cancel()
        self.found = None
        target, values = self.TARGETS[self.target.get()], {}
        try:
            for key, row in self.rows.items():
                box = self.boxes[key]
                self.mark(box, False)
                if not row.winfo_manager():
                    continue
                if key == "nuclide":
                    self.reading = box
                    values["half"] = nuclear.half_life(box.get())
                    continue
                self.reading = box
                value = read_number(box, {"half": "The half-life", "start": "The starting amount", "left": "The amount left",
                                          "time": "The time passed"}[key])
                values[key] = value * (nuclear.DECAY_TIME[self.units[key].get()][0] if self.units[key] else 1)
            self.reading = None
            answer, steps = nuclear.decay_solve(target, **values)
        except ValueError as exc:
            typed = self.reading is None or bool(self.reading.get().strip())
            if self.reading is not None:
                self.mark(self.reading, typed)
            self.problem(exc, typed)
            self.draw()
            return
        values[target] = answer
        self.found = values
        shown = nuclear.show_time(answer) if target in ("time", "half") else f"{answer:.5g}"
        percent = f"{100 * values['left'] / values['start']:.4g} % is left"
        about = f"{percent} after {values['time'] / values['half']:.4g} half-lives (t½ = {nuclear.show_time(values['half'])})"
        self.show(f"{self.target.get()} = {shown}", about, steps)
        self.draw()

    def export(self):
        """Save the graph, named after the nuclide when there is one."""
        about = nuclear.read_nuclide(self.boxes["nuclide"].get()).name if self.rows["nuclide"].winfo_manager() else ""
        save_picture(self.plot, self.say, f"{about or 'Decay'}-curve.png")

    def say(self, text, bad=False):
        self.saved.config(text=text, fg=ERROR if bad else SUCCESS)
        self.saved.grid()

    def draw(self):
        plot = self.plot
        self.saved.grid_remove()
        self.save.state(["!disabled" if self.found else "disabled"])
        plot.log_y = self.scale.get() == "Semi-log axis"
        if not self.found:
            plot.set_data([])
            return
        half, start, time = (self.found[k] for k in ("half", "start", "time"))
        unit = nuclear.show_time(half).split(" ", 1)[1]
        size = nuclear.DECAY_TIME[unit][0]
        times, amounts = nuclear.decay_curve(half, start, max(5 * half, 1.15 * time))
        plot.set_data([SimpleNamespace(name="Amount", x=[t / size for t in times], y=amounts, error=None)],
                      f"Time ({unit})", "Amount left" + (", log scale: a straight line" if plot.log_y else ""))
        plot.marks = [(half / size, start / 2, "t½"), (time / size, self.found["left"], "answer")]
        plot.draw()


class BindingCard(PictureCard):
    source = nuclear.SOURCE + ". Far from the stable isotopes some masses are estimates"

    def build(self):
        _, self.nuclide, _ = self.row("Nuclide", "He-4")

    def load_example(self, raw):
        self.nuclide.var.set(raw["nuclide"][0])
        self.calculate()

    def calculate(self):
        self.live.cancel()
        self.mark(self.nuclide, False)
        try:
            found = nuclear.binding(self.nuclide.get())
        except ValueError as exc:
            self.mark(self.nuclide, bool(self.nuclide.get().strip()))
            self.problem(exc, bool(self.nuclide.get().strip()))
            return
        self.show(found.answer, "", found.steps)


# ---------- light ----------
class LevelPicture(tk.Canvas):
    """Hydrogen's energy levels to scale, with an arrow for the jump."""

    def __init__(self, parent, height=210):
        super().__init__(parent, bg=WHITE, height=height, width=50, highlightthickness=1, highlightbackground=EDGE)
        self.line = None
        self.bind("<Configure>", lambda _e: self.draw())

    def show(self, line):
        self.line = line
        self.draw()

    def draw(self):
        self.delete("all")
        w, h = self.winfo_width(), self.winfo_height()
        if w < 120:
            return
        if not self.line:
            self.create_text(w / 2, h / 2, text="The energy levels appear here.", fill=MUTED, font=font(10))
            return
        chosen = (self.line.start, self.line.end)
        low = atoms.hydrogen_energy(min(chosen))  # lower levels are left out, so the jump fills the picture
        top, bottom, left, right = 34, h - 20, 48, w - 92
        place = lambda energy: bottom + (top - bottom) * (energy - low) / -low
        self.create_text(10, 12, text="Energy levels of hydrogen", anchor="w", fill=INK, font=font(9))
        self.create_line(left, top, right, top, fill=MUTED, dash=(3, 3))
        used = []
        for n in (*sorted(chosen), *(k for k in range(min(chosen), max(8, max(chosen)) + 1) if k not in chosen)):
            y, big = place(atoms.hydrogen_energy(n)), n in chosen
            if not big and any(abs(y - other) < 2 for other in used):
                continue
            self.create_line(left, y, right, y, fill=PURPLE if big else EDGE, width=2 if big else 1)
            # a label is moved down a little when the one above it is in the way, and left out when that isn't enough
            words = y
            if all(abs(words - other) >= 14 for other in used) or big:
                while any(abs(words - other) < 14 for other in used):
                    words -= 1
                self.create_text(left - 6, words, text=f"n={n}", anchor="e", fill=INK if big else MUTED, font=font(8, "bold" if big else "normal"))
                energy = f"{atoms.hydrogen_energy(n):.3g} eV".replace("-", "−", 1)
                self.create_text(right + 6, words, text=energy, anchor="w", fill=INK if big else MUTED, font=font(8))
                used.append(words)
        if all(abs(top - other) >= 14 for other in used):
            self.create_text(right + 6, top, text="0 eV (free)", anchor="w", fill=MUTED, font=font(8))
        x, first, last = (left + right) / 2, place(atoms.hydrogen_energy(self.line.start)), place(atoms.hydrogen_energy(self.line.end))
        self.create_line(x, first, x, last, fill=PURPLE, width=3, arrow=tk.LAST)
        words = f"{'absorbs' if self.line.absorbed else 'emits'} {self.line.energy:.3g} eV"
        self.create_text(x + 8, (first + last) / 2, text=words, anchor="w", fill=PURPLE, font=font(9, "bold"))


class SpectrumPlot(Plot):
    """One series of hydrogen's lines along a wavelength axis. Emission is bright on dark, absorption dark on bright."""

    def __init__(self, parent, height=130):
        super().__init__(parent, height=height)
        self.line, self.lines_shown = None, []
        self.empty_text = "The spectrum appears here."

    def show(self, line):
        self.line, self.view = line, None
        if line:
            low = min(line.start, line.end)
            uppers = sorted({*range(low + 1, min(low + 8, atoms.MOST_LEVEL) + 1), max(line.start, line.end)})
            self.lines_shown = [(n, atoms.hydrogen_line(n, low).nm) for n in uppers]
        self.draw()

    def limits(self):
        if self.view:
            return *self.view[:2], 0, 1
        if not self.line:
            return 0, 1, 0, 1
        waves = [nm for _, nm in self.lines_shown]
        low, high = min(waves), max(waves)
        room = 0.06 * (high - low) or 0.02 * high  # only one line, just below the highest level allowed
        return low - room, high + room, 0, 1

    def draw(self):
        self.delete("all")
        w, h = self.winfo_width(), self.winfo_height()
        if w < 120 or h < 60:
            return
        if not self.line:
            self.create_text(w / 2, h / 2, text=self.empty_text, fill=MUTED, font=font(10))
            return
        left, top, right, bottom = self.box()
        x0, x1, *_ = self.limits()
        chosen, dark = self.line, not self.line.absorbed
        self.create_rectangle(left, top, right, bottom, fill="#17131f" if dark else "#dcdcdc", outline="")
        if not dark:
            step = 3
            for x in range(int(left), int(right), step):  # the rainbow, where the axis crosses it
                nm = x0 + (x - left) / (right - left) * (x1 - x0)
                if atoms.VISIBLE[0] <= nm <= atoms.VISIBLE[1]:
                    self.create_rectangle(x, top, min(x + step, right), bottom, fill=atoms.light_rgb(nm), outline="")
        for n, nm in self.lines_shown:
            if not x0 <= nm <= x1:
                continue
            x = self.to_screen(nm, 0)[0]
            big = n == max(chosen.start, chosen.end)
            self.create_line(x, top, x, bottom, fill=atoms.light_rgb(nm) if dark else "#000000", width=4 if big else 1)
            if big:
                words = self.create_text(x, top - 8, text=f"{nm:.5g} nm", fill=PURPLE, font=font(9, "bold"))
                box = self.bbox(words)
                self.move(words, max(0, 4 - box[0]) - max(0, box[2] - w + 4), 0)
        values = ticks(x0, x1, max(2, int((right - left) / 80)))
        step = values[1] - values[0] if len(values) > 1 else 1
        for value in values:
            x = self.to_screen(value, 0)[0]
            self.create_line(x, bottom, x, bottom + 4, fill=MUTED)
            self.create_text(x, bottom + 13, text=tick_text(value, step), fill=MUTED, font=font(8))
        self.create_text((left + right) / 2, bottom + 31, text="Wavelength (nm)", fill=INK, font=font(9))

    def read(self, e):
        """Name the line nearest the mouse."""
        self.delete("cursor")
        if not self.line:
            return
        left, top, right, bottom = self.box()
        near = min(((abs(self.to_screen(nm, 0)[0] - e.x), n, nm) for n, nm in self.lines_shown), default=None)
        if not near or near[0] > 12 or not (left <= e.x <= right and top <= e.y <= bottom):
            return
        _, n, nm = near
        x, low = self.to_screen(nm, 0)[0], min(self.line.start, self.line.end)
        words = f"n = {n} and {low}:  {nm:.5g} nm, {atoms.light_region(nm)}"
        side = x < (left + right) / 2
        item = self.create_text(x + (10 if side else -10), (top + bottom) / 2, text=words, fill=WHITE, font=font(9),
                                anchor="w" if side else "e", tags="cursor")
        a, b, c, d = self.bbox(item)
        self.tag_lower(self.create_rectangle(a - 5, b - 2, c + 5, d + 2, fill=INK, outline=WHITE, tags="cursor"), item)


class HydrogenCard(PictureCard):
    source = atoms.HYDROGEN_SOURCE

    def build(self):
        top = Flow(self, gap=10)
        top.grid(sticky="ew")
        self.boxes = {}
        for key, name, text in (("start", "Electron starts at n =", "3"), ("end", "and ends at n =", "2")):
            part = tk.Frame(top, bg=WHITE)
            tk.Label(part, text=name, bg=WHITE, fg=INK).pack(side=tk.LEFT, padx=(0, 4))
            self.boxes[key] = self.entry(part, text, 5)
            self.boxes[key].pack(side=tk.LEFT)
        self.swap = ttk.Button(top, text="Swap", style="Small.TButton", command=self.turn_round, takefocus=False)
        top.arrange()
        self.levels = LevelPicture(self)
        self.spectrum = SpectrumPlot(self)
        self.pictures = [self.levels, self.spectrum, self.note("Lines outside the visible range are drawn in grey.", size=9)]

    def turn_round(self):
        first, last = self.boxes["start"].get(), self.boxes["end"].get()
        self.boxes["start"].var.set(last)
        self.boxes["end"].var.set(first)
        self.calculate()

    def load_example(self, raw):
        for key, box in self.boxes.items():
            box.var.set(raw[key][0])
        self.calculate()

    def calculate(self):
        self.live.cancel()
        for box in self.boxes.values():
            self.mark(box, False)
        try:
            levels = [read_number(self.boxes[k], name) for k, name in (("start", "The starting level"), ("end", "The final level"))]
            found = atoms.hydrogen_line(*levels)
        except ValueError as exc:
            self.problem(exc, all(box.get().strip() for box in self.boxes.values()))
            found = None
        else:
            self.show(found.answer, f"Part of the {found.series} series" if found.series else "", found.steps)
        self.levels.show(found)
        self.spectrum.show(found)


class PhotoelectricCard(PictureCard):
    source = f"work functions from {atoms.WORK_SOURCE}. Published values differ by a few tenths of an eV"

    def build(self):
        _, self.light, self.light_unit = self.row("Wavelength or frequency", "400", atoms.LIGHT_UNITS)
        _, self.work_box, self.work_unit = self.row("Work function φ", "2.28", atoms.WORK_UNITS)
        self.metal = self.choice("Metal", atoms.WORK_FUNCTIONS, self.use_metal)
        self.metal.choice.set("Na")
        self.filling = False
        self.work_box.var.trace_add("write", self.own_value)
        self.work_unit.bind("<<ComboboxSelected>>", self.own_value, add="+")

    def use_metal(self):
        self.filling = True
        self.work_unit.set("eV")
        self.work_box.var.set(f"{atoms.WORK_FUNCTIONS[self.metal.get()]:g}")
        self.filling = False
        self.calculate()

    def own_value(self, *_event):
        """No metal stays picked once its value has been typed over."""
        if not self.filling:
            value = self.work_box.get().strip()
            self.metal.choice.set(next((m for m, ev in atoms.WORK_FUNCTIONS.items()
                                        if value == f"{ev:g}" and self.work_unit.get() == "eV"), ""))

    def load_example(self, raw):
        self.light.var.set(raw["light"][0])
        self.light_unit.set(raw["light"][1])
        self.work_unit.set(raw["work"][1])
        self.work_box.var.set(raw["work"][0])
        self.calculate()

    def calculate(self):
        self.live.cancel()
        box = self.light
        for each in (self.light, self.work_box):
            self.mark(each, False)
        try:
            light = read_number(box, "The wavelength or frequency")
            box = self.work_box
            work = read_number(box, "The work function") * atoms.WORK_UNITS[self.work_unit.get()][0]
            box = None
            found = atoms.photoelectric_from(light, self.light_unit.get(), work)
        except ValueError as exc:
            typed = box is None or bool(box.get().strip())
            if box is not None:
                self.mark(box, typed)
            self.problem(exc, typed)
            return
        self.show(found.answer, f"Photon energy = {found.photon:#.4g} eV", found.steps)
