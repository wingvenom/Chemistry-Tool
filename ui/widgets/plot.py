"""A graph on a plain Tk canvas: points, lines, error bars, log axes, zoom and a reading under the mouse.

Only lines, ovals, polygons, rectangles and text are used, so ui.theme.canvas_image() can export it.
"""
import math
import tkinter as tk
from tkinter import filedialog

import numpy as np

from ui.theme import EDGE, HAIRLINE, INK, MUTED, WHITE, canvas_image, font

# Okabe–Ito based, so neighbours stay apart for colour-blind readers; shapes repeat the difference
COLOURS = ("#4b2e83", "#d55e00", "#009e73", "#0072b2", "#b0447e", "#8a6d00")
LEFT, RIGHT, TOP, BOTTOM = 62, 16, 30, 44
DENSE = 1500  # more points than this on screen are drawn as small dots


def ticks(low, high, about=6):
    """Round numbers between low and high."""
    span = high - low
    if not span > 0 or not math.isfinite(span):
        return [low]
    raw = span / max(1, about)
    size = 10 ** math.floor(math.log10(raw))
    step = next(size * k for k in (1, 2, 5, 10) if size * k >= raw * 0.999)
    first = math.ceil(low / step - 1e-9)
    return [n * step for n in range(first, int(math.floor(high / step + 1e-9)) + 1)]


def tick_text(value, step):
    if abs(value) < abs(step) * 1e-6:
        return "0"
    if abs(value) >= 1e5 or abs(step) < 1e-4:
        places = max(0, min(6, math.floor(math.log10(abs(value))) - math.floor(math.log10(abs(step)) + 1e-9)))
        return f"{value:.{places}e}".replace("e+0", "e").replace("e-0", "e-").replace("e+", "e")
    return f"{value:.{max(0, -math.floor(math.log10(abs(step)) + 1e-9))}f}"


def clip(x0, y0, x1, y1, box):
    """The part of a segment inside box, or None (Liang–Barsky)."""
    dx, dy, a, b = x1 - x0, y1 - y0, 0.0, 1.0
    for p, q in ((-dx, x0 - box[0]), (dx, box[2] - x0), (-dy, y0 - box[1]), (dy, box[3] - y0)):
        if p == 0:
            if q < 0:
                return None
            continue
        r = q / p
        if p < 0:
            a = max(a, r)
        else:
            b = min(b, r)
        if a > b:
            return None
    return x0 + a * dx, y0 + a * dy, x0 + b * dx, y0 + b * dy


def save_picture(plot, say, name="graph.png"):
    """Ask where to save a graph as PNG or JPEG. say(text, bad=False) reports how it went."""
    path = filedialog.asksaveasfilename(defaultextension=".png", filetypes=[("PNG", "*.png"), ("JPEG", "*.jpg")],
                                        initialfile=name)
    if not path:
        return
    plot.delete("cursor")
    try:
        canvas_image(plot).save(path)
        say(f"Saved {path}")
    except Exception as exc:  # no Pillow, or a folder that can't be written
        say(f"Save failed: {exc}", bad=True)


class Plot(tk.Canvas):
    def __init__(self, parent, height=320, on_view=None):
        super().__init__(parent, bg=WHITE, height=height, width=50, highlightthickness=1,
                         highlightbackground=EDGE, highlightcolor=EDGE, cursor="crosshair")
        self.on_view = on_view  # told when the visible range changes
        self.series, self.curves, self.marks = [], [], []
        self.x_name = self.y_name = ""
        self.style, self.log_x, self.log_y = "Points", False, False
        self.regions, self.tool = [], "zoom"  # regions: (low, high, base at low, base at high, series index)
        self.lines = []  # measured slopes: (xs, ys, [(x, y) dots], label)
        # told of a range dragged out, a limit that was moved, and an x that was clicked
        self.on_select = self.on_limit = self.on_point = None
        self.limit = None  # the (region, side) being dragged
        self.empty_text = "No data yet."
        self.view, self.start = None, None  # view is in axis units (log10 of the value on a log axis)
        self.bind("<Configure>", lambda _e: self.draw())
        self.bind("<Motion>", self.read)
        self.bind("<Leave>", lambda _e: self.delete("cursor"))
        self.bind("<ButtonPress-1>", self.press)
        self.bind("<B1-Motion>", self.drag)
        self.bind("<ButtonRelease-1>", self.release)
        self.bind("<Double-Button-1>", self.double_click)
        # "break" keeps the wheel from also scrolling the page behind
        self.bind("<MouseWheel>", lambda e: self.wheel(e, 0.8 if e.delta > 0 else 1.25))
        self.bind("<Button-4>", lambda e: self.wheel(e, 0.8))
        self.bind("<Button-5>", lambda e: self.wheel(e, 1.25))

    # ---------- what to show ----------
    def set_data(self, series, x_name="", y_name=""):
        """series: objects with name, x, y and error (or None)."""
        self.series = [(s.name, np.asarray(s.x, float), np.asarray(s.y, float),
                        None if s.error is None else np.asarray(s.error, float)) for s in series]
        self.x_name, self.y_name = x_name, y_name
        self.curves, self.marks, self.regions, self.lines = [], [], [], []
        self.reset()

    def double_click(self, _event):
        if self.tool in ("point", "between"):  # two quick clicks there are just two clicks
            return
        self.start = None
        self.reset()

    def reset(self):
        self.view = None
        self.changed()

    def changed(self):
        self.draw()
        if self.on_view:
            self.on_view()

    def axis(self, values, log):
        with np.errstate(all="ignore"):
            return np.log10(np.where(values > 0, values, np.nan)) if log else values

    def limits(self):
        """(x0, x1, y0, y1) in axis units: the zoom, or everything with a little room."""
        if self.view:
            return self.view
        found = []
        for log, pick in ((self.log_x, lambda s: [s[1]]),
                          (self.log_y, lambda s: [s[2]] if s[3] is None else [s[2] - s[3], s[2] + s[3]])):
            parts = [self.axis(v, log) for s in self.series for v in pick(s)]
            values = np.concatenate(parts) if parts else np.array([])
            values = values[np.isfinite(values)]
            low, high = (float(values.min()), float(values.max())) if len(values) else (0.0, 1.0)
            room = (high - low) * 0.05 or abs(high) * 0.1 or 1.0
            found += [low - room, high + room]
        return tuple(found)

    def x_range(self):
        """The visible x range in real units."""
        x0, x1 = self.limits()[:2]
        return (10 ** x0, 10 ** x1) if self.log_x else (x0, x1)

    def box(self):
        return LEFT, TOP, max(LEFT + 10, self.winfo_width() - RIGHT), max(TOP + 10, self.winfo_height() - BOTTOM)

    def to_screen(self, x, y):
        left, top, right, bottom = self.box()
        x0, x1, y0, y1 = self.limits()
        return left + (x - x0) / (x1 - x0) * (right - left), bottom - (y - y0) / (y1 - y0) * (bottom - top)

    def to_axis(self, px, py):
        left, top, right, bottom = self.box()
        x0, x1, y0, y1 = self.limits()
        return x0 + (px - left) / (right - left) * (x1 - x0), y0 + (bottom - py) / (bottom - top) * (y1 - y0)

    # ---------- drawing ----------
    def draw(self):
        self.delete("all")
        w, h = self.winfo_width(), self.winfo_height()
        if w < 120 or h < 100:
            return
        box = left, top, right, bottom = self.box()
        drawable = [s for s in self.series if np.isfinite(self.axis(s[1], self.log_x) + self.axis(s[2], self.log_y)).any()]
        if not drawable:
            text = "Nothing here can be shown on a log axis." if self.series else self.empty_text
            self.create_text(w / 2, h / 2, text=text, fill=MUTED, font=font(10), width=max(80, w - 60), justify=tk.CENTER)
            return
        x0, x1, y0, y1 = self.limits()
        for region in self.regions:
            self.fill_region(region, box)
        self.draw_axes(box, (x0, x1, y0, y1))
        for index, (_name, x, y, error) in enumerate(self.series):
            colour = COLOURS[index % len(COLOURS)]
            px, py = self.to_screen(self.axis(x, self.log_x), self.axis(y, self.log_y))
            if self.style != "Points":
                self.polyline(px, py, colour, box, 2)
            if error is not None:
                self.error_bars(x, y, error, colour, box)
            if self.style != "Line":
                self.points(px, py, index, colour, box)
        xs = np.linspace(x0, x1, 400)
        for curve, colour in self.curves:
            ys = self.axis(np.asarray(curve(10 ** xs if self.log_x else xs), float), self.log_y)
            px, py = self.to_screen(xs, ys)
            self.polyline(px, py, colour, box, 2)
        for number, region in enumerate(self.regions, 1):
            self.draw_limits(number, region, box)
        for xs, ys, dots, text in self.lines:
            self.draw_line(xs, ys, dots, text, box)
        for x, y, text in self.marks:
            px, py = self.to_screen(float(self.axis(np.array(x), self.log_x)), float(self.axis(np.array(y), self.log_y)))
            if left <= px <= right and top <= py <= bottom:
                self.create_line(px, py - 4, px, py - 12, fill=INK)
                self.create_text(px, max(top + 6, py - 19), text=text, fill=INK, font=font(8, "bold"))
        self.legend(w)

    def column(self, x):
        """Screen x for a real x value, or None where a log axis can't show it."""
        px = self.to_screen(float(self.axis(np.array(float(x)), self.log_x)), 0)[0]
        return px if math.isfinite(px) else None

    def fill_region(self, region, box):
        """Colour the area that was measured: between the curve and its baseline."""
        low, high, base_low, base_high, index = region
        _name, x, y, _error = self.series[index]
        order = np.argsort(x, kind="stable")
        x, y = x[order], y[order]
        x0, x1 = self.x_range()
        a, b = max(low, x0), min(high, x1)
        if a >= b:
            return
        good = np.isfinite(x) & np.isfinite(y)
        x, y = x[good], y[good]
        xs = x[(x > a) & (x < b)]
        if len(xs) > 800:
            xs = xs[::math.ceil(len(xs) / 800)]
        xs = np.concatenate([[a], xs, [b]])
        tops = np.interp(xs, x, y)
        floor = np.interp(xs, [low, high], [base_low, base_high])
        points = []
        for line, step in ((tops, 1), (floor, -1)):
            px, py = self.to_screen(self.axis(xs, self.log_x), self.axis(line, self.log_y))
            py = np.clip(np.where(np.isfinite(py), py, box[3]), box[1], box[3])
            points += [v for p in zip(px[::step].tolist(), py[::step].tolist()) for v in p]
        if all(map(math.isfinite, points)):
            self.create_polygon(*points, fill="#ddd2f0", outline="")
            self.polyline(*self.to_screen(self.axis(xs, self.log_x), self.axis(floor, self.log_y)), MUTED, box, 1)

    def draw_limits(self, number, region, box):
        left, top, right, bottom = box
        ends = [self.column(x) for x in region[:2]]
        for px in ends:
            if px is not None and left - 1 <= px <= right + 1:
                self.create_line(px, top, px, bottom, fill="#a997cd", dash=(4, 3))
                if self.tool == "integrate":  # something to take hold of
                    self.create_rectangle(px - 4, bottom - 20, px + 4, bottom - 4, fill="#4b2e83", outline=WHITE)
        if None not in ends and max(ends[0], left) < min(ends[1], right):
            self.create_text((max(ends[0], left) + min(ends[1], right)) / 2, bottom - 12, text=number, fill="#4b2e83",
                             font=font(9, "bold"))

    def draw_line(self, xs, ys, dots, text, box):
        """A tangent or the line between two points, with a dot where it was measured."""
        left, top, right, bottom = box
        if len(xs):
            self.polyline(*self.to_screen(self.axis(xs, self.log_x), self.axis(ys, self.log_y)), "#a8761c", box, 2)
        seen = []
        for x, y in dots:
            px, py = (float(v) for v in self.to_screen(self.axis(np.array(float(x)), self.log_x),
                                                       self.axis(np.array(float(y)), self.log_y)))
            if left - 1 <= px <= right + 1 and top - 1 <= py <= bottom + 1:
                self.create_oval(px - 5, py - 5, px + 5, py + 5, fill="#f0d9a0", outline="#a8761c", width=2)
                seen.append((px, py))
        if seen and text:
            px, py = seen[-1]
            self.create_text(px + 9 if px < right - 30 else px - 9, py - 11 if py > top + 20 else py + 11, text=text,
                             anchor="w" if px < right - 30 else "e", fill="#7d5510", font=font(9, "bold"))

    def draw_axes(self, box, limits):
        left, top, right, bottom = box
        x0, x1, y0, y1 = limits
        for vertical, low, high, log, room in ((False, x0, x1, self.log_x, (right - left) / 90),
                                               (True, y0, y1, self.log_y, (bottom - top) / 32)):
            if log and high - low >= 1:
                step = max(1, math.ceil((high - low) / max(2, room)))
                marks = [(n, f"1e{n}" if not -3 <= n <= 4 else f"{10.0 ** n:g}")
                         for n in range(math.ceil(low - 1e-9), math.floor(high + 1e-9) + 1, step)]
            elif log:
                values = ticks(10 ** low, 10 ** high, max(2, int(room)))
                marks = [(math.log10(v), f"{v:.4g}") for v in values if v > 0]
            else:
                values = ticks(low, high, max(2, int(room)))
                step = values[1] - values[0] if len(values) > 1 else 1
                marks = [(v, tick_text(v, step)) for v in values]
            for value, text in marks:
                px, py = self.to_screen(x0 if vertical else value, value if vertical else y0)
                if vertical:
                    self.create_line(left, py, right, py, fill=HAIRLINE)
                    self.create_text(left - 7, py, text=text, anchor="e", fill=MUTED, font=font(8))
                else:
                    self.create_line(px, bottom, px, bottom + 4, fill=MUTED)
                    self.create_text(px, bottom + 13, text=text, fill=MUTED, font=font(8))
        self.create_line(left, top, left, bottom, right, bottom, fill=MUTED)
        self.create_text((left + right) / 2, bottom + 31, text=self.x_name, fill=INK, font=font(9))
        if self.y_name:
            self.create_text(10, 14, text=self.y_name, anchor="w", fill=INK, font=font(9))

    def legend(self, width):
        if len(self.series) < 2:
            return
        x = width - RIGHT
        shown = list(enumerate(self.series))[:8]
        for index, series in reversed(shown):
            name = series[0] if len(series[0]) <= 18 else series[0][:17] + "…"
            item = self.create_text(x, 14, text=name, anchor="e", fill=INK, font=font(8))
            x = self.bbox(item)[0] - 9
            if x < LEFT + 60:
                self.delete(item)
                return
            self.marker(x, 14, index, COLOURS[index % len(COLOURS)], 4)
            x -= 14

    def marker(self, x, y, index, colour, r):
        shape = index // len(COLOURS) % 2 + index % 4
        if shape == 0:
            self.create_oval(x - r, y - r, x + r, y + r, fill=colour, outline=WHITE)
        elif shape == 1:
            self.create_rectangle(x - r, y - r, x + r, y + r, fill=colour, outline=WHITE)
        elif shape == 2:
            self.create_polygon(x, y - r - 1, x + r + 1, y + r, x - r - 1, y + r, fill=colour, outline=WHITE)
        else:
            self.create_polygon(x, y - r - 1, x + r + 1, y, x, y + r + 1, x - r - 1, y, fill=colour, outline=WHITE)

    def points(self, px, py, index, colour, box):
        inside = np.isfinite(px) & np.isfinite(py) & (px >= box[0]) & (px <= box[2]) & (py >= box[1]) & (py <= box[3])
        px, py = px[inside], py[inside]
        if len(px) <= DENSE:
            for x, y in zip(px.tolist(), py.tolist()):
                self.marker(x, y, index, colour, 4 if len(px) < 200 else 3)
            return
        # many points: one dot per pixel is all that can be seen
        for x, y in np.unique(np.column_stack([px // 2 * 2, py // 2 * 2]), axis=0).tolist():
            self.create_rectangle(x, y, x + 2, y + 2, fill=colour, outline="")

    def polyline(self, px, py, colour, box, width):
        """Joined in file order, so loops such as cyclic voltammograms stay loops."""
        limit = 4 * max(200, box[2] - box[0])
        if len(px) > 2 * limit:  # keep the lowest and highest of each bunch, so no peak is lost
            size = math.ceil(len(px) / (limit / 2))
            keep = []
            for start in range(0, len(px), size):
                part = py[start:start + size]
                if np.isfinite(part).any():
                    keep += sorted({start + int(np.nanargmin(part)), start + int(np.nanargmax(part))})
            px, py = px[keep], py[keep]
        run = []

        def finish():
            if len(run) >= 4:
                self.create_line(*run, fill=colour, width=width, capstyle=tk.ROUND, joinstyle=tk.ROUND)
            run.clear()

        points = list(zip(px.tolist(), py.tolist()))
        for (ax, ay), (bx, by) in zip(points, points[1:]):
            part = clip(ax, ay, bx, by, box) if math.isfinite(ax + ay + bx + by) else None
            if part is None:
                finish()
                continue
            if run and (abs(run[-2] - part[0]) > 0.01 or abs(run[-1] - part[1]) > 0.01):
                finish()
            if not run:
                run += part[:2]
            run += part[2:]
        finish()

    def error_bars(self, x, y, error, colour, box):
        if len(x) > DENSE:
            return
        ax = self.axis(x, self.log_x)
        low, high = self.axis(y - error, self.log_y), self.axis(y + error, self.log_y)
        for a, lo, hi, e in zip(ax.tolist(), low.tolist(), high.tolist(), error.tolist()):
            if not e or not math.isfinite(a + hi):
                continue
            px, top = self.to_screen(a, hi)
            bottom = self.to_screen(a, lo)[1] if math.isfinite(lo) else box[3]
            part = clip(px, top, px, bottom, box)
            if part:
                self.create_line(*part, fill=colour)
                for end, py in ((top, part[1]), (bottom, part[3])):
                    if abs(end - py) < 0.01:
                        self.create_line(px - 4, py, px + 4, py, fill=colour)

    # ---------- mouse ----------
    def read(self, e):
        """Show the nearest point, if there is one close by."""
        self.delete("cursor")
        self.config(cursor="sb_h_double_arrow" if self.limit_at(e.x, e.y) else "crosshair")
        left, top, right, bottom = self.box()
        if not self.series or not (left <= e.x <= right and top <= e.y <= bottom):
            return
        best = None
        for index, (name, x, y, _error) in enumerate(self.series):
            px, py = self.to_screen(self.axis(x, self.log_x), self.axis(y, self.log_y))
            far = (px - e.x) ** 2 + (py - e.y) ** 2
            if np.isfinite(far).any():
                i = int(np.nanargmin(far))
                if best is None or far[i] < best[0]:
                    best = float(far[i]), name, float(x[i]), float(y[i]), float(px[i]), float(py[i]), index
        if best is None or best[0] > 30 ** 2:
            return
        _, name, x, y, px, py, index = best
        self.create_line(px, top, px, bottom, fill=COLOURS[index % len(COLOURS)], dash=(3, 3), tags="cursor")
        self.create_oval(px - 6, py - 6, px + 6, py + 6, outline=INK, tags="cursor")
        text = f"{x:.6g},  {y:.6g}" + (f"   {name[:24]}" if len(self.series) > 1 else "")
        on_right = px < (left + right) / 2
        item = self.create_text(px + (10 if on_right else -10), max(top + 12, py - 16), text=text, fill=WHITE,
                                font=font(9), anchor="w" if on_right else "e", tags="cursor")
        x0, y0, x1, y1 = self.bbox(item)
        self.tag_lower(self.create_rectangle(x0 - 5, y0 - 2, x1 + 5, y1 + 2, fill=INK, outline="", tags="cursor"), item)

    def limit_at(self, px, py):
        """(region number, 0 or 1) for a limit under the mouse, when integrating."""
        left, top, right, bottom = self.box()
        if self.tool != "integrate" or not top <= py <= bottom:
            return None
        near = [(abs(at - px), n, side) for n, region in enumerate(self.regions) for side in (0, 1)
                if (at := self.column(region[side])) is not None and abs(at - px) <= 6 and left - 1 <= at <= right + 1]
        return min(near)[1:] if near else None

    def value_at(self, px):
        """The real x under a screen position, kept inside the graph."""
        left, _, right, _ = self.box()
        x = self.to_axis(max(left, min(right, px)), 0)[0]
        return 10 ** x if self.log_x else x

    def press(self, e):
        self.limit = self.limit_at(e.x, e.y) if self.series else None
        self.start = (e.x, e.y) if self.series and not self.limit else None

    def drag(self, e):
        self.delete("cursor")
        _, top, _, bottom = self.box()
        if self.limit:
            px = self.column(self.value_at(e.x))
            self.create_line(px, top, px, bottom, fill=INK, width=2, tags="cursor")
        elif self.start and self.tool == "between":
            self.create_line(*self.start, e.x, e.y, fill="#4b2e83", width=2, tags="cursor")
        elif self.start and self.tool == "point":
            pass
        elif self.start and self.tool == "integrate":
            a, b = (self.column(self.value_at(x)) for x in (self.start[0], e.x))
            self.create_rectangle(a, top, b, bottom, outline="#4b2e83", width=2, tags="cursor")
        elif self.start:
            self.create_rectangle(*self.start, e.x, e.y, outline=INK, dash=(4, 3), tags="cursor")

    def release(self, e):
        (start, self.start), (limit, self.limit) = (self.start, None), (self.limit, None)
        self.delete("cursor")
        if limit:
            if self.on_limit:
                self.on_limit(*limit, self.value_at(e.x))
            return
        if self.tool == "point" or self.tool == "between" and start and abs(e.x - start[0]) <= 4:
            if start and self.on_point:
                self.on_point(self.value_at(e.x))
            return
        if self.tool in ("integrate", "between"):
            if start and abs(e.x - start[0]) > 4 and self.on_select:
                self.on_select(*sorted((self.value_at(start[0]), self.value_at(e.x))))
            return
        if start and abs(e.x - start[0]) > 8 and abs(e.y - start[1]) > 8:
            (ax, ay), (bx, by) = self.to_axis(*start), self.to_axis(e.x, e.y)
            self.zoom_to(min(ax, bx), max(ax, bx), min(ay, by), max(ay, by))

    def zoom_to(self, x0, x1, y0, y1):
        # stop where float spacing would leave the axis with nothing to label
        if x1 - x0 > 1e-9 * max(1e-12, abs(x0), abs(x1)) and y1 - y0 > 1e-9 * max(1e-12, abs(y0), abs(y1)):
            self.view = (x0, x1, y0, y1)
            self.changed()

    def wheel(self, e, factor):
        if self.series:
            x, y = self.to_axis(e.x, e.y)
            x0, x1, y0, y1 = self.limits()
            if (x1 - x0) * factor < 1e6 * max(1e-300, self.full_width()):
                self.zoom_to(x - (x - x0) * factor, x + (x1 - x) * factor, y - (y - y0) * factor, y + (y1 - y) * factor)
        return "break"

    def full_width(self):
        view, self.view = self.view, None
        x0, x1, _, _ = self.limits()
        self.view = view
        return x1 - x0
