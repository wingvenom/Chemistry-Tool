"""Choose the numbers in a file by eye: drag one bar to where they start and another to where they end."""
import tkinter as tk
from tkinter import messagebox, simpledialog, ttk

from engines import table_import as ti
from ui.panels.widgets import Debounce
from ui.theme import (ACTIVE, BAR, CARD, EDGE, ERROR, ERROR_BG, INK, MUTED, PURPLE, UI_FONT, WHITE, apply_theme,
                      font, hairline)
from ui.widgets.flow import Choices, Flow, fit
from ui.widgets.plot import Plot

ROW, HEAD, GUTTER = 22, 46, 54
NEXT = {"": "X", "X": "Y", "Y": "±", "±": ""}
LOOKS = {"X": (PURPLE, WHITE, "X"), "Y": (ACTIVE, PURPLE, "Y"), "±": ("#efe8d8", INK, "± error"), "": (WHITE, MUTED, "ignore")}
NAMED = "#f4eddc"  # the row the column names come from
MARKS = {"1.5": ".", "1,5": ","}


class Importer(tk.Frame):
    """Covers the window until the data is taken or the import is cancelled.

    load(sheet, delimiter, decimal) gives an engines.table_import.Table; on_done(DataSet) gets the result.
    """

    def __init__(self, root, load, title, on_done):
        self.table = load(None, None, None)  # a file that can't be read raises before anything is built
        super().__init__(root, bg=CARD)
        apply_theme(self)
        self.load, self.title, self.on_done = load, title, on_done
        self.top, self.left, self.dragging, self.scroll_job = 0, 0, None, None
        self.header_fixed = False
        self.build()
        self.guess()
        self.place(x=0, y=0, relwidth=1, relheight=1)
        self.lift()
        self.grid_view.focus_set()

    # ---------- layout ----------
    def build(self):
        tk.Frame(self, bg=PURPLE, height=3).pack(fill=tk.X)
        head = tk.Frame(self, bg=CARD, padx=16, pady=10)
        head.pack(fill=tk.X)
        tk.Label(head, text="Import data", bg=CARD, fg=INK, font=font(13, "bold")).pack(side=tk.LEFT)
        tk.Label(head, text=self.title, bg=CARD, fg=MUTED, font=UI_FONT).pack(side=tk.LEFT, padx=10)
        hairline(self).pack(fill=tk.X)

        options = Flow(self, CARD, gap=10)
        options.pack(fill=tk.X, padx=16, pady=8)

        def choice(label, values, current, command, buttons=False):
            pair = tk.Frame(options, bg=CARD)
            tk.Label(pair, text=label, bg=CARD, fg=MUTED, font=font(9)).pack(side=tk.LEFT, padx=(0, 6))
            if buttons:
                box = Choices(pair, values, lambda: (self.grid_view.focus_set(), command()), bg=CARD)
                box.set(current)
                box.config(width=sum(c.winfo_reqwidth() + 4 for c in box.winfo_children()))
            else:
                box = ttk.Combobox(pair, values=values, state="readonly")
                box.set(current)
                fit(box)
                box.bind("<<ComboboxSelected>>", lambda _e: (box.selection_clear(), self.grid_view.focus_set(), command()))
            box.pack(side=tk.LEFT)
            box.pair = pair
            return box

        self.sheet = self.delimiter = self.decimal = None
        if self.table.sheets:
            self.sheet = choice("Sheet", self.table.sheets, self.table.sheet, self.reload)
        else:
            self.delimiter = choice("Columns split by", list(ti.DELIMITERS), self.delimiter_name(), self.reload, True)
            self.decimal = choice("Decimals look like", list(MARKS), "1,5" if self.table.decimal == "," else "1.5",
                                  self.reload, True)
        self.options = options
        self.preset = choice("Preset", ["Choose…", *ti.load_presets()], "Choose…", self.use_preset)
        ttk.Button(options, text="Save as preset", style="Small.TButton", takefocus=False, command=self.save_preset)
        self.list_presets()

        # the buttons are packed before the grid, so a short window never hides them
        foot = tk.Frame(self, bg=CARD, padx=16, pady=10)
        foot.pack(side=tk.BOTTOM, fill=tk.X)
        hairline(self).pack(side=tk.BOTTOM, fill=tk.X)
        self.use = ttk.Button(foot, text="Use this data", style="Primary.TButton", command=self.finish)
        self.use.pack(side=tk.RIGHT)
        ttk.Button(foot, text="Cancel", command=self.destroy).pack(side=tk.RIGHT, padx=8)
        self.rows = {}
        for key, label in (("first", "Numbers from row"), ("last", "to row")):
            tk.Label(foot, text=label, bg=CARD, fg=INK, font=UI_FONT).pack(side=tk.LEFT, padx=(0, 6))
            box = tk.Entry(foot, width=7, justify=tk.RIGHT, font=UI_FONT, relief=tk.FLAT, bd=4, bg=WHITE, fg=INK,
                           highlightthickness=1, highlightbackground=EDGE, highlightcolor=PURPLE)
            box.pack(side=tk.LEFT, padx=(0, 10))
            for event in ("<Return>", "<FocusOut>"):
                box.bind(event, lambda _e, k=key: self.typed(k))
            self.rows[key] = box

        self.status = tk.Label(self, bg=CARD, fg=MUTED, font=UI_FONT, anchor="w", padx=16, justify=tk.LEFT)
        self.status.pack(side=tk.BOTTOM, fill=tk.X, pady=(0, 6))
        body = tk.Frame(self, bg=CARD, padx=16)
        body.pack(fill=tk.BOTH, expand=True)
        body.rowconfigure(1, weight=1)
        body.columnconfigure(0, weight=3, uniform="half")
        body.columnconfigure(2, weight=2, uniform="half")
        self.help = tk.Label(body, bg=CARD, fg=MUTED, font=font(9), anchor="w", justify=tk.LEFT, text=(
            "Drag the purple bars to where the numbers start and end. Click a column heading to change what it is. "
            "Click a row above the numbers to take the column names from it."))
        self.help.grid(row=0, column=0, columnspan=3, sticky="ew", pady=(0, 6))
        self.help.bind("<Configure>", lambda e: self.help.config(wraplength=max(200, e.width - 10)))
        self.grid_view = tk.Canvas(body, bg=WHITE, highlightthickness=1, highlightbackground=EDGE, highlightcolor=EDGE,
                                   width=50, height=50)
        self.grid_view.grid(row=1, column=0, sticky="nsew")
        self.down = ttk.Scrollbar(body, orient=tk.VERTICAL, command=self.scroll_rows)
        self.down.grid(row=1, column=1, sticky="ns", padx=(0, 10))
        self.across = ttk.Scrollbar(body, orient=tk.HORIZONTAL, command=self.scroll_columns)
        self.across.grid(row=2, column=0, sticky="ew")
        self.plot = Plot(body, height=50)
        self.plot.grid(row=1, column=2, sticky="nsew")
        self.preview = Debounce(self, self.show_preview, 120)
        g = self.grid_view
        g.bind("<Configure>", lambda _e: self.draw())
        g.bind("<ButtonPress-1>", self.press)
        g.bind("<B1-Motion>", self.drag)
        g.bind("<ButtonRelease-1>", self.release)
        g.bind("<Motion>", self.hover)
        for event, way in (("<Button-4>", -3), ("<Button-5>", 3)):
            g.bind(event, lambda _e, way=way: self.move(way))
        g.bind("<MouseWheel>", lambda e: self.move(-3 if e.delta > 0 else 3))
        g.bind("<Shift-MouseWheel>", lambda e: self.slide(-60 if e.delta > 0 else 60))
        for key, action in (("<Escape>", self.destroy), ("<Up>", lambda: self.move(-1)), ("<Down>", lambda: self.move(1)),
                            ("<Prior>", lambda: self.move(-15)), ("<Next>", lambda: self.move(15)),
                            ("<Left>", lambda: self.slide(-60)), ("<Right>", lambda: self.slide(60)),
                            ("<Return>", self.finish)):
            g.bind(key, lambda _e, action=action: (action(), "break")[1])
        g.bind("<Key>", lambda _e: "break")  # the main window's shortcuts stay off while this is open
        self.bind("<Destroy>", self.stopped, add="+")

    def list_presets(self):
        """The list only appears once there is a preset to choose."""
        names = list(ti.load_presets())
        self.preset.config(values=names)
        fit(self.preset)
        if not names:
            self.preset.pack_forget()
            self.preset.pair.winfo_children()[0].config(text="No presets yet")
        elif not self.preset.winfo_manager():
            self.preset.pair.winfo_children()[0].config(text="Preset")
            self.preset.pack(side=tk.LEFT)
        self.update_idletasks()
        self.options.arrange()

    def stopped(self, e):
        if e.widget is self and self.scroll_job:
            self.after_cancel(self.scroll_job)
            self.scroll_job = None

    def delimiter_name(self):
        return next((k for k, v in ti.DELIMITERS.items() if v == self.table.delimiter), "Comma")

    # ---------- the choice ----------
    def guess(self):
        t = self.table
        self.region = ti.guess_region(t.grid, t.decimal)
        self.roles = ti.guess_roles(t.grid, self.region, t.decimal)
        self.header_fixed = False
        self.measure()
        self.top = max(0, self.region.first - 6)
        self.left = 0
        self.changed()

    def reload(self, delimiter=None, decimal=None, sheet=None):
        """Read the file again with other settings. The old table stays if that fails."""
        try:
            self.table = self.load(sheet or (self.sheet.get() if self.sheet else None),
                                   delimiter or (ti.DELIMITERS[self.delimiter.get()] if self.delimiter else None),
                                   decimal or (MARKS[self.decimal.get()] if self.decimal else None))
        except (ValueError, OSError) as exc:
            self.say(str(exc), bad=True)
            return False
        if self.sheet:
            self.sheet.set(self.table.sheet)
        else:
            self.delimiter.set(self.delimiter_name())
            self.decimal.set("1,5" if self.table.decimal == "," else "1.5")
        self.guess()
        return True

    def use_preset(self):
        preset = ti.load_presets().get(self.preset.get())
        if not preset:
            return
        sheet = preset.get("sheet") if self.sheet and preset.get("sheet") in self.table.sheets else None
        if not self.reload(preset.get("delimiter") or None, preset.get("decimal") or None, sheet):
            return
        try:
            self.region, self.roles = ti.apply_preset(preset, self.table)
        except (ValueError, KeyError, TypeError) as exc:
            self.say(str(exc) if isinstance(exc, ValueError) else "That preset can't be read.", bad=True)
            return
        self.header_fixed = True
        self.top = max(0, self.region.first - 6)
        self.changed()

    def save_preset(self):
        if self.region.header is None:
            self.say("Click the row with the column names first. A preset finds the data by those names.", bad=True)
            return
        name = (simpledialog.askstring("Save as preset", "Name for this layout (for example the instrument):",
                                       parent=self) or "").strip()
        if not name:
            return
        if name in ti.load_presets() and not messagebox.askyesno("Replace preset", f"Replace the preset “{name}”?",
                                                                 parent=self):
            return
        try:
            ti.save_preset(name, self.table, self.region, self.roles)
        except (ValueError, OSError) as exc:
            self.say(f"Couldn't save the preset: {exc}", bad=True)
            return
        self.preset.set(name)
        self.list_presets()
        self.say(f"Saved the preset “{name}”.")

    def changed(self):
        for key, box in self.rows.items():
            box.delete(0, tk.END)
            box.insert(0, str(getattr(self.region, key) + 1))
        self.draw()
        self.preview()

    def set_first(self, row):
        self.region.first = max(0, min(row, self.region.last))
        if self.region.header is not None and self.region.header >= self.region.first:
            self.region.header, self.header_fixed = None, False
        if not self.header_fixed:
            self.region.header = ti.guess_header(self.table.grid, self.region.first, self.table.decimal)
        self.changed()

    def set_last(self, row):
        self.region.last = min(len(self.table.grid) - 1, max(row, self.region.first))
        self.changed()

    def typed(self, key):
        try:
            row = int(self.rows[key].get()) - 1
        except ValueError:
            row = getattr(self.region, key)
        if row == getattr(self.region, key):
            self.rows[key].delete(0, tk.END)
            self.rows[key].insert(0, str(row + 1))
            return
        self.set_first(row) if key == "first" else self.set_last(row)
        self.show_row(getattr(self.region, key))

    def set_role(self, column, role):
        if role == "X":  # only one column can be X
            self.roles = ["Y" if r == "X" else r for r in self.roles]
        self.roles[column] = role
        self.changed()

    def click_row(self, row):
        """A row above the numbers becomes the column names; clicking it again means there are none."""
        self.region.header = None if row == self.region.header else row
        self.header_fixed = True
        self.changed()

    # ---------- result ----------
    def dataset(self):
        return ti.extract(self.table.grid, self.region, self.roles, self.table.decimal, self.title)

    def say(self, text, bad=False):
        self.status.config(text=text, fg=ERROR if bad else MUTED)

    def show_preview(self):
        try:
            data = self.dataset()
        except ValueError as exc:
            self.plot.empty_text = str(exc)
            self.plot.set_data([])
            self.use.state(["disabled"])
            self.say(str(exc), bad=True)
            return
        self.use.state(["!disabled"])
        self.plot.style = "Line" if max(len(s.x) for s in data.series) > 60 else "Points"
        self.plot.set_data(data.series, data.x_name, data.series[0].name if len(data.series) == 1 else "")
        rows = self.region.last - self.region.first + 1
        text = f"{rows:,} rows, {len(data.series)} series."
        if data.skipped:
            cells = "1 cell isn't a number and" if data.skipped == 1 else f"{data.skipped:,} cells aren't numbers and"
            text += f" {cells} will be skipped (shown in red)."
        if self.table.cut:
            text += f" Only the first {ti.MAX_ROWS:,} rows of the file were read."
        self.say(text)

    def finish(self):
        self.preview.cancel()
        try:
            data = self.dataset()
        except ValueError as exc:
            self.say(str(exc), bad=True)
            return
        self.destroy()
        self.on_done(data)

    # ---------- drawing the grid ----------
    def measure(self):
        """Column widths from the longest of the first rows, within reason."""
        grid = self.table.grid
        sample = grid[:60] + grid[self.region.first:self.region.first + 60]
        self.widths = [max(74, min(170, 7 * max(len(r[i]) for r in sample) + 18)) for i in range(len(grid[0]))]
        self.edges = [0]
        for width in self.widths:
            self.edges.append(self.edges[-1] + width)

    def visible(self):
        return max(1, (self.grid_view.winfo_height() - HEAD) // ROW)

    def draw(self):
        g, grid, region = self.grid_view, self.table.grid, self.region
        g.delete("all")
        w, h = g.winfo_width(), g.winfo_height()
        if w < 60 or h < HEAD:
            return
        self.top = max(0, min(self.top, len(grid) - self.visible()))
        self.left = max(0, min(self.left, self.edges[-1] - (w - GUTTER)))
        columns = [i for i in range(len(self.widths))
                   if self.edges[i + 1] > self.left and self.edges[i] < self.left + w - GUTTER]
        for row in range(self.top, min(len(grid), self.top + self.visible() + 1)):
            y = HEAD + (row - self.top) * ROW
            inside = region.first <= row <= region.last
            fill = WHITE if inside else NAMED if row == region.header else BAR
            g.create_rectangle(0, y, w, y + ROW, fill=fill, outline="")
            for i in columns:
                text = grid[row][i]
                if not text and not (inside and self.roles[i]):
                    continue
                x = GUTTER + self.edges[i] - self.left
                number = ti.parse_number(text, self.table.decimal) is not None
                colour = INK if (inside and self.roles[i]) or row == region.header else "#a29db0"
                if inside and self.roles[i] and not number:
                    g.create_rectangle(x, y, x + self.widths[i], y + ROW, fill=ERROR_BG, outline="")
                    colour = ERROR
                room = int((self.widths[i] - 14) / 6.6)
                shown = text if len(text) <= room else text[:room - 1] + "…"
                right = inside and number
                g.create_text(x + (self.widths[i] - 7 if right else 7), y + ROW / 2, text=shown or "empty", fill=colour,
                              anchor="e" if right else "w", font=font(9, "bold") if row == region.header else font(9))
            g.create_line(0, y + ROW, w, y + ROW, fill="#eeebf5")
        for i in columns:
            x = GUTTER + self.edges[i + 1] - self.left
            g.create_line(x, HEAD, x, h, fill="#eeebf5")
        for row in range(self.top, min(len(grid), self.top + self.visible() + 1)):  # row numbers stay put
            y = HEAD + (row - self.top) * ROW
            g.create_rectangle(0, y, GUTTER, y + ROW, fill=CARD, outline="")
            g.create_text(GUTTER - 8, y + ROW / 2, text=row + 1, anchor="e", font=font(8),
                          fill=INK if region.first <= row <= region.last else MUTED)
        g.create_rectangle(0, 0, w, HEAD, fill=CARD, outline="")
        for i in columns:
            x = GUTTER + self.edges[i] - self.left
            fill, colour, text = LOOKS[self.roles[i]]
            g.create_text(x + self.widths[i] / 2, 10, text=ti.letter(i), fill=MUTED, font=font(8))
            g.create_rectangle(x + 5, 19, x + self.widths[i] - 5, 39, fill=fill, outline=fill if self.roles[i] else EDGE)
            g.create_text(x + self.widths[i] / 2, 29, text=text, fill=colour, font=font(9, "bold"))
        g.create_rectangle(0, 0, GUTTER, HEAD, fill=CARD, outline="")
        g.create_line(0, HEAD, w, HEAD, fill=EDGE)
        for which, text in (("first", "start"), ("last", "end")):
            y = self.bar_y(which)
            if HEAD - 1 <= y <= h + 1:
                g.create_rectangle(0, y - 2, w, y + 2, fill=PURPLE, outline="")
                up = which == "last"  # each tab sits on the numbers' side of its bar
                g.create_rectangle(w - 48, y - 15 if up else y, w, y if up else y + 15, fill=PURPLE, outline="")
                g.create_text(w - 24, y - 8 if up else y + 8, text=text, fill=WHITE, font=font(8, "bold"))
        self.down.set(self.top / len(grid), min(1, (self.top + self.visible()) / len(grid)))
        wide = max(1, self.edges[-1])
        self.across.set(self.left / wide, min(1, (self.left + w - GUTTER) / wide))

    def bar_y(self, which):
        row = self.region.first if which == "first" else self.region.last + 1
        return HEAD + (row - self.top) * ROW

    # ---------- scrolling ----------
    def move(self, rows):
        self.top += rows
        self.draw()
        return "break"

    def slide(self, pixels):
        self.left += pixels
        self.draw()
        return "break"

    def scroll_rows(self, what, amount, unit=""):
        if what == "moveto":
            self.top = round(float(amount) * len(self.table.grid))
        else:
            self.top += int(amount) * (self.visible() if unit == "pages" else 1)
        self.draw()

    def scroll_columns(self, what, amount, unit=""):
        if what == "moveto":
            self.left = round(float(amount) * self.edges[-1])
        else:
            self.left += int(amount) * (200 if unit == "pages" else 40)
        self.draw()

    def show_row(self, row):
        if not self.top <= row < self.top + self.visible():
            self.top = row - self.visible() // 2
            self.draw()

    # ---------- mouse ----------
    def bar_at(self, y):
        # the start bar's tab hangs below it and the end bar's stands above, so either is easy to grab
        if y < HEAD - 4:
            return None
        near = [(abs(self.bar_y(w) - y), w) for w in ("first", "last")
                if (-6 <= y - self.bar_y(w) <= 8 if w == "first" else -8 <= y - self.bar_y(w) <= 6)]
        return min(near)[1] if near else None

    def column_at(self, x):
        x += self.left - GUTTER
        return next((i for i in range(len(self.widths)) if self.edges[i] <= x < self.edges[i + 1]), None) if x >= self.left else None

    def hover(self, e):
        over = self.bar_at(e.y)
        row = self.top + (e.y - HEAD) // ROW
        hand = e.y < HEAD - 4 and self.column_at(e.x) is not None or (e.y >= HEAD and row < self.region.first)
        self.grid_view.config(cursor="sb_v_double_arrow" if over else "hand2" if hand else "")

    def press(self, e):
        self.grid_view.focus_set()
        self.dragging = self.bar_at(e.y)
        if self.dragging:
            return
        if e.y < HEAD:
            column = self.column_at(e.x)
            if column is not None:
                self.set_role(column, NEXT[self.roles[column]])
            return
        row = self.top + (e.y - HEAD) // ROW
        if 0 <= row < self.region.first:
            self.click_row(row)

    def drag(self, e):
        if not self.dragging:
            return
        self.pull(e.y)
        outside = -1 if e.y < HEAD else 1 if e.y > self.grid_view.winfo_height() - 6 else 0
        if self.scroll_job:
            self.after_cancel(self.scroll_job)
            self.scroll_job = None
        if outside:  # keep scrolling while the bar is held past the edge
            self.creep(outside, e.y)

    def creep(self, way, y):
        self.scroll_job = None
        before = self.top
        self.top += way * 2
        self.draw()
        self.pull(y)
        if self.top != before:
            self.scroll_job = self.after(60, self.creep, way, y)

    def pull(self, y):
        y = max(HEAD, min(y, self.grid_view.winfo_height()))
        row = self.top + round((y - HEAD) / ROW)
        if self.dragging == "first":
            if row != self.region.first:
                self.set_first(row)
        elif row - 1 != self.region.last:
            self.set_last(row - 1)

    def release(self, _e):
        self.dragging = None
        if self.scroll_job:
            self.after_cancel(self.scroll_job)
            self.scroll_job = None
