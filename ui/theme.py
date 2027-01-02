"""The look of the app (colours, fonts, ttk styles) and constants shared by the 2D and 3D sides.

Use the names below instead of writing colours or fonts into a widget:
  font(size, "bold")   a font tuple in the platform's own UI typeface
  apply_theme(widget)  sets up the ttk styles once per Tk root; any panel may call it
"""
import glob
import math
import os
import shutil
import subprocess
import sys
import tkinter as tk
from tkinter import ttk
from rdkit import Chem


ELEMENTS = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H"]


# ---------- palette ----------
# Husky Purple marks what is active, gold is a sparing accent and the rest is quiet paper.
# Hex values stay lower case: widgets are compared by colour string in a few places.
PURPLE, PURPLE_LIT = "#4b2e83", "#5f429a"  # brand, and the same when hovered
GOLD, GOLD_INK = "#b7a57a", "#85754d"  # Metallic Gold for lines, Heritage Gold for text

WHITE = "#ffffff"
CARD = "#f9f8fb"  # cards and app background
BAR = "#f2eff7"  # raised strips: tab rows, table headings
EDGE = "#ddd6ea"  # soft border
HAIRLINE = "#e5e7eb"  # neutral separator
HOVER, ACTIVE = "#ebe5f5", "#ded4ef"  # purple tints: pointer over it, and switched on
ACTIVE_EDGE = "#a997cd"  # border of whatever is switched on
HALO, HALO_SOFT = "#e6ddf5", "#f0edf5"  # behind a selected / hovered atom

INK, MUTED = "#1a1625", "#5a5568"
NOTE = "#fbf9f3"  # warm paper for examples and hints

# Status colours are kept well away from purple and gold so they always read as status
ERROR, ERROR_BG = "#c62828", "#fdf3f3"
WARN = "#9a5b00"
SUCCESS = "#166534"
LINK = "#1d4ed8"

# 3D backdrop, top to bottom
STUDIO = ("#f8f7fc", "#e4e0f0")


LABEL = {"C": INK, "N": "#1d4ed8", "O": "#d11f1f", "S": "#a16207", "P": "#c2410c",
         "F": "#15803d", "Cl": "#15803d", "Br": "#8b2c1d", "I": "#6b21a8"}


BALL = {"C": "#6b7280", "H": "#e5e7eb", "N": "#3b6cf6", "O": "#ef4444", "S": "#eab308",
        "P": "#f97316", "F": "#4ade80", "Cl": "#22c55e", "Br": "#b4442f", "I": "#9333ea"}


BOND_TYPES = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}


BOND_PX = 48


CHIP = {"H": "#eef0f4", "C": "#dfe3ea", "N": "#d6e4ff", "O": "#ffdcdc", "S": "#fdf0bd",
        "P": "#ffe2cc", "F": "#d5f5df", "Cl": "#ccf2e4", "Br": "#f3d9d2", "I": "#eadcf8"}


TIPS = {"Pan": "Drag to move the whole drawing", "Select": "Click or box-select, then drag",
        "Erase": "Click or drag over things to delete", "Draw": "Add atoms and bonds",
        "Chain": "Drag out a carbon chain", "Arrow": "Curved arrow: click start, then end. Drag its dot to reshape. Right-click for colour and size",
        "Wedge up": "Bond coming toward you", "Wedge down": "Bond going away from you",
        "+ charge": "Add a positive charge", "- charge": "Add a negative charge",
        "Radical": "Add an unpaired electron", "Lone pair": "Add a lone pair",
        "δ+": "Partial positive charge", "δ-": "Partial negative charge",
        "Text": "Click or drag to add a text box", "Brackets": "Drag polymer brackets"}


# Elements that get automatic hydrogens; metals and others do not
AUTO_H = {"H", "B", "C", "N", "O", "F", "Si", "P", "S", "Cl", "As", "Se", "Br", "Te", "I"}


# ---------- fonts ----------
def _family():
    """The best UI typeface on this machine. Worked out without a Tk window, because fonts are
    used as plain tuples (the zoom and Pillow export both read the size back out of them)."""
    if sys.platform == "win32":
        return "Segoe UI"
    if sys.platform == "darwin":  # Tk can't name the built-in San Francisco, only an installed copy
        found = any(glob.glob(os.path.join(os.path.expanduser(d), "SF-Pro*"))
                    for d in ("/Library/Fonts", "~/Library/Fonts"))
        return "SF Pro Text" if found else "Helvetica Neue"
    if shutil.which("fc-list"):
        try:
            if subprocess.run(["fc-list", ":family=Inter", "family"], capture_output=True,
                              timeout=2).stdout.strip():
                return "Inter"
        except (OSError, subprocess.SubprocessError):
            pass
    return "Helvetica"  # fontconfig maps this to the nearest sans


FAMILY, SERIF = _family(), "Georgia"
UI_SIZE = 11 if sys.platform == "darwin" else 10  # a Mac point is smaller on screen


def font(size=UI_SIZE, *styles, family=None):
    """A Tk font tuple: font(12, "bold"). A negative size is in pixels."""
    return (family or FAMILY, size, *styles)


UI_FONT = font()


PRESETS = {"Aspirin": "CC(=O)Oc1ccccc1C(=O)O",
           "Caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C"}


# ---------- ttk ----------
def apply_theme(widget):
    """Style ttk, menus and the default fonts for this widget's Tk root. Later calls do nothing.

    Built on "clam", the only bundled theme that lets colours be changed on every platform.
    What clam can't do:
      - corners are square and there are no shadows or transitions
      - Comboboxes, buttons and scrollbars no longer follow the system look or its dark mode
      - a border is three colours (bordercolor, lightcolor, darkcolor), so all three are set, and it
        only shows on a widget whose relief isn't flat
      - its tick box is drawn as a cross, so the tick here is a small picture instead
      - the list that drops out of a Combobox is a classic Listbox: it is styled through the
        option database, which only affects lists opened afterwards
      - classic tk widgets (Label, Entry, Text, Scale) ignore it and are coloured one by one;
        on a Mac a classic tk.Button also ignores its bg, which is why actions use ttk.Button
    """
    root = widget.winfo_toplevel().nametowidget(".")
    if getattr(root, "_uw_theme", False):
        return
    root._uw_theme = True
    for name in ("TkDefaultFont", "TkTextFont", "TkHeadingFont"):
        root.tk.call("font", "configure", name, "-family", FAMILY, "-size", UI_SIZE, "-weight", "normal")
    for option, value in (("background", WHITE), ("foreground", INK), ("selectBackground", ACTIVE),
                          ("selectForeground", INK), ("font", UI_FONT), ("borderWidth", 0)):
        root.option_add(f"*TCombobox*Listbox.{option}", value)
    if root.tk.call("tk", "windowingsystem") != "aqua":  # a Mac draws its own menus
        for option, value in (("background", WHITE), ("foreground", INK), ("font", UI_FONT),
                              ("activeBackground", ACTIVE), ("activeForeground", INK),
                              ("selectColor", PURPLE), ("relief", "flat"), ("borderWidth", 1),
                              ("activeBorderWidth", 0)):
            root.option_add(f"*Menu.{option}", value)

    style = ttk.Style(root)
    style.theme_use("clam")

    def flat(name, bg, fg, edge, **more):
        style.configure(name, background=bg, foreground=fg, bordercolor=edge, lightcolor=bg,
                        darkcolor=bg, focuscolor=ACTIVE_EDGE, font=UI_FONT, **more)

    def states(name, **colours):
        """colours: option=[(state, value), ...]; the bevel follows the background."""
        if "background" in colours:
            colours["lightcolor"] = colours["darkcolor"] = colours["background"]
        style.map(name, **colours)

    flat(".", CARD, INK, EDGE, troughcolor=BAR, selectbackground=ACTIVE, selectforeground=INK)
    # buttons: quiet by default, Primary for the one main action
    flat("TButton", WHITE, PURPLE, EDGE, padding=(10, 3), relief="raised", anchor="center")
    states("TButton", background=[("disabled", BAR), ("pressed", ACTIVE), ("active", HOVER)],
           foreground=[("disabled", MUTED)], bordercolor=[("active", ACTIVE_EDGE)])
    flat("Small.TButton", WHITE, PURPLE, EDGE, padding=(4, 1), relief="raised", anchor="center")
    flat("Primary.TButton", PURPLE, WHITE, PURPLE, padding=(12, 3), relief="flat", anchor="center")
    states("Primary.TButton", background=[("disabled", ACTIVE), ("active", PURPLE_LIT)],
           foreground=[("disabled", MUTED)], bordercolor=[("disabled", ACTIVE), ("active", PURPLE_LIT)])
    # tab rows: the open tab is solid purple
    flat("Tab.Toolbutton", BAR, INK, BAR, padding=(3, 4), relief="flat", anchor="center")
    states("Tab.Toolbutton", background=[("selected", PURPLE), ("active", HOVER)],
           foreground=[("selected", WHITE)], bordercolor=[("selected", PURPLE), ("active", HOVER)],
           relief=[("selected", "flat"), ("pressed", "flat")])
    # second-level choices: the chosen one is only tinted
    flat("Seg.Toolbutton", WHITE, INK, EDGE, padding=(8, 3), relief="raised", anchor="center")
    states("Seg.Toolbutton", background=[("selected", ACTIVE), ("active", HOVER)],
           foreground=[("selected", PURPLE)], bordercolor=[("selected", ACTIVE_EDGE)], relief=[("selected", "raised")])
    for name in ("TMenubutton", "Quiet.TMenubutton"):
        flat(name, WHITE, INK if name == "Quiet.TMenubutton" else PURPLE, EDGE, padding=(10, 3),
             relief="raised", arrowcolor=MUTED, arrowsize=4)
        states(name, background=[("active", HOVER)], bordercolor=[("active", ACTIVE_EDGE)])
    flat("TCheckbutton", CARD, INK, EDGE, padding=(2, 2))
    states("TCheckbutton", background=[("active", CARD)])
    root._uw_ticks = _tick_pictures(root)  # Tk drops a picture that nothing refers to
    off, on = root._uw_ticks
    style.element_create("Tick.indicator", "image", off, ("selected", on), sticky="w", padding=(0, 0, 20, 0))
    style.layout("TCheckbutton", [("Checkbutton.padding", {"sticky": "nswe", "children": [
        ("Tick.indicator", {"side": "left", "sticky": ""}),
        ("Checkbutton.label", {"side": "left", "sticky": "nswe"})]})])
    flat("TCombobox", WHITE, INK, EDGE, fieldbackground=WHITE, arrowcolor=MUTED, arrowsize=13,
         padding=(6, 2), insertcolor=INK)
    states("TCombobox", background=[("active", HOVER)], bordercolor=[("focus", PURPLE), ("active", ACTIVE_EDGE)],
           arrowcolor=[("active", PURPLE)], selectbackground=[("readonly", WHITE)],
           selectforeground=[("readonly", INK)])
    # set apart, because states() makes the field's inner bevel follow the button
    # and clam turns the text white while a dropdown has the focus, which can't be seen on a white field
    style.map("TCombobox", fieldbackground=[("readonly", WHITE)], foreground=[("disabled", MUTED), ("readonly", INK)],
              lightcolor=[], darkcolor=[])
    # scrollbars: a plain rounded-off thumb in a pale track, without arrows
    for way, sticky in (("Vertical", "ns"), ("Horizontal", "ew")):
        name = f"{way}.TScrollbar"
        style.layout(name, [(f"{way}.Scrollbar.trough", {"sticky": sticky, "children": [
            (f"{way}.Scrollbar.thumb", {"expand": "1", "sticky": "nswe"})]})])
        style.configure(name, background="#cfc5e2", troughcolor=CARD, bordercolor=CARD,
                        lightcolor="#cfc5e2", darkcolor="#cfc5e2", gripcount=0, arrowsize=10)
        states(name, background=[("disabled", CARD), ("pressed", PURPLE), ("active", ACTIVE_EDGE)])
    flat("Horizontal.TScale", PURPLE, INK, PURPLE, sliderlength=14, gripcount=0)
    style.configure("Horizontal.TScale", troughcolor=ACTIVE, bordercolor=ACTIVE)
    states("Horizontal.TScale", background=[("active", PURPLE_LIT)])
    # tables
    line = int(root.tk.call("font", "metrics", "TkDefaultFont", "-linespace"))
    flat("Treeview", WHITE, INK, EDGE, fieldbackground=WHITE, rowheight=line + 8, relief="flat")
    states("Treeview", background=[("selected", ACTIVE)], foreground=[("selected", INK)])
    flat("Treeview.Heading", BAR, PURPLE, EDGE, relief="flat", padding=(6, 4))
    style.configure("Treeview.Heading", font=font(UI_SIZE, "bold"))
    states("Treeview.Heading", background=[("active", HOVER)])


def _tick_pictures(root):
    """(empty, ticked) 15 px boxes for check buttons."""
    size, tick = 15, {(3, 7), (4, 8), (5, 9), (6, 10), (7, 9), (8, 8), (9, 7), (10, 6), (11, 5)}
    tick |= {(x, y - 1) for x, y in tick}
    pictures = []
    for on in (False, True):
        picture = tk.PhotoImage(master=root, width=size, height=size)
        rows = []
        for y in range(size):
            row = []
            for x in range(size):
                rim = x in (0, size - 1) or y in (0, size - 1)
                row.append((WHITE if (x, y) in tick else PURPLE) if on else ACTIVE_EDGE if rim else WHITE)
            rows.append("{" + " ".join(row) + "}")
        picture.put(" ".join(rows))
        pictures.append(picture)
    return pictures


# ---------- small shared pieces ----------
class WholeScale(ttk.Scale):
    """A ttk slider that moves in whole steps, like tk.Scale, and can show its value in a label."""

    def __init__(self, parent, label=None, **options):
        self.label = label
        super().__init__(parent, command=self._moved, **options)

    def _moved(self, value):
        if self.label is not None:
            self.label.config(text=str(round(float(value))))

    def get(self, *at):
        value = super().get(*at)
        return value if at else round(float(value))

    def set(self, value):
        super().set(value)
        self._moved(value)


def button(parent, text, command, style="TButton"):
    b = ttk.Button(parent, text=text, command=command, style=style)
    b.pack(side=tk.LEFT, padx=2)
    return b


def hairline(parent, colour=EDGE, vertical=False):
    """A one-pixel separator, not yet placed."""
    return tk.Frame(parent, bg=colour, **({"width": 1} if vertical else {"height": 1}))


def mark_active(b, on):
    """Show an icon button as switched on or off. b.base is its resting colour."""
    b.config(bg=ACTIVE if on else b.base, highlightbackground=ACTIVE_EDGE if on else b.base)


def grip(parent, vertical, drag):
    """A thin bar to drag: vertical ones sit between left and right. Lights up when hovered."""
    size = {"width": 7} if vertical else {"height": 7}
    bar = tk.Frame(parent, bg=BAR, highlightthickness=1, highlightbackground=EDGE, highlightcolor=EDGE,
                   cursor="sb_h_double_arrow" if vertical else "sb_v_double_arrow", **size)
    handle = tk.Frame(bar, bg=ACTIVE_EDGE, width=3 if vertical else 36, height=36 if vertical else 3)
    handle.place(relx=0.5, rely=0.5, anchor="center")
    handle.bindtags((str(bar), *handle.bindtags()))  # the handle answers as if it were the bar
    bar.bind("<B1-Motion>", drag)

    def light(on):
        bar.config(bg=ACTIVE if on else BAR)
        handle.config(bg=GOLD if on else ACTIVE_EDGE)

    bar.bind("<Enter>", lambda _e: light(True))
    bar.bind("<Leave>", lambda _e: light(False))
    return bar


TOOLS = ["Draw", "Select", "Pan", "Erase", "Chain", "Arrow", "+ charge", "- charge",
         "Radical", "Lone pair", "δ+", "δ-", "Wedge up", "Wedge down",
         "Brackets", "Text", "Pen"]


def pil_color(c, name, default=None):
    """Turn any Tk colour (including Windows system colours) into #rrggbb for Pillow."""
    if not name:
        return default
    try:
        r, g, b = c.winfo_rgb(name)
    except Exception:
        return default
    return "#%02x%02x%02x" % (r >> 8, g >> 8, b >> 8)


def canvas_image(c, k=2):
    """Redraw a Tk canvas into a Pillow image (needs: pip install pillow)."""
    from PIL import Image, ImageDraw, ImageFont
    img = Image.new("RGB", (c.winfo_width() * k, c.winfo_height() * k), c.cget("bg"))
    d = ImageDraw.Draw(img)
    for item in c.find_all():
        kind = c.type(item)
        if kind == "window":
            continue
        if kind == "image":
            picture, (w, h) = c.pictures[item]
            x, y = c.coords(item)
            scaled = picture.resize((w * k, h * k))
            img.paste(scaled, (int(x * k), int(y * k)), scaled)
            continue
        xy = [v * k for v in c.coords(item)]
        fill = pil_color(c, c.itemcget(item, "fill"), "#000000" if kind == "text" else None)
        if kind == "text":
            size = next((abs(int(t)) for t in c.itemcget(item, "font").split()
                         if t.lstrip("-").isdigit()), 11)
            for name in ("arial.ttf", "DejaVuSans.ttf", "/Library/Fonts/Arial Unicode.ttf"):
                try:
                    font = ImageFont.truetype(name, int(size * 1.33 * k))
                    break
                except OSError:
                    font = ImageFont.load_default()
            anchor = {"nw": "la", "w": "lm", "s": "md", "e": "rm", "ne": "ra", "se": "rd"}.get(
                c.itemcget(item, "anchor"), "mm")
            words = c.itemcget(item, "text")
            limit = float(c.itemcget(item, "width")) * k
            if limit:
                lines = []
                for paragraph in words.split("\n"):
                    line = ""
                    for word in paragraph.split():
                        trial = (line + " " + word).strip()
                        if line and d.textlength(trial, font=font) > limit:
                            lines.append(line)
                            line = word
                        else:
                            line = trial
                    lines.append(line)
                words = "\n".join(lines)
            d.text(xy, words, fill=fill, font=font, anchor=anchor, align=c.itemcget(item, "justify"))
            continue
        width = max(1, int(float(c.itemcget(item, "width")) * k))
        if kind == "line":
            d.line(xy, fill=fill, width=width, joint="curve")
            if c.itemcget(item, "arrow") == "last":
                x, y = xy[-2:]
                t = math.atan2(y - xy[-3], x - xy[-4])
                d.polygon([(x, y)] + [(x - 12 * k * math.cos(t + s), y - 12 * k * math.sin(t + s))
                                      for s in (0.4, -0.4)], fill=fill)
        else:
            line = pil_color(c, c.itemcget(item, "outline"))
            if kind == "polygon":
                d.polygon(xy, fill=fill, outline=line)
            else:
                shape = d.ellipse if kind == "oval" else d.rectangle
                shape(xy, fill=fill, outline=line, width=width)
    return img
