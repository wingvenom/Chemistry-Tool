"""Colours, constants and helpers shared by the 2D and 3D sides."""
import math
import tkinter as tk
from rdkit import Chem


ELEMENTS = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H"]


INK = "#1f2933"


LABEL = {"C": INK, "N": "#1d4ed8", "O": "#d11f1f", "S": "#a16207", "P": "#c2410c",
         "F": "#15803d", "Cl": "#15803d", "Br": "#8b2c1d", "I": "#6b21a8"}


BALL = {"C": "#6b7280", "H": "#e5e7eb", "N": "#3b6cf6", "O": "#ef4444", "S": "#eab308",
        "P": "#f97316", "F": "#4ade80", "Cl": "#22c55e", "Br": "#b4442f", "I": "#9333ea"}


BOND_TYPES = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}


BOND_PX = 48


PURPLE, GOLD, HOVER = "#4b2e83", "#e8d3a2", "#d5c8ef"


# layered shades: top bar, floating cards, borders
BAR, CARD, EDGE = "#e4dcf4", "#f5f2fb", "#a996d1"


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


UI_FONT = ("Helvetica", 11)


PRESETS = {"Aspirin": "CC(=O)Oc1ccccc1C(=O)O",
           "Caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C"}


def button(parent, text, command):
    b = tk.Button(parent, text=text, command=command, font=UI_FONT, relief=tk.FLAT,
                  bg="#eef1f5", activebackground="#dbe4f0", padx=10, pady=3)
    b.pack(side=tk.LEFT, padx=2)
    return b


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
            anchor = {"nw": "la", "w": "lm"}.get(c.itemcget(item, "anchor"), "mm")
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
            d.text(xy, words, fill=fill, font=font, anchor=anchor)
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
