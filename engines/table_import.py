"""Read CSV, text and Excel tables whose numbers can start anywhere. No tkinter here.

Instruments put titles, settings and units above the data, so nothing is assumed: the file becomes
a grid of text, guess_region() suggests where the numbers are, and extract() takes what was chosen.
"""
from __future__ import annotations

import csv
import io
import json
import math
import os
import re
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

MAX_BYTES, MAX_ROWS, MAX_COLUMNS = 60_000_000, 200_000, 400
DELIMITERS = {"Comma": ",", "Tab": "\t", "Semicolon": ";", "Space": " ", "Bar": "|"}
PRESETS = Path.home() / ".chemistry_tool" / "import_presets.json"


class NeedsOpenpyxl(ImportError):
    """Raised for .xlsx files when the optional package is missing."""


@dataclass
class Table:
    grid: list[list[str]]
    sheets: list[str] = field(default_factory=list)  # empty for text files
    sheet: str = ""
    delimiter: str = ""
    decimal: str = "."
    cut: bool = False  # the file had more rows than MAX_ROWS


_PLAIN = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


@lru_cache(maxsize=1 << 18)  # the same cells are read again each time a bar is moved
def parse_number(text: str, decimal: str = ".") -> float | None:
    """A float, or None for anything that isn't plainly a number (OVER, N/A, <0.01, a date)."""
    text = text.strip().replace("−", "-").replace("\u00a0", "")
    if decimal == ",":
        if re.fullmatch(r"[+-]?\d{1,3}(\.\d{3})+(,\d*)?", text):
            text = text.replace(".", "")
        elif "." in text:
            return None
        text = text.replace(",", ".")
    elif "," in text and re.fullmatch(r"[+-]?\d{1,3}(,\d{3})+(\.\d*)?", text):
        text = text.replace(",", "")
    if not _PLAIN.fullmatch(text):
        return None
    value = float(text)
    return value if math.isfinite(value) else None


# ---------- reading ----------
def decode(data: bytes) -> str:
    if data[:2] in (b"\xff\xfe", b"\xfe\xff"):
        return data.decode("utf-16", "replace")
    try:
        return data.decode("utf-8-sig")
    except UnicodeDecodeError:
        return data.decode("cp1252", "replace")


def split(text: str, delimiter: str) -> list[list[str]]:
    lines = io.StringIO(text.replace("\x00", ""), newline=None)
    if delimiter == " ":
        return [line.split() for line in lines]
    try:
        return [[cell.strip() for cell in row] for row in csv.reader(lines, delimiter=delimiter)]
    except csv.Error:  # a stray quote or an enormous field: fall back to a plain split
        return [[cell.strip() for cell in line.split(delimiter)] for line in text.splitlines()]


def guess_delimiter(text: str) -> str:
    """The separator that makes the longest run of rows with the same number of numeric cells."""
    sample = "\n".join(text.splitlines()[:400])
    best = (0, 0, ",")
    for rank, delimiter in enumerate(("\t", ";", ",", "|", " ")):
        if delimiter != " " and delimiter not in sample:
            continue
        grid = split(sample, delimiter)
        decimal = guess_decimal(grid)
        run = longest = 0
        before = None
        for row in grid:
            count = sum(parse_number(c, decimal) is not None for c in row)
            run = run + 1 if count >= 2 and count == before else 1 if count >= 2 else 0
            before = count
            longest = max(longest, run)
        if (longest, -rank) > best[:2]:
            best = (longest, -rank, delimiter)
    return best[2]


def guess_decimal(grid: list[list[str]]) -> str:
    comma = point = 0
    for row in grid[:400]:
        for cell in row:
            comma += bool(re.fullmatch(r"\s*[+-]?\d+,\d+([eE][+-]?\d+)?\s*", cell))
            point += bool(re.fullmatch(r"\s*[+-]?\d*\.\d+([eE][+-]?\d+)?\s*", cell))
    return "," if comma > point else "."


def read_text(text: str, delimiter: str | None = None, decimal: str | None = None) -> Table:
    delimiter = delimiter or guess_delimiter(text)
    grid = split(text, delimiter)
    return _trim(Table(grid, delimiter=delimiter, decimal=decimal or guess_decimal(grid)))


def read_file(path, sheet: str | None = None, delimiter: str | None = None, decimal: str | None = None) -> Table:
    """Opens the file for reading only. Nothing is ever written back to it."""
    path = Path(path)
    if path.stat().st_size > MAX_BYTES:
        raise ValueError("That file is over 60 MB. Export a smaller part of it.")
    kind = path.suffix.lower()
    if kind == ".xls":
        raise ValueError("Old .xls files can't be read. Save it as .xlsx or .csv in Excel first.")
    if kind not in (".xlsx", ".xlsm"):
        data = path.read_bytes()
        if data[:4] == b"PK\x03\x04":
            raise ValueError("That looks like an Excel or zip file. Give it an .xlsx ending if it is a workbook.")
        return read_text(decode(data), delimiter, decimal)
    try:
        import openpyxl
    except ImportError as exc:
        raise NeedsOpenpyxl("Excel files need the openpyxl package.") from exc
    try:
        book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    except Exception as exc:
        raise ValueError(f"Couldn't open that workbook: {exc}") from None
    try:
        names = [s.title for s in book.worksheets]  # chart sheets hold no cells
        if not names:
            raise ValueError("That workbook has no sheets with cells.")
        name = sheet if sheet in names else names[0]
        grid = []
        for row in book[name].iter_rows(values_only=True, max_row=MAX_ROWS + 1, max_col=MAX_COLUMNS):
            grid.append([_cell(v) for v in row])
        return _trim(Table(grid, names, name, decimal="."))
    finally:
        book.close()


def _cell(value) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return str(value).upper()
    return repr(value) if isinstance(value, float) else str(value).strip()


def _trim(table: Table) -> Table:
    grid = table.grid
    table.cut = len(grid) > MAX_ROWS
    del grid[MAX_ROWS:]
    while grid and not any(grid[-1]):
        grid.pop()
    width = min(MAX_COLUMNS, max((max((i + 1 for i, c in enumerate(r) if c), default=0) for r in grid), default=0))
    table.grid = [(row + [""] * width)[:width] for row in grid]
    if not table.grid:
        raise ValueError("That file is empty.")
    return table


# ---------- finding the numbers ----------
@dataclass
class Region:
    first: int
    last: int
    header: int | None


def _counts(grid, decimal):
    return [sum(parse_number(c, decimal) is not None for c in row) for row in grid]


def guess_region(grid: list[list[str]], decimal: str = ".") -> Region:
    """The longest block of rows that are mostly numbers, and the row of names above it."""
    counts = _counts(grid, decimal)
    need = 2 if max(counts, default=0) >= 2 else 1
    best, start, misses, end = (0, 0, 0), None, 0, 0
    for i, count in enumerate(counts + [0] * 4):
        if count >= need:
            if start is None:
                start = i
            end, misses = i, 0
        elif start is not None:
            # a few bad rows (OVER, N/A) inside the data don't end it; blank or wordy ones do
            misses += 1
            if misses > 3 or count == 0:
                if end - start + 1 > best[0]:
                    best = (end - start + 1, start, end)
                start, misses = None, 0
    size, first, last = best
    if not size:
        return Region(0, len(grid) - 1, None)
    return Region(first, last, guess_header(grid, first, decimal))


def guess_header(grid, first: int, decimal: str = ".") -> int | None:
    filled = lambda r: sum(bool(c) for c in grid[r])
    for row in range(first - 1, max(-1, first - 3), -1):
        if not filled(row):
            continue
        words = [c for c in grid[row] if c and parse_number(c, decimal) is None]
        if not words:
            return None
        above = row - 1
        if above >= 0 and filled(above) == filled(row) > 1 and all(len(c.strip("()[] ")) <= 6 for c in words):
            names = [c for c in grid[above] if c and parse_number(c, decimal) is None]
            if len(names) == filled(above) and sum(map(len, names)) > sum(map(len, words)):
                return above  # that row was only the units
        return row
    return None


def column_names(grid, header: int | None, first: int | None = None, decimal: str = ".") -> list[str]:
    """Names from the header row, with the units from the row under it when there is one before the numbers."""
    width = len(grid[0])
    names = grid[header] if header is not None else [""] * width
    units = grid[header + 1] if header is not None and first is not None and header + 1 < first else [""] * width
    found = []
    for i, (name, unit) in enumerate(zip(names, units)):
        unit = unit.strip("()[] ")
        name = name or f"Column {letter(i)}"
        found.append(f"{name} ({unit})" if unit and len(unit) <= 12 and parse_number(unit, decimal) is None else name)
    return found


def letter(i: int) -> str:
    """Spreadsheet column letters: 0 is A, 26 is AA."""
    text = ""
    i += 1
    while i:
        i, rest = divmod(i - 1, 26)
        text = chr(65 + rest) + text
    return text


def guess_roles(grid, region: Region, decimal: str = ".") -> list[str]:
    """First numeric column is X, the other numeric ones are Y, the rest are ignored."""
    rows = grid[region.first:region.last + 1]
    roles, seen = [], False
    for col in range(len(grid[0])):
        good = sum(parse_number(r[col], decimal) is not None for r in rows[:2000])
        if good < max(1, 0.5 * len(rows[:2000])):
            roles.append("")
        else:
            roles.append("Y" if seen else "X")
            seen = True
    if roles.count("X") + roles.count("Y") == 1:  # a single column is plotted against its row number
        roles = ["Y" if r else "" for r in roles]
    return roles


# ---------- taking the data out ----------
@dataclass
class Series:
    name: str
    x: list[float]
    y: list[float]
    error: list[float] | None = None


@dataclass
class DataSet:
    x_name: str
    series: list[Series]
    skipped: int  # cells in the chosen columns that weren't numbers
    source: str = ""


def extract(grid, region: Region, roles: list[str], decimal: str = ".", source: str = "") -> DataSet:
    """roles: "X", "Y", "±" (error bars for the Y before it) or "" for each column."""
    names = column_names(grid, region.header, region.first, decimal)
    rows = grid[region.first:region.last + 1]
    if "Y" not in roles:
        raise ValueError("Mark at least one column as Y.")
    x_col = roles.index("X") if "X" in roles else None
    used = [i for i, r in enumerate(roles) if r]
    cells = {i: [parse_number(row[i], decimal) for row in rows] for i in used}
    skipped = sum(v is None for i in used for v in cells[i])
    xs = cells[x_col] if x_col is not None else [float(i) for i in range(1, len(rows) + 1)]
    series = []
    for i in used:
        if roles[i] != "Y":
            continue
        after = next((j for j in used if j > i and roles[j] != "X"), None)
        bars = cells[after] if after is not None and roles[after] == "±" else None
        keep = [k for k, (x, y) in enumerate(zip(xs, cells[i])) if x is not None and y is not None]
        series.append(Series(names[i], [xs[k] for k in keep], [cells[i][k] for k in keep],
                             [abs(bars[k] or 0.0) for k in keep] if bars else None))
    if not any(s.x for s in series):
        raise ValueError("There are no numbers in the chosen rows and columns.")
    return DataSet(names[x_col] if x_col is not None else "Row", [s for s in series if s.x], skipped, source)


# ---------- presets ----------
def load_presets(path: Path | None = None) -> dict:
    try:
        found = json.loads((path or PRESETS).read_text(encoding="utf-8"))
        return found if isinstance(found, dict) else {}
    except (OSError, ValueError):
        return {}


def save_preset(name: str, table: Table, region: Region, roles: list[str], path: Path | None = None) -> None:
    """Remember the column names rather than the row number, so a longer header still works."""
    if region.header is None:
        raise ValueError("Pick the row with the column names first. A preset finds the data by those names.")
    path = path or PRESETS
    presets = load_presets(path)
    presets[name] = {"delimiter": table.delimiter, "decimal": table.decimal, "sheet": table.sheet,
                     "gap": region.first - region.header,
                     "columns": [[n.strip().lower(), r] for n, r in zip(table.grid[region.header], roles)]}
    path.parent.mkdir(parents=True, exist_ok=True)
    spare = path.with_suffix(".tmp")  # written whole, then swapped in, so a crash can't spoil the old one
    spare.write_text(json.dumps(presets, indent=1, ensure_ascii=False), encoding="utf-8")
    os.replace(spare, path)


def apply_preset(preset: dict, table: Table) -> tuple[Region, list[str]]:
    """Find the preset's column names in this table. Raises ValueError if they aren't there."""
    wanted = {name: role for name, role in preset["columns"] if name and role}
    for i, row in enumerate(table.grid):
        names = [c.strip().lower() for c in row]
        if wanted and wanted.keys() <= set(names):
            first = min(len(table.grid) - 1, i + max(1, int(preset.get("gap", 1))))
            counts = _counts(table.grid, table.decimal)
            need = min(2, len(wanted))
            while first < len(counts) - 1 and counts[first] < need:
                first += 1
            last, misses = first, 0
            for j in range(first, len(counts)):
                if counts[j] >= need:
                    last, misses = j, 0
                elif counts[j] == 0 or misses >= 3:
                    break
                else:
                    misses += 1
            roles, left = [], dict(wanted)
            for name in names:
                roles.append(left.pop(name, ""))
            return Region(first, last, i), roles
    raise ValueError("This file doesn't have that preset's column names.")
