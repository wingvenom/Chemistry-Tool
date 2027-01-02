"""Finding the numbers in instrument exports laid out in different ways."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import table_import as ti  # noqa: E402

UV_VIS = """Instrument:,UV-1800
Date,2026-11-03
Scan speed,200
Operator,"Smith, J"

Wavelength,Sample 1,Sample 2
(nm),Abs,Abs
400,0.101,0.201
401,0.105,OVER
402,0.110,0.215
403,N/A,0.220

Peaks found,2
Peak 1,402,0.110
"""
HPLC_EU = "Gerät;LC-20\nDetektor;254\n\nZeit (min);Intensität (mAU)\n0,00;1,25\n0,01;1,30\n0,02;1.234,5\n"
PLAIN = "1 2.5\n2 3.5\n3 4.5\n"


def chosen(text):
    table = ti.read_text(text)
    region = ti.guess_region(table.grid, table.decimal)
    return table, region, ti.guess_roles(table.grid, region, table.decimal)


def test_uv_vis_export():
    table, region, roles = chosen(UV_VIS)
    assert (region.first, region.last, region.header) == (7, 10, 5) and roles == ["X", "Y", "Y"]
    data = ti.extract(table.grid, region, roles)
    assert data.x_name == "Wavelength (nm)" and [s.name for s in data.series] == ["Sample 1 (Abs)", "Sample 2 (Abs)"]
    assert data.skipped == 2  # OVER and N/A are left out, never read as 0
    assert data.series[0].x == [400, 401, 402] and data.series[1].y == [.201, .215, .220]


def test_decimal_commas():
    table, region, roles = chosen(HPLC_EU)
    assert (table.delimiter, table.decimal) == (";", ",")
    data = ti.extract(table.grid, region, roles, table.decimal)
    assert data.series[0].y == [1.25, 1.30, 1234.5] and data.x_name == "Zeit (min)"


@pytest.mark.parametrize("text", [PLAIN, PLAIN.replace(" ", "\t"), PLAIN.replace(" ", ","), PLAIN.replace(" ", "|"),
                                  PLAIN.replace("\n", "\r\n"), PLAIN.replace("\n", "\r"), PLAIN + "\n\n"])
def test_no_header_any_separator(text):
    table, region, roles = chosen(text)
    data = ti.extract(table.grid, region, roles, table.decimal)
    assert region.header is None and data.series[0].x == [1, 2, 3] and data.series[0].y == [2.5, 3.5, 4.5]
    assert data.x_name == "Column A"


def test_one_column_is_plotted_by_row():
    table, region, roles = chosen("signal\n5\n6\n7\n")
    data = ti.extract(table.grid, region, roles)
    assert data.x_name == "Row" and data.series[0].x == [1, 2, 3] and data.series[0].name == "signal"


def test_longest_block_wins_and_error_bars():
    text = "a,b\n1,2\n3,4\n\nconc,signal,sd\n0,1,0.1\n1,2,0.1\n2,3,0.2\n3,4,x\n"
    table, region, _ = chosen(text)
    assert region.first == 5
    data = ti.extract(table.grid, region, ["X", "Y", "±"])
    assert data.series[0].error == [.1, .1, .2, 0] and data.skipped == 1 and len(data.series) == 1


@pytest.mark.parametrize("text, decimal, value", [
    ("1,234.5", ".", 1234.5), ("1,23", ".", None), ("1,23", ",", 1.23), ("1.234,5", ",", 1234.5), ("1.5", ",", None),
    ("−2.5", ".", -2.5), ("1e-3", ".", .001), ("<0.01", ".", None), ("12%", ".", None), ("nan", ".", None),
    ("inf", ".", None), ("1e999", ".", None), ("2026-11-03", ".", None), ("", ".", None), ("1_000", ".", None), (".5", ".", .5)])
def test_numbers(text, decimal, value):
    assert ti.parse_number(text, decimal) == value


def test_encodings_and_bad_files(tmp_path):
    for encoding in ("utf-8", "utf-8-sig", "utf-16", "cp1252"):
        f = tmp_path / "a.csv"
        f.write_bytes("λ,µM\n1,2\n2,3\n".replace("λ", "é").encode(encoding))
        before = f.read_bytes()
        assert ti.read_file(f).grid[0] == ["é", "µM"] and f.read_bytes() == before
    (tmp_path / "empty.csv").write_text("\n\n")
    (tmp_path / "old.xls").write_bytes(b"\xd0\xcf")
    (tmp_path / "zip.csv").write_bytes(b"PK\x03\x04abc")
    for name in ("empty.csv", "old.xls", "zip.csv"):
        with pytest.raises(ValueError):
            ti.read_file(tmp_path / name)


def test_text_without_numbers_does_not_crash():
    table, region, roles = chosen("just some words\nand more, words\n")
    with pytest.raises(ValueError):
        ti.extract(table.grid, region, roles)


def test_excel(tmp_path):
    openpyxl = pytest.importorskip("openpyxl")
    import datetime
    book = openpyxl.Workbook()
    book.active.title = "Notes"
    book.active.append(["nothing here"])
    sheet = book.create_sheet("Run 1")
    for row in (["Method", "A"], ["When", datetime.date(2026, 1, 2)], [], ["Time", "Signal"], [0, 1.5], [0.1, 2.25], [0.2, None], [0.3, 4]):
        sheet.append(row)
    book.save(tmp_path / "run.xlsx")
    table = ti.read_file(tmp_path / "run.xlsx", "Run 1")
    assert table.sheets == ["Notes", "Run 1"] and ti.read_file(tmp_path / "run.xlsx").sheet == "Notes"
    region = ti.guess_region(table.grid)
    data = ti.extract(table.grid, region, ti.guess_roles(table.grid, region))
    assert data.series[0].x == [0, .1, .3] and data.series[0].y == [1.5, 2.25, 4] and data.skipped == 1


def test_missing_openpyxl_is_its_own_error(tmp_path, monkeypatch):
    (tmp_path / "a.xlsx").write_bytes(b"PK\x03\x04")
    monkeypatch.setitem(sys.modules, "openpyxl", None)
    with pytest.raises(ti.NeedsOpenpyxl):
        ti.read_file(tmp_path / "a.xlsx")


def test_preset_survives_a_longer_header(tmp_path):
    table, region, roles = chosen(UV_VIS)
    store = tmp_path / "deep" / "presets.json"
    ti.save_preset("UV", table, region, ["X", "", "Y"], store)
    longer = ti.read_text("Extra line\nAnother,1\n" + UV_VIS)
    found, roles = ti.apply_preset(ti.load_presets(store)["UV"], longer)
    assert (found.first, found.last, found.header) == (9, 12, 7) and roles == ["X", "", "Y"]
    with pytest.raises(ValueError):
        ti.apply_preset(ti.load_presets(store)["UV"], ti.read_text(PLAIN))
    store.write_text("not json")
    assert ti.load_presets(store) == {}


def test_letters():
    assert [ti.letter(i) for i in (0, 25, 26, 701, 702)] == ["A", "Z", "AA", "ZZ", "AAA"]
