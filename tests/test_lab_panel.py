"""The Lab panel, graph, drag-bar importer and timers, driven the way a person would."""
import math
import pathlib
import sys
import types

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
tk = pytest.importorskip("tkinter")
from engines import safety  # noqa: E402
from engines import table_import as ti  # noqa: E402
from ui.panels import chem_calculators as calc  # noqa: E402
from ui.panels import lab as panel  # noqa: E402
from ui.widgets import timers  # noqa: E402
from ui.widgets.importer import HEAD, ROW, Importer  # noqa: E402
from ui.widgets.plot import Plot, clip, ticks  # noqa: E402

FORMS = [(n, f) for group in panel.CATALOG.values() for n, forms in group.items() for f in forms]
EXPORT = "Title,A\nWhen,2026-01-02\n\nTime,Signal,SD\n" + "".join(f"{i},{i * i},{i / 10}\n" for i in range(40)) + "\nTotal,2\n"


@pytest.fixture
def root():
    try:
        window = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    window.geometry("1100x700")
    window.errors = []
    window.report_callback_exception = lambda *a: window.errors.append(a[1])
    yield window
    assert not window.errors
    window.destroy()


def wait(root, ms=20):
    done = tk.BooleanVar(root)
    root.after(ms, lambda: done.set(True))
    root.wait_variable(done)
    root.update()


def give_keyboard(root, widget):
    """Simulated key presses only arrive if the system lets this window have the keyboard."""
    widget.focus_force()
    wait(root, 50)
    if root.focus_get() is not widget:
        pytest.skip("the system kept the keyboard, as Windows can while a terminal is in front")


@pytest.fixture
def lab(root):
    p = panel.LabPanel(root, source=types.SimpleNamespace(selected_smiles=lambda: "CC(C)=O"))
    p.pack(fill="both", expand=True)
    root.update()
    return p


# ---------- calculators ----------
@pytest.mark.parametrize("name, form", FORMS, ids=[f"{n}-{f['name']}" for n, f in FORMS])
def test_every_example_works(name, form):
    target = form["targets"][0] if form["targets"] else None
    result, bad = calc.solve_with_work(name, form, calc.example_raw(form), target)
    assert not bad and result.answer and "Gives" in calc.example_text(form)


def test_reused_calculators_are_the_same_objects_and_nothing_left_the_calculator():
    assert panel.CATALOG["Solutions"]["Dilution"] is panel.CALCULATORS["Solutions"]["Dilution"]
    for group, names in (("Solutions", 5), ("Stoichiometry", 3), ("Light and lab", 3)):
        assert len(calc.CALCULATORS[group]) == names


def test_answers(lab):
    def answer(name, form=0, **values):
        f = next(f for n, f in FORMS if n == name) if not form else [f for n, f in FORMS if n == name][form]
        raw = calc.example_raw(f)
        raw.update({k: (v, raw[k][1]) for k, v in values.items()})
        return f["solve"](calc.parse(f, raw)[0])
    assert "12.08 M" in answer("Concentrated reagent").replace("12.076", "12.08") and "mL" in answer("Concentrated reagent")
    assert answer("Several dilutions").startswith("10 mM: 100 µL stock + 9.9 mL diluent")
    assert answer("Significant figures", expression="2.50*1.2").startswith("3.0 ")
    assert "3 significant" in answer("Significant figures", 1, number="0.00250", figures="")
    assert "Keep 0.38" in answer("Outliers") and "9 can be rejected" in answer("Outliers", 1)


def test_every_calculator_and_view_opens(root, lab):
    for group, calculators in lab.catalog.items():
        lab.tabs[group].invoke()
        for name in calculators:
            lab.choice.set(name)
            lab.show_calculator()
            for i in range(len(lab.forms)):
                lab.form_box.current(i)
                lab.show_form()
                root.update()
                if not lab.card:
                    lab.load_example()
                    lab.calculate()
                    assert lab.answer.cget("text"), name
    for name in lab.VIEWS:
        lab.tabs[name].invoke()
        root.update()
        assert lab.showing(name) and lab.tab.get() == name
    lab.tabs["Convert"].invoke()
    assert not any(lab.showing(v) for v in lab.VIEWS)


def test_unit_and_concentration_cards(root, lab):
    card = lab.card
    card.quantity.set("Temperature")
    card.new_quantity()
    boxes = card.grid_box.boxes
    assert boxes["K"].get() == "298.15"
    for so_far in ("2", "21", "212"):  # typing in any box drives the rest
        boxes["°F"].delete(0, "end")
        boxes["°F"].insert(0, so_far)
        card.grid_box.changed("°F")
    assert boxes["°C"].get() == "100" and boxes["°F"].get() == "212"
    card.grid_box.set("K", "-5")
    assert boxes["°C"].get() == "" and "absolute zero" in card.message.cget("text")
    card.grid_box.set("K", "5x")
    assert "not a number" in card.message.cget("text")
    lab.choice.set("Concentration converter")
    lab.show_calculator()
    lab.card.from_drawing()
    assert float(lab.card.mass.get()) == pytest.approx(58.08, abs=.01)
    lab.card.mass.delete(0, "end")
    lab.card.mass.insert(0, "Na(")  # half typed
    lab.card.show()
    boxes = lab.card.grid_box.boxes
    assert boxes["mM"].get() == "1000" and boxes["g/L"].get() == ""  # same-kind units still convert
    lab.card.mass.insert("end", "Cl)2")
    lab.card.mass.delete(0, "end")
    lab.card.mass.insert(0, "NaCl")
    lab.card.show()
    assert float(boxes["% w/v"].get()) == pytest.approx(5.844, abs=.001)


def test_typing_in_a_unit_box_with_real_keys(root, lab):
    lab.card.quantity.set("Temperature")
    lab.card.new_quantity()
    boxes = lab.card.grid_box.boxes
    give_keyboard(root, boxes["°F"])  # clicking into a box selects what is there, so typing replaces it
    for key in "212":
        boxes["°F"].event_generate(f"<KeyPress-{key}>")
        boxes["°F"].event_generate(f"<KeyRelease-{key}>")
    if root.focus_get() is not boxes["°F"]:
        pytest.skip("another window took the keyboard halfway")
    assert boxes["°C"].get() == "100" and boxes["°F"].get() == "212"


def test_uncertainty_card_keeps_values_while_the_formula_changes(root, lab):
    lab.choice.set("Error propagation")
    lab.show_calculator()
    card = lab.card
    assert card.answer.cget("text").startswith("0.10000 ± 0.00010")
    for formula in ("m/(M*", "m/M"):
        card.formula.delete(0, "end")
        card.formula.insert(0, formula)
        card.rebuild()
    assert list(card.boxes) == ["m", "M"] and card.boxes["m"][0].get() == "0.5844"
    card.formula.insert("end", "*new")
    card.rebuild()
    assert "new is missing" in card.answer.cget("text")


def test_reagent_card(root, lab):
    lab.tabs["Synthesis"].invoke()
    card = lab.card
    assert "2609 mg" in card.answer.cget("text")
    card.add()
    card.show()
    assert "type its formula" in card.answer.cget("text") and not card.out.get_children()
    card.drop(card.rows[-1])
    assert [card.out.item(i)["values"][-1] for i in card.out.get_children()] == ["limiting", ""]


# ---------- graph ----------
def test_ticks_and_clipping():
    assert ticks(0, 1, 5) == pytest.approx([0, .2, .4, .6, .8, 1]) and ticks(3, 3) == [3]
    assert clip(-10, 5, 20, 5, (0, 0, 10, 10)) == (0, 5, 10, 5) and clip(-5, -5, -1, 20, (0, 0, 10, 10)) is None


def plotted(root, x, y, **options):
    p = Plot(root)
    p.pack(fill="both", expand=True)
    root.update()
    for key, value in options.items():
        setattr(p, key, value)
    p.set_data([ti.Series("a", list(x), list(y))], "x", "y")
    return p


def test_zoom_reset_and_reading(root):
    p = plotted(root, range(11), range(11))
    sx, sy = p.to_screen(5, 5)
    p.event_generate("<Motion>", x=int(sx), y=int(sy))
    assert any("5,  5" in p.itemcget(i, "text") for i in p.find_withtag("cursor") if p.type(i) == "text")
    (ax, ay), (bx, by) = p.to_screen(2, 8), p.to_screen(6, 4)
    p.event_generate("<ButtonPress-1>", x=int(ax), y=int(ay))
    p.event_generate("<B1-Motion>", x=int(bx), y=int(by))
    p.event_generate("<ButtonRelease-1>", x=int(bx), y=int(by))
    assert p.x_range() == pytest.approx((2, 6), abs=.05)
    p.event_generate("<Button-4>", x=int(sx), y=int(sy))
    assert p.x_range()[1] - p.x_range()[0] < 4
    p.reset()
    assert p.x_range() == pytest.approx((-.5, 10.5))


@pytest.mark.parametrize("x, y", [([1], [1]), ([0, 0], [0, 0]), ([1, 2], [5, 5]), ([1e-9, 2e-9], [1e12, 2e12]),
                                  ([-1, 0, 1], [-1, 0, 1]), ([1e9, 1e9 + 1], [0, 1])])
def test_awkward_data_still_draws(root, x, y):
    p = plotted(root, x, y, style="Both")
    for log in ((True, False), (False, True), (True, True), (False, False)):
        p.log_x, p.log_y = log
        p.draw()
        assert p.find_all()
    for _ in range(80):  # zooming in for ever must stop, not crash
        p.event_generate("<Button-4>", x=200, y=150)
    for _ in range(200):
        p.event_generate("<Button-5>", x=200, y=150)


def test_big_data_is_thinned_but_keeps_its_peak(root):
    y = np.zeros(200_000)
    y[123_456] = 50
    p = plotted(root, np.arange(200_000), y, style="Line")
    tops = [min(p.coords(i)[1::2]) for i in p.find_all() if p.type(i) == "line" and len(p.coords(i)) > 20]
    assert min(tops) == pytest.approx(p.to_screen(0, 50)[1], abs=1)
    assert sum(len(p.coords(i)) for i in p.find_all() if p.type(i) == "line") < 20_000


def test_graph_view(root, lab, tmp_path, monkeypatch):
    pytest.importorskip("PIL")
    lab.show_view("graphs")
    root.update()
    view = lab.views["graphs"]
    x = np.linspace(0, 10, 200)
    view.use(ti.DataSet("t", [ti.Series("s", list(x), list(np.exp(-(x - 5) ** 2)))], 2))
    view.peaks.set(True)
    view.fit.set("Quadratic")
    view.redraw()
    text = view.info.get("1.0", "end")
    assert "1 peak over" in text and "R²" in text and "2 cell(s)" in text
    view.plot.zoom_to(4, 6, 0, 1)
    wait(root)
    assert "in view)" in view.info.get("1.0", "end")
    monkeypatch.setattr(panel.filedialog, "asksaveasfilename", lambda **_k: str(tmp_path / "g.png"))
    view.export()
    assert (tmp_path / "g.png").stat().st_size > 1000 and lab.current_plot() is view.plot


# ---------- measuring on the graph ----------
@pytest.fixture
def graph(root, lab):
    lab.show_view("graphs")
    view = lab.views["graphs"]
    x = np.linspace(0, 10, 201)
    two = np.exp(-(x - 3) ** 2 / 0.18) + 2 * np.exp(-(x - 7) ** 2 / 0.18)
    view.use(ti.DataSet("t", [ti.Series("peaks", list(x), list(two)), ti.Series("square", list(x), list(x ** 2))], 0))
    wait(root)
    return view


def mouse(root, view, x0, x1=None):
    """Click at an x on the graph, or drag from one to another."""
    p = view.plot
    y = int(sum(p.box()[1::2]) / 2)
    a = round(p.column(x0))
    b = a if x1 is None else round(p.column(x1))
    p.event_generate("<ButtonPress-1>", x=a, y=y)
    if b != a:
        p.event_generate("<B1-Motion>", x=(a + b) // 2, y=y)
        p.event_generate("<B1-Motion>", x=b, y=y)
    p.event_generate("<ButtonRelease-1>", x=b, y=y)
    root.update()


def pick(root, view, tool):
    view.tool.set(tool)
    view.change_tool()
    wait(root)


def rows(tree):
    return [list(map(str, tree.item(i)["values"])) for i in tree.get_children()]


def test_integrating_with_the_mouse(root, graph):
    each = math.sqrt(0.18 * math.pi)
    pick(root, graph, "Integrate")
    mouse(root, graph, 1.5, 4.5)
    mouse(root, graph, 8.5, 5.5)  # backwards works too
    got = rows(graph.areas)
    assert [float(r[3]) for r in got] == pytest.approx([each, 2 * each], rel=2e-3)
    assert [float(r[4]) for r in got] == pytest.approx([33.33, 66.67], abs=.1)
    assert graph.plot.view is None  # it measured, and didn't zoom
    low, high = graph.regions[0][0]
    p = graph.plot
    p.event_generate("<ButtonPress-1>", x=round(p.column(high)), y=int(p.box()[3] - 12))
    p.event_generate("<B1-Motion>", x=round(p.column(3)), y=int(p.box()[3] - 12))
    p.event_generate("<ButtonRelease-1>", x=round(p.column(3)), y=int(p.box()[3] - 12))
    root.update()
    assert graph.regions[0][0] == (low, pytest.approx(3, abs=.05)) and len(graph.regions[0]) == 2
    graph.baseline.set("Down to zero")
    graph.redraw()
    assert float(rows(graph.areas)[0][3]) == pytest.approx(each / 2, rel=.05)
    graph.add_peaks()
    assert [float(r[3]) for r in rows(graph.areas)] == pytest.approx([each, 2 * each], rel=.02)
    graph.areas.selection_set(graph.areas.get_children()[0])
    graph.remove_region()
    assert len(rows(graph.areas)) == 1
    graph.copy_areas()
    assert root.clipboard_get().startswith("No.\tFrom\tTo\tArea")


def test_slope_tools(root, graph):
    graph.series.set(graph.series.values[1])
    graph.change_series()
    graph.fit.set("Quadratic")
    pick(root, graph, "Slope at a point")
    mouse(root, graph, 4)
    row = rows(graph.slope_table)[0]
    at = float(row[1])
    assert at == pytest.approx(4, abs=.06) and float(row[4]) == pytest.approx(2 * at) == pytest.approx(float(row[5]))
    pick(root, graph, "Slope between points")
    mouse(root, graph, 2, 6)
    a, b = map(float, rows(graph.slope_table)[1][1].split(" to "))
    assert float(rows(graph.slope_table)[1][4]) == pytest.approx(a + b, rel=1e-4)
    mouse(root, graph, 1)  # two clicks do the same as a drag
    assert len(rows(graph.slope_table)) == 2 and graph.first is not None
    mouse(root, graph, 3)
    assert len(rows(graph.slope_table)) == 3 and graph.first is None
    graph.at.insert(0, "5")
    graph.type_slope()
    assert rows(graph.slope_table)[3][4] == "10" and not graph.at.get()
    graph.at.insert(0, "50")
    graph.type_slope()
    assert "outside the data" in graph.slope_trouble.cget("text") and len(rows(graph.slope_table)) == 4
    for log in (True, False):
        graph.log_x.set(log)
        graph.log_y.set(log)
        graph.redraw()
    graph.series.set(graph.series.values[0])
    graph.change_series()
    assert not rows(graph.slope_table)  # each series keeps its own
    graph.use(graph.data)
    assert not graph.slopes and graph.plot.tool == "zoom" and not graph.slope_box.winfo_ismapped()


# ---------- importer ----------
@pytest.fixture
def importer(root, monkeypatch, tmp_path):
    monkeypatch.setattr(ti, "PRESETS", tmp_path / "presets.json")
    got = []
    view = Importer(root, lambda _s, d, m: ti.read_text(EXPORT, d, m), "run.csv", got.append)
    view.got = got
    root.update()
    wait(root, 160)
    return view


def drag(root, view, which, row):
    """Pull a bar to the top edge of a row (counted from 0) with the mouse."""
    g, y = view.grid_view, view.bar_y(which)
    g.event_generate("<ButtonPress-1>", x=300, y=int(y))
    for step in (.5, 1):
        g.event_generate("<B1-Motion>", x=300, y=int(y + step * (HEAD + (row - view.top) * ROW - y)))
    g.event_generate("<ButtonRelease-1>", x=300, y=int(HEAD + (row - view.top) * ROW))
    root.update()


def test_the_first_guess_is_right(root, importer):
    r = importer.region
    assert (r.first, r.last, r.header) == (4, 43, 3) and importer.roles == ["X", "Y", "Y"]
    assert importer.plot.series and "40 rows" in importer.status.cget("text")


def test_dragging_the_bars(root, importer):
    drag(root, importer, "first", 8)
    assert importer.region.first == 8 and importer.rows["first"].get() == "9"
    drag(root, importer, "first", 4)
    assert importer.region.first == 4 and importer.region.header == 3
    importer.show_row(43)
    drag(root, importer, "last", 40)
    assert importer.region.last == 39
    importer.set_first(9999)  # never past the other bar
    assert importer.region.first == importer.region.last == 39


def test_column_headings_and_name_row(root, importer):
    g = importer.grid_view
    x = 54 + importer.edges[2] + 20
    for expected in ("±", "", "X"):
        g.event_generate("<ButtonPress-1>", x=x, y=20)
        g.event_generate("<ButtonRelease-1>", x=x, y=20)
        assert importer.roles[2] == expected
    assert importer.roles == ["Y", "Y", "X"]  # only one X at a time
    row = HEAD + (importer.region.header - importer.top) * ROW + 5
    g.event_generate("<ButtonPress-1>", x=300, y=row)
    assert importer.region.header is None
    g.event_generate("<ButtonPress-1>", x=300, y=row)
    assert importer.region.header == 3
    importer.roles = ["X", "Y", "±"]
    importer.finish()
    data = importer.got[0]
    assert data.x_name == "Time" and data.series[0].name == "Signal" and data.series[0].error[10] == 1.0
    assert not importer.winfo_exists()


def test_typed_rows_bad_choices_and_cancel(root, importer):
    for text, expected in (("10", 9), ("abc", 9), ("-5", 0)):
        importer.rows["first"].delete(0, "end")
        importer.rows["first"].insert(0, text)
        importer.typed("first")
        assert importer.region.first == expected
    importer.roles = ["X", "", ""]
    importer.show_preview()
    assert "Y" in importer.status.cget("text") and importer.use.instate(["disabled"])


def test_escape_cancels(root, importer):
    give_keyboard(root, importer.grid_view)
    importer.grid_view.event_generate("<Escape>")
    assert not importer.winfo_exists() and importer.got == []


def test_shortcuts_of_the_main_window_stay_off(root, importer):
    hits = []
    root.bind("<Delete>", lambda _e: hits.append(1))
    give_keyboard(root, importer.grid_view)
    importer.grid_view.event_generate("<Delete>")
    assert not hits


def test_preset_round_trip(root, importer, monkeypatch):
    monkeypatch.setattr("ui.widgets.importer.simpledialog.askstring", lambda *_a, **_k: "HPLC")
    importer.roles = ["X", "", "Y"]
    importer.save_preset()
    importer.guess()
    assert importer.roles == ["X", "Y", "Y"]
    importer.preset.set("HPLC")
    importer.use_preset()
    assert importer.roles == ["X", "", "Y"] and importer.region.header == 3


def test_closing_mid_drag_leaves_no_timer(root, importer):
    g = importer.grid_view
    importer.show_row(0)
    g.event_generate("<ButtonPress-1>", x=300, y=int(importer.bar_y("first")))
    g.event_generate("<B1-Motion>", x=300, y=g.winfo_height() + 40)
    wait(root, 80)
    importer.destroy()
    wait(root, 150)


def test_missing_openpyxl_offers_to_install(root, lab, tmp_path, monkeypatch):
    (tmp_path / "a.xlsx").write_bytes(b"PK\x03\x04")
    monkeypatch.setitem(sys.modules, "openpyxl", None)
    asked = []
    lab.source.install_package = lambda name, _why: asked.append(name) or False
    with pytest.raises(ValueError, match="CSV"):
        panel.import_file(lab, str(tmp_path / "a.xlsx"), print)
    assert asked == ["openpyxl"]
    assert not [w for w in root.winfo_children() if isinstance(w, Importer)]


# ---------- calibration ----------
def test_calibration_view(root, lab):
    lab.show_view("calibration")
    view = lab.views["calibration"]
    view.example()
    rows = [view.results.item(i)["values"] for i in view.results.get_children()]
    assert rows[0][:2] == ["Sample A", "6.207 µM"] and "R² = 0.99776" in view.answer.cget("text")
    assert rows[1][3] == "" and len(view.plot.series) == 2 and len(view.residuals.series[0][1]) == 7
    view.put(view.unknowns, "90\n1.6")
    view.show()
    assert [view.results.item(i)["values"][3] for i in view.results.get_children()] == ["outside the standards", "below the detection limit"]
    view.put(view.standards, "1, 2\n2")
    view.show()
    assert "line 2" in view.answer.cget("text") and not view.plot.series
    view.use(ti.DataSet("c", [ti.Series("r1", [0, 1, 2], [0, 1.1, 2]), ti.Series("r2", [0, 1, 2], [.1, .9, 2.2])], 0))
    assert view.standards.get("1.0", "end-1c") == "0, 0, 0.1\n1, 1.1, 0.9\n2, 2, 2.2" and view.line.n == 6


# ---------- safety ----------
def words(widget):
    found = [widget.cget("text")] if isinstance(widget, tk.Label) else []
    for child in widget.winfo_children():
        found += words(child)
    return found


def test_safety_view_never_implies_safe(root, lab, monkeypatch):
    lab.show_view("safety")
    view = lab.views["safety"]
    replies = {"none": safety.Hazards("X", 1), "odd": safety.NotFound(), "down": safety.Offline("No internet.")}

    def reply(query, smiles=False):
        if isinstance(replies[query], Exception):
            raise replies[query]
        return replies[query]

    monkeypatch.setattr(panel.safety, "look_up", reply)
    for query, expected in (("none", safety.NO_DATA), ("odd", safety.NO_DATA), ("down", "says nothing about whether it's safe")):
        view.query.delete(0, "end")
        view.query.insert(0, query)
        view.search()
        wait(root, 250)
        assert expected in " ".join(words(view.card))


def test_only_the_newest_safety_answer_is_shown(root, lab, monkeypatch):
    import time
    lab.show_view("safety")
    view = lab.views["safety"]

    def reply(query, smiles=False):
        time.sleep(.3 if query == "slow" else .01)
        return safety.Hazards(query, 1, signal="Danger")

    monkeypatch.setattr(panel.safety, "look_up", reply)
    for query in ("slow", "fast"):
        view.query.delete(0, "end")
        view.query.insert(0, query)
        view.search()
    wait(root, 600)
    assert view.found.title == "fast" and "DANGER" in words(view.card)


def test_nothing_is_sent_until_asked(root, lab, monkeypatch):
    monkeypatch.setattr(panel.safety, "look_up", lambda *_a, **_k: pytest.fail("looked up without being asked"))
    opened = []
    monkeypatch.setattr(panel.webbrowser, "open", opened.append)
    lab.show_view("safety")
    view = lab.views["safety"]
    view.query.insert(0, "67-64-1")
    wait(root, 200)
    view.visit(safety.CAMEO_SEARCH)
    assert opened == [safety.CAMEO_SEARCH] and root.clipboard_get() == "67-64-1"


# ---------- timers ----------
@pytest.mark.parametrize("text, seconds", [("5", 300), ("0.5", 30), ("5:00", 300), ("1:30:00", 5400), ("45s", 45), ("2h 15m", 8100), ("90:00", 5400)])
def test_durations(text, seconds):
    assert timers.read_duration(text) == seconds


@pytest.mark.parametrize("text", ["", "abc", "0", "-5", "5:75", "1:2:3:4", "h", "nan", "inf", "1000:00:00"])
def test_bad_durations(text):
    with pytest.raises(ValueError):
        timers.read_duration(text)


def test_clock():
    assert [timers.clock(s) for s in (0, 75, 3675, -4)] == ["0:00", "1:15", "1:01:15", "0:00"]
    assert timers.clock(61.26, tenths=True) == "1:01.2"


class Quiet:
    """An alarm that only remembers what it was told."""

    def __init__(self, works=True):
        self.works, self.said = works, []

    def start(self, loop=True):
        self.said.append("start" if loop else "test")
        return self.works

    def stop(self):
        self.said.append("stop")

    def keep_going(self):
        pass


@pytest.mark.parametrize("state", ["running", "paused", "done"])
def test_adding_time(root, state):
    at = [0.0]
    board = timers.TimerBoard(root, now=lambda: at[0], alarm=Quiet())
    t = board.add("A", 60)
    at[0] = 20
    if state == "paused":
        t.toggle()
    if state == "done":
        at[0] = 61
        board.tick()
        assert t.rang
    board.more(t, 10)
    assert t.left() == {"running": 50, "paused": 50, "done": 10}[state] and not t.rang and not board.banners
    assert (t.held is not None) == (state == "paused")
    board.remove(t)


def test_time_buttons_on_the_form(root):
    view = timers.TimerView(root, timers.TimerBoard(root, alarm=Quiet()))
    view.fill("5:00")
    for seconds in (1, 5, 10):
        view.add_time(seconds)
    assert view.time.get() == "5:16"
    view.fill("")
    view.add_time(10)
    assert view.time.get() == "0:10"


def test_the_alarm_sounds_until_dismissed(root):
    at, rung = [0.0], []
    board = timers.TimerBoard(root, now=lambda: at[0], alarm=Quiet())
    a, b = board.add("A", 5), board.add("B", 5)
    at[0] = 6
    board.tick()
    assert board.alarm.said == ["start", "start"]
    board.dismiss(a)
    assert "stop" not in board.alarm.said  # B still needs dismissing
    board.dismiss(b)
    assert board.alarm.said[-1] == "stop"
    root.bell = lambda *_a: rung.append(1)
    mute = timers.TimerBoard(root, now=lambda: at[0], alarm=Quiet(works=False))
    mute.add("C", 1)
    at[0] = 9
    for _ in range(6):
        mute.tick()
        if mute.job:
            root.after_cancel(mute.job)
            mute.job = None
    assert rung  # no player: the system bell instead
    for t in list(mute.timers):
        mute.remove(t)


def test_alarm_on_windows(monkeypatch, tmp_path):
    import wave
    from ui.widgets import sound
    calls = []
    fake = types.SimpleNamespace(SND_FILENAME=1, SND_ASYNC=2, SND_NODEFAULT=4, SND_LOOP=8,
                                 PlaySound=lambda path, flags: calls.append((path, flags)))
    monkeypatch.setitem(sys.modules, "winsound", fake)
    monkeypatch.setattr(sound.sys, "platform", "win32")
    monkeypatch.setattr(sound.tempfile, "gettempdir", lambda: str(tmp_path))
    alarm = sound.Alarm()
    assert alarm.start() and calls[-1] == (str(tmp_path / "chemistry_tool_alarm.wav"), 15)
    alarm.keep_going()
    alarm.stop()
    assert calls[-1] == (None, 0) and alarm.start(loop=False) and calls[-1][1] == 7
    with wave.open(str(tmp_path / "chemistry_tool_alarm.wav")) as w:
        assert w.getnframes() / w.getframerate() == pytest.approx(2)
        assert max(np.abs(np.frombuffer(w.readframes(10 ** 6), "<i2").astype(int))) > 20000

    def broken(*_a):
        raise RuntimeError("no device")
    fake.PlaySound = broken
    assert alarm.start() is False  # falls back instead of crashing
    alarm.stop()


def test_timers_keep_time_and_ring_once(root):
    at = [1000.0]
    board = timers.TimerBoard(root, now=lambda: at[0], alarm=Quiet())
    root.title("App")
    a, b = board.add("Reflux", 60), board.add("", 30)
    assert b.name == "Timer 2" and board.next_up() is b
    b.toggle()
    at[0] += 100  # as after the computer was asleep: late, but never lost
    board.tick()
    assert a.rang and not b.rang and b.left() == 30 and list(board.banners) == [a] and "Reflux" in root.title()
    board.tick()
    assert len(board.banners) == 1
    board.more(a, 300)
    assert a.left() == 300 and not board.banners and root.title() == "App"
    b.toggle()
    assert b.left() == 30 and len(board.busy()) == 2
    for t in (a, b):
        board.remove(t)
    board.wake()
    if board.job:
        root.after_cancel(board.job)
        board.job = None
    board.tick()
    assert board.job is None  # an idle board costs nothing


def test_stopwatch():
    at = [0.0]
    w = timers.Stopwatch(lambda: at[0])
    w.toggle()
    at[0] = 5
    w.lap()
    w.toggle()
    at[0] = 50
    assert w.elapsed() == 5 and w.laps == [5]
    w.toggle()
    at[0] = 52
    assert w.elapsed() == 7


def test_timers_outlive_the_panel_and_quitting_asks_first(root, monkeypatch):
    import ui.window as window
    app = window.Studio(root)
    app.namer.name_for = lambda *_a: ""
    app.open_timers()
    view = app.lab_panel.views["timer"]
    view.fill("10:00")
    view.name.insert(0, "Column")
    view.start()
    app.toggle_3d()
    app.toggle_calculators()
    root.update()
    root.geometry("1200x700")
    root.update()
    app.timers.tell()
    assert app.timers.busy() and "Column" in app.timer_chip.cget("text") and app.timer_chip.winfo_ismapped()
    asked, closed = [], []
    monkeypatch.setattr(app.root, "destroy", lambda: closed.append(1))
    monkeypatch.setattr(window.messagebox, "askyesno", lambda *_a: asked.append(1) or False)
    app.close_app()
    assert asked and not closed
    app.timers.remove(app.timers.timers[0])
    app.timers.wake()
    app.close_app()
    assert closed and len(asked) == 1 and not app.timer_chip.winfo_manager()
    app.toggle_lab()
    app.select_window("lab")
    saved = []
    app.save = saved.append
    app.save_selected()
    assert saved == [app.c2d]  # no graph yet, so the drawing as before
    monkeypatch.undo()


# ---------- layout ----------
def test_no_button_or_list_is_cut_off(root, lab):
    """Every button keeps its full width inside the panel, even in a narrow window."""
    from tkinter import ttk

    def check(widget, edge, where):
        for child in widget.winfo_children():
            if child.winfo_ismapped():
                right = child.winfo_rootx() + child.winfo_width()
                if isinstance(child, (ttk.Button, ttk.Radiobutton, ttk.Checkbutton, ttk.Combobox)):
                    assert child.winfo_width() >= child.winfo_reqwidth() and right <= edge, (where, child)
                    width = child.cget("width")
                    if isinstance(child, ttk.Combobox):
                        assert width > max(len(str(v)) for v in child["values"])
                    else:  # a fixed width is a guess about the font; only a minimum is allowed
                        assert str(width) == "" or int(str(width)) <= 0, (where, child.cget("text"))
                check(child, min(edge, right), where)

    for width in (410, 700):
        root.geometry(f"{width}x700")
        for group in lab.catalog:
            lab.tabs[group].invoke()
            for name in lab.catalog[group]:
                lab.choice.set(name)
                lab.show_calculator()
                root.update()
                check(lab, lab.winfo_rootx() + width, name)
        for name in lab.VIEWS:
            lab.show_view(name)
            if name == "graphs":
                lab.views[name].use(ti.DataSet("x", [ti.Series("Sample one", [1, 2], [1, 2]), ti.Series("b", [1, 2], [2, 3])], 0))
                root.update()
                assert lab.views[name].plot.winfo_height() >= 230  # the graph is never squeezed away
            if name == "timer" and not lab.board.timers:
                lab.board.add("Column", 60)
            root.update()
            check(lab, lab.winfo_rootx() + width, name)
    for timer in list(lab.board.timers):
        lab.board.remove(timer)


def test_the_example_file_goes_all_the_way_through(root, lab):
    lab.show_view("graphs")
    view = lab.views["graphs"]
    importer = view.bring(panel.example_file)
    assert importer.region.first == 7 and importer.region.last == 182 and importer.dataset().skipped == 3
    importer.finish()
    view.peaks.set(True)
    view.redraw()
    text = view.info.get("1.0", "end")
    assert "2 peaks" in text and "x = 450, y = 0.92" in text and "x = 560, y = 0.37" in text
