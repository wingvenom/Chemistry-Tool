"""The periodic table panel: electrons, ionic radii, ionization energies and isotopes."""
import pytest

pytest.importorskip("tkinter")
from tests.helpers import cut_off, descendants  # noqa: E402


@pytest.fixture
def table(root):
    from ui.panels.ptable import PeriodicPanel
    root.geometry("1000x620")
    panel = PeriodicPanel(root, lambda symbol: None)
    panel.pack(fill="both", expand=True)
    root.update()
    return panel


def pick(table, symbol):
    table.pick(next(el for el in table.data if el["symbol"] == symbol))
    table.update()


def test_electrons(table):
    view = table.electrons
    assert not view.winfo_manager()
    table.toggle_electrons()
    pick(table, "Fe")
    assert view.short.cget("text") == "[Ar] 3d⁶ 4s²" and view.name.cget("text") == "Iron"
    view.more.invoke()
    view.more.invoke()
    view.pick.set("Orbitals")
    view.turn()
    table.update()
    assert view.ion.cget("text") == "Fe²⁺" and view.short.cget("text") == "[Ar] 3d⁶"
    assert "Unpaired electrons: 4 (paramagnetic)" in view.facts.cget("text") and "6.25" in view.zeff.cget("text")
    assert view.shown() == [(3, 2)] and len(view.canvas.find_all()) == 5 + 6 + 1  # boxes, arrows and a name
    pick(table, "Zn")
    assert view.charge == 0 and "diamagnetic" in view.facts.cget("text")
    pick(table, "H")
    view.more.invoke()
    assert "bare nucleus" in view.notes.cget("text") and view.more.instate(["disabled"])


def test_shell_picture(table):
    view = table.electrons
    table.toggle_electrons()
    pick(table, "Na")

    def dots():
        return sum(view.rings.type(i) == "oval" and not view.rings.itemcget(i, "outline") for i in view.rings.find_all()) - 1  # the nucleus

    def words():
        return [view.rings.itemcget(i, "text") for i in view.rings.find_all() if view.rings.type(i) == "text"]
    assert dots() == 11 and "n = 3:  1 electron" in words()
    view.more.invoke()
    table.update()
    assert dots() == 10 and "n = 3:  emptied" in words()


def test_every_element_and_page_fits(table):
    view = table.electrons
    table.toggle_electrons()
    for page in view.PAGES:
        view.pick.set(page)
        view.turn()
        for el in table.data[::1 if page == "Shells" else 5]:
            table.pick(el)
            table.update()
            assert not [f for f in cut_off(view) if f[1]], (el["symbol"], page)
            box = view.rings.bbox("all")
            assert page != "Shells" or box[0] >= 0 and box[2] <= view.rings.winfo_width() and box[3] <= view.rings.winfo_height()


@pytest.mark.parametrize("width, together", [(820, False), (1000, False), (1500, True)])
def test_sidebar_makes_room(table, width, together):
    table.winfo_toplevel().geometry(f"{width}x620")
    table.update()
    if table.winfo_width() < width - 20:
        pytest.skip("the screen is too small")
    before = table.canvas.winfo_width()
    table.toggle_electrons()
    table.update()
    assert bool(table.left.winfo_manager()) == together and table.electrons.winfo_ismapped()
    assert together or abs(table.canvas.winfo_width() - before) < 30
    table.toggle_electrons()
    table.update()
    assert table.left.winfo_ismapped() and not table.electrons.winfo_manager() and table.canvas.winfo_width() == before


def test_second_ionization_energy(table):
    rows = {next(iter(kinds.values()))[0]: (kind, label) for kinds, kind, _unit, label in table.fields if kind}
    for symbol, second in (("Na", "47.286"), ("O", "35.121"), ("He", "54.418"), ("H", "N/A")):
        pick(table, symbol)
        kind, label = rows["ie"]
        kind.set("second")
        table.show()
        assert label.cget("text") == second, symbol
    table.update()
    sidebar = table.left
    labels = [w for w in descendants(sidebar) if w.winfo_class() == "Label" and w.winfo_ismapped()]
    assert all(w.winfo_reqwidth() <= w.winfo_width() for w in labels)


def test_colour_by_everything(table):
    from ui.panels.ptable import HEAT, UNITS
    for name in HEAT:
        table.color_by.set(name)
        table.draw()
    assert {"2nd ionization", "Ionic radius", "Z_eff (estimate)"} <= set(HEAT) and set(HEAT) - {"Category"} == set(UNITS)
    table.color_by.set("Ionic radius")
    table.draw()
    words = [table.canvas.itemcget(i, "text") for i in table.canvas.find_all() if table.canvas.type(i) == "text"]
    assert "140  2−" in words and "N/A" in words


def test_radii_list(table):
    table.toggle_electrons()
    pick(table, "Fe")
    words = [w.cget("text") for w in table.electrons.radii.winfo_children()]
    at = words.index("78 pm")
    assert words[at - 1] == "Fe²⁺" and words[at + 1] == "6 neighbours, high spin" and sum("★" in w for w in words) == 1
    pick(table, "He")
    assert [w.cget("text") for w in table.electrons.radii.winfo_children()] == ["N/A: no ionic radius is listed."]


def test_isotopes(table):
    view = table.isotopes
    table.toggle_isotopes()
    pick(table, "C")
    row = lambda a: view.table.item(str(a), "values")
    assert row(12) == ("C-12", "98.94 %", "Stable", "–") and row(14) == ("C-14", "–", "5700 years", "β⁻")
    assert row(21)[2] == "Not listed" and view.table.selection() == ("12",) and "6 protons, 6 neutrons" in view.details.cget("text")
    view.pick.set("Natural")
    view.fill()
    assert view.table.get_children() == ("12", "13")
    view.pick.set("Radioactive")
    view.fill()
    assert "12" not in view.table.get_children() and view.table.selection() == ("14",)
    view.pick.set("Natural")
    pick(table, "Tc")
    assert not view.table.get_children() and "no natural isotopes" in view.details.cget("text")


def test_only_one_view_is_open(table):
    electrons, isotopes = table.electrons, table.isotopes
    for toggle, shown in ((table.toggle_electrons, electrons), (table.toggle_isotopes, isotopes), (table.toggle_electrons, electrons),
                          (table.toggle_electrons, None)):
        toggle()
        table.update()
        assert [v for v in table.views if v.winfo_ismapped()] == ([shown] if shown else [])
        assert all(tab.on == (view is shown) for view, tab in table.views.items())
    assert table.left.winfo_ismapped()


@pytest.mark.parametrize("height", [220, 360, 700])
def test_tabs_share_one_strip(table, height):
    table.winfo_toplevel().geometry(f"1000x{height}")
    table.update()
    first, second = table.views.values()
    assert first.winfo_rootx() == second.winfo_rootx() and first.winfo_rooty() + first.winfo_height() <= second.winfo_rooty()
    for tab in (first, second):
        left, top, right, bottom = tab.bbox("all")
        assert top >= 0 and bottom <= tab.winfo_height() and left >= 0 and right <= tab.winfo_width()


def test_isotope_columns_fit(table):
    table.toggle_isotopes()
    view = table.isotopes
    for el in table.data:
        table.pick(el)
        table.update()
        needed = sum(view.table.column(c, "width") for c in view.COLUMNS)
        assert needed <= view.table.winfo_width(), (el["symbol"], needed, view.table.winfo_width())
        assert not [f for f in cut_off(view) if f[1]], el["symbol"]


def test_old_names_still_import():
    from ui.panels.ptable import SERIES, category, load_elements, position
    assert len(load_elements()) == 118 and category(26) in SERIES and position(load_elements()[0]) == (1, 1)
