"""Every button, dropdown and label of every calculator is as wide as its words."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
tk = pytest.importorskip("tkinter")
WORDS = {"TRadiobutton", "TButton", "Radiobutton", "Button", "Label"}


def descendants(widget):
    for child in widget.winfo_children():
        yield child
        yield from descendants(child)


def cut_off(panel):
    """(class, text) of whatever is narrower than its words or sticks out of a box around it."""
    found = []
    for widget in descendants(panel):
        if not widget.winfo_ismapped() or widget.winfo_class() not in WORDS:
            continue
        left, right, scrolls, outer = widget.winfo_rootx(), widget.winfo_rootx() + widget.winfo_width(), False, widget.master
        inside = True
        while outer is not panel.master:
            scrolls = scrolls or outer.winfo_class() == "Canvas" and bool(str(outer.cget("xscrollcommand")))
            inside = inside and left >= outer.winfo_rootx() and right <= outer.winfo_rootx() + outer.winfo_width()
            outer = outer.master
        if not scrolls and (widget.winfo_reqwidth() > widget.winfo_width() or not inside):
            found.append((widget.winfo_class(), str(widget.cget("text"))[:40]))
    return found


@pytest.mark.parametrize("which", ["calc", "acid"])
def test_every_option_fits(which):
    from ui.panels.acid_base import AcidBasePanel
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    # as wide as the panel is in a 1000 pixel window, allowing for a larger text size on this screen
    scale = max(1, root.winfo_fpixels("1i") / 96)
    root.geometry(f"{round(498 * scale)}x700")
    panel = {"calc": ChemCalculatorsPanel, "acid": AcidBasePanel}[which](root)
    panel.pack(fill="both", expand=True)
    root.update()
    if panel.winfo_width() < 480 * scale:
        root.destroy()
        pytest.skip("the screen is too small")
    problems = {}
    for group, calculators in panel.catalog.items():
        panel.category.set(group)
        panel.show_category()
        for name in calculators:
            panel.choice.set(name)
            panel.show_calculator()
            for i, form in enumerate(panel.forms):
                panel.form_box.current(i)
                panel.show_form()
                if panel.card is None:
                    panel.load_example()
                    panel.calculate()
                root.update()
                if found := cut_off(panel):
                    problems[group, name, form["name"]] = found
    root.destroy()
    assert not problems


def test_dropdown_text_can_be_seen_in_every_state():
    """The clam theme makes it white once the dropdown has the focus, and the field is white too."""
    from itertools import combinations
    from tkinter import ttk

    from ui.theme import apply_theme
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    apply_theme(root)
    style = ttk.Style(root)
    extra = ("focus", "active", "pressed", "selected", "disabled")
    for state in (("readonly", *more) for n in range(4) for more in combinations(extra, n)):
        for text, field in (("foreground", "fieldbackground"), ("selectforeground", "selectbackground")):
            colours = [root.winfo_rgb(style.lookup("TCombobox", option, state)) for option in (text, field)]
            assert sum(abs(a - b) for a, b in zip(*colours)) > 65535, (state, text)
    root.destroy()


def test_calculators_are_buttons_and_units_are_dropdowns():
    from tkinter import ttk

    from ui.panels.chem_calculators import ChemCalculatorsPanel
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    panel = ChemCalculatorsPanel(root)
    panel.pack(fill="both", expand=True)
    for group, calculators in panel.catalog.items():
        panel.tabs[group].invoke()
        buttons = {b.cget("text"): b for b in panel.pills.winfo_children()}
        assert list(buttons) == list(calculators) and not panel.choice.winfo_manager()
        for name, button in buttons.items():
            button.invoke()
            assert panel.choice.get() == name and panel.forms is calculators[name]
    panel.tabs["Gases"].invoke()
    assert any("mL" in w["values"] for w in descendants(panel.card) if isinstance(w, ttk.Combobox))
    root.destroy()
