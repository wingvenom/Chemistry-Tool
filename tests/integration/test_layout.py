"""Every button, dropdown and label of every calculator is as wide as its words."""
import pytest

pytest.importorskip("tkinter")
from tests.helpers import cut_off  # noqa: E402


@pytest.mark.parametrize("which", ["calc", "acid"])
def test_every_option_fits(root, which):
    from ui.panels.acid_base import AcidBasePanel
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    # as wide as the panel is in a 1000 pixel window, allowing for a larger text size on this screen
    scale = max(1, root.winfo_fpixels("1i") / 96)
    root.geometry(f"{round(498 * scale)}x700")
    panel = {"calc": ChemCalculatorsPanel, "acid": AcidBasePanel}[which](root)
    panel.pack(fill="both", expand=True)
    root.update()
    if panel.winfo_width() < 480 * scale:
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


def test_dropdown_text_can_be_seen_in_every_state(root):
    """The clam theme makes it white once the dropdown has the focus, and the field is white too."""
    from itertools import combinations
    from tkinter import ttk

    from ui.theme import apply_theme
    apply_theme(root)
    style = ttk.Style(root)
    extra = ("focus", "active", "pressed", "selected", "disabled")
    for state in (("readonly", *more) for n in range(4) for more in combinations(extra, n)):
        for text, field in (("foreground", "fieldbackground"), ("selectforeground", "selectbackground")):
            colours = [root.winfo_rgb(style.lookup("TCombobox", option, state)) for option in (text, field)]
            assert sum(abs(a - b) for a, b in zip(*colours)) > 65535, (state, text)
