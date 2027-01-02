"""Fixtures shared by every test."""
import pytest

PANELS = {"calculators": ("chem_calculators", "ChemCalculatorsPanel"), "acids": ("acid_base", "AcidBasePanel"),
          "lab": ("lab", "LabPanel")}


@pytest.fixture
def root():
    """A Tk window that is closed afterwards. Skips the test when there is no display."""
    tk = pytest.importorskip("tkinter")
    try:
        window = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    yield window
    try:
        window.destroy()
    except tk.TclError:
        pass  # the test already closed it


@pytest.fixture
def open_panel(root):
    """open_panel("calculators", "498x900", "Kinetics") shows a calculator panel, filling the window."""
    def show(name, size="498x900", group=None):
        from importlib import import_module
        module, cls = PANELS[name]
        root.geometry(size)
        panel = getattr(import_module(f"ui.panels.{module}"), cls)(root)
        panel.pack(fill="both", expand=True)
        if group:
            panel.category.set(group)
            panel.show_category()
        root.update()
        return panel
    return show
