"""The calculator panels import, build if there is a display, and hold no maths."""
import ast
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
tk = pytest.importorskip("tkinter")


def test_panels_import():
    from ui.panels import acid_base, chem_calculators
    assert "Bonds" in chem_calculators.CALCULATORS and acid_base.CATALOG


def test_panels_build():
    from ui.panels.acid_base import AcidBasePanel
    from ui.panels.chem_calculators import ChemCalculatorsPanel
    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    for cls in (ChemCalculatorsPanel, AcidBasePanel):
        cls(root)
    root.destroy()


@pytest.mark.parametrize("name", ["chem_calculators", "acid_base"])
def test_panels_leave_maths_to_the_engines(name):
    tree = ast.parse((ROOT / "ui" / "panels" / f"{name}.py").read_text(encoding="utf-8"))
    imported = [a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names]
    assert "math" not in imported
