"""Headless checks on the calculator catalogue: order, single definition and behaviour."""
import ast
import importlib
import pathlib
import sys

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
pytest.importorskip("tkinter")
from engines import calc_engine as ce  # noqa: E402
from ui.panels import acid_base, chem_calculators as panel  # noqa: E402

SOURCE = (ROOT / "ui" / "panels" / "chem_calculators.py").read_text(encoding="utf-8")
ORDER = ["Equations", "Stoichiometry", "Solutions", "Gases", "Equilibria", "Thermodynamics",
         "Electrochemistry", "Kinetics", "Bonds", "Light and lab"]
FORMS = [(group, name, form) for catalog in (panel.CALCULATORS, acid_base.CATALOG)
         for group, calculators in catalog.items()
         for name, forms in calculators.items() for form in forms]


def test_category_order():
    assert list(panel.CALCULATORS) == ORDER
    assert panel.ChemCalculatorsPanel.catalog is panel.CALCULATORS


def test_catalogue_is_defined_once_and_never_changed():
    stores = deletes = 0
    for node in ast.walk(ast.parse(SOURCE)):
        if isinstance(node, ast.Name) and node.id == "CALCULATORS":
            stores += isinstance(node.ctx, ast.Store)
        if isinstance(node, (ast.Subscript, ast.Attribute)):
            base = node.value
            while isinstance(base, ast.Subscript):
                base = base.value
            if getattr(base, "id", "") == "CALCULATORS":
                assert not isinstance(node.ctx, (ast.Store, ast.Del))
                deletes += getattr(node, "attr", "") in ("pop", "update", "clear", "setdefault")
    assert (stores, deletes) == (1, 0)


def test_reimport_gives_the_same_layout():
    before = {group: list(calcs) for group, calcs in panel.CALCULATORS.items()}
    importlib.reload(panel)
    assert {group: list(calcs) for group, calcs in panel.CALCULATORS.items()} == before


@pytest.mark.parametrize("group, name, form", FORMS, ids=[f"{g}-{n}-{f['name']}" for g, n, f in FORMS])
def test_every_example_calculates(group, name, form):
    assert "Gives" in panel.example_text(form)


def test_shared_constants_live_in_the_engine():
    assert panel.CONC is ce.CONC and panel.TEMP is ce.TEMP
    assigned = {t.id for n in ast.parse(SOURCE).body if isinstance(n, ast.Assign)
                for t in ast.walk(n) if isinstance(t, ast.Name) and isinstance(t.ctx, ast.Store)}
    assert not assigned & {"R", "R_J", "FARADAY", "H", "C_LIGHT", "CONC", "VOL", "TEMP", "PRES"}
