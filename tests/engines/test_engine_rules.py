"""Rules every engine keeps."""
import ast
from importlib import import_module

import pytest

import engines
from tests.helpers import ROOT


def test_engines_never_import_tkinter():
    for path in (ROOT / "engines").glob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            names = [a.name for a in node.names] if isinstance(node, ast.Import) else \
                [node.module or ""] if isinstance(node, ast.ImportFrom) else []
            assert not any(n.startswith("tkinter") for n in names), path.name


@pytest.mark.parametrize("name", ["lab_engine", "table_import", "safety"])
def test_engines_do_not_use_tkinter(name):
    tree = ast.parse((ROOT / "engines" / f"{name}.py").read_text(encoding="utf-8"))
    found = {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    assert "tkinter" not in found


def test_entry_points_are_the_real_functions():
    files = {path.stem for path in (ROOT / "engines").glob("*.py")}
    assert not files & set(engines.__all__)  # a file of the same name would hide the function
    for name in engines.__all__:
        found = getattr(engines, name)
        assert callable(found) and found is getattr(import_module(found.__module__), name), name
    with pytest.raises(AttributeError):
        engines.no_such_name


def test_calc_engine_and_redox_still_offer_everything():
    calc, redox = import_module("engines.calc_engine"), import_module("engines.redox")
    assert all(hasattr(module, name) for module in (calc, redox) for name in module.__all__)
    assert calc.FORMULAS is import_module("engines.formula_cards").FORMULAS  # ksp_card adds to this one
    assert redox.POTENTIALS is import_module("engines.potentials").POTENTIALS
