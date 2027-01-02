"""Rules every engine keeps."""
import ast

import pytest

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
