"""Functional groups and copy/paste."""
import math
import pathlib
import sys
import types

import pytest
from rdkit import Chem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import acid_base_engine as ab  # noqa: E402
from engines import groups  # noqa: E402
from ui.editor_extras import Editor2DExtras  # noqa: E402


@pytest.mark.parametrize("name", groups.ADD_MENU)
def test_every_group_attaches_cleanly(name):
    atoms, bonds = groups.place(name, 40, 0, 0.0, 40)
    joined = [{"x": 0, "y": 0, "el": "C", "q": 0}] + atoms
    mol = ab.build_mol(joined, [[a + 1, b + 1, o] for a, b, o in bonds] + [[0, 1, 1]])
    Chem.SanitizeMol(mol)
    assert atoms[0]["x"] == pytest.approx(40) and atoms[0]["y"] == pytest.approx(0)
    assert all(math.hypot(a["x"], a["y"]) > 20 for a in atoms)  # points away from the parent


def test_the_conformers_tab_and_the_drawer_share_one_list():
    conformers = pytest.importorskip("ui.panels.conformers")
    assert conformers.TEMPLATES is groups.TEMPLATES and conformers.ADD_MENU is groups.ADD_MENU


class Fake(Editor2DExtras):
    def __init__(self):
        self.atoms = [{"x": 0, "y": 0, "el": "C", "q": 0}, {"x": 40, "y": 0, "el": "O", "q": -1}]
        self.bonds, self.wedges = [[0, 1, 1]], {(0, 1): "up"}
        self.picked, self.selected, self.sel_bond = {0, 1}, None, None
        self.clipboard, self.pointer, self.undone = ([], [], {}), (220, 100), 0
        self.status = types.SimpleNamespace(config=lambda **_: None)
        self.tool = types.SimpleNamespace(set=lambda _v: None)

    def push_undo(self):
        self.undone += 1

    def changed(self):
        pass


def test_copy_paste_keeps_bonds_charges_and_wedges_at_the_mouse():
    editor = Fake()
    editor.copy_selection()
    editor.paste()
    assert editor.bonds == [[0, 1, 1], [2, 3, 1]] and editor.wedges[(2, 3)] == "up"
    assert [a["x"] for a in editor.atoms[2:]] == [200, 240] and editor.atoms[3]["q"] == -1
    assert editor.picked == {2, 3} and editor.undone == 1
    assert editor.atoms[0]["x"] == 0  # the original is untouched


def test_copy_with_nothing_selected_does_nothing():
    editor = Fake()
    editor.picked = set()
    editor.copy_selection()
    editor.paste()
    assert len(editor.atoms) == 2


def test_molecule_follows_bonds_and_box_hit_test():
    editor = Fake()
    editor.atoms.append({"x": 300, "y": 300, "el": "N", "q": 0})
    assert editor.molecule(0) == {0, 1} and editor.molecule(2) == {2}
    assert editor.inside({0, 1}, 20, 5) and not editor.inside({0, 1}, 20, 60)
    assert not editor.inside({2}, 300, 300)  # a lone atom is dragged by the atom itself
