"""Startup agreement: asked on every start, and what declining does."""
import pathlib
import sys
import tkinter as tk

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import app  # noqa: E402
from ui.dialogs import disclaimer as d  # noqa: E402


@pytest.fixture
def root():
    try:
        window = tk.Tk()
    except tk.TclError:
        pytest.skip("no display")
    yield window
    try:
        window.destroy()
    except tk.TclError:
        pass  # a test already closed it


def answer(root, act):
    """Run act(view) once the startup screen is up."""
    def look():
        found = [w for w in root.winfo_children() if isinstance(w, d.DisclaimerView)]
        act(found[0]) if found else root.after(20, look)
    root.after(50, look)


def test_continue_needs_the_checkbox_and_it_asks_every_time(root):
    seen = []

    def act(view):
        seen.append(str(view.continue_button["state"]))
        view.agree()  # ignored while unchecked
        seen.append(view.winfo_exists())
        view.check.invoke()
        view.continue_button.invoke()

    for _start in range(2):
        answer(root, act)
        assert d.ensure_agreed(root) is True
    assert seen == ["disabled", 1] * 2


def test_it_is_part_of_the_main_window(root):
    def act(view):
        assert not [w for w in root.winfo_children() if isinstance(w, tk.Toplevel)]
        assert view.winfo_toplevel() is root
        view.decline()

    answer(root, act)
    d.ensure_agreed(root, on_decline=lambda: None)


@pytest.mark.parametrize("how", ["button", "close box"])
def test_declining_calls_the_exit_hook(root, how):
    calls = []

    def act(view):
        if how == "button":
            view.decline_button.invoke()
        else:
            root.tk.call(root.protocol("WM_DELETE_WINDOW"))

    answer(root, act)
    assert d.ensure_agreed(root, on_decline=lambda: calls.append(1)) is False
    assert calls == [1]


def test_by_default_declining_closes_the_app(root):
    answer(root, lambda view: view.decline())
    assert d.ensure_agreed(root) is False
    with pytest.raises(tk.TclError):
        root.winfo_exists()


def test_main_builds_nothing_when_declined(monkeypatch):
    built = []
    fake = type("Root", (), {"title": lambda *a: None, "geometry": lambda *a: None,
                             "winfo_screenwidth": lambda self: 1280,
                             "winfo_screenheight": lambda self: 800,
                             "mainloop": lambda *a: built.append("loop")})
    monkeypatch.setattr(app.tk, "Tk", fake)
    monkeypatch.setattr(app, "ensure_agreed", lambda root: False)
    monkeypatch.setattr(app, "Studio", lambda root: built.append("studio"))
    monkeypatch.chdir(".")  # main() changes folder; put it back afterwards
    app.main()
    assert built == []


def test_the_review_copy_opens_once_and_is_read_only(root):
    first = d.show_review(root)
    assert d.show_review(root) is first
    assert str(first.text["state"]) == "disabled" and "Lab safety" in first.text.get("1.0", "end")
    first.destroy()
    assert d.show_review(root) is not first
