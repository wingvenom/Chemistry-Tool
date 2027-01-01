"""Chemistry-Tool entry point: python app.py"""
import os
import tkinter as tk
from pathlib import Path

from ui.dialogs.disclaimer import ensure_agreed
from ui.window import Studio


def main() -> None:
    os.chdir(Path(__file__).resolve().parent)  # as in v1: dialogs start here
    root = tk.Tk()
    root.title("Chemistry-Tool")
    width = min(1400, int(root.winfo_screenwidth() * 0.92))  # the size Studio uses
    height = min(820, int(root.winfo_screenheight() * 0.85))
    root.geometry(f"{width}x{height}")
    if not ensure_agreed(root):  # declined: the window is already closed
        return
    Studio(root)
    root.title("Chemistry-Tool")
    root.mainloop()


if __name__ == "__main__":
    main()