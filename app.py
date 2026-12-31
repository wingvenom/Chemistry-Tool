"""Chemistry-Tool entry point: python app.py"""
import os
import tkinter as tk
from pathlib import Path

from ui.window import Studio


def main() -> None:
    os.chdir(Path(__file__).resolve().parent)  # as in v1: dialogs start here
    root = tk.Tk()
    Studio(root)
    root.title("Chemistry-Tool")
    root.mainloop()


if __name__ == "__main__":
    main()