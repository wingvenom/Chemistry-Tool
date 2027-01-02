"""The disclaimer: its text, the startup agreement screen and the re-readable copy.

Both are drawn over the main window, and the agreement is asked for on every start.
"""
import tkinter as tk
import webbrowser

from ui.theme import ACTIVE, CARD, EDGE, HOVER, INK, PURPLE, PURPLE_LIT, UI_FONT, font
from ui.version import APP_VERSION, REPO_URL, build_mode

AGREEMENT = ("I understand this is an educational tool and not a substitute for lab SOPs "
             "or verified data. I will follow my school's academic honesty rules and will not use "
             "it to cheat.")

SECTIONS = [
    ("Educational use only", [
        "Chemistry-Tool is a study and reference aid.",
        "It is not a substitute for peer-reviewed literature, standard operating procedures "
        "(SOPs), analytical verification or your instructor's material.",
        "It is not designed for medical, clinical, industrial or regulatory decisions.",
        "This is an independent project. It is not affiliated with, sponsored by or endorsed by "
        "any university, instructor or testing organization.",
    ]),
    ("Academic honesty", [
        "This app is for learning, practice and checking your own understanding. It is not for "
        "cheating.",
        "Do not use it during an exam, quiz or any other graded work unless your instructor "
        "allows it.",
        "Rules differ between courses and schools. You are responsible for knowing and following "
        "yours. If you are not sure, ask your instructor first.",
        "Do not hand in the app's answers, drawings or graphs as your own work where that is not "
        "allowed. Credit the app where your course requires it.",
        "Wrong answers are possible. You are responsible for checking anything you submit.",
        "To the extent the law allows, the authors are not responsible for how you use the app, or "
        "for any grade, academic misconduct finding, disciplinary action or other academic "
        "consequence.",
    ]),
    ("Idealized models and approximations", [
        "Calculators assume simplified behaviour, such as ideal gases and dilute solutions "
        "where activity is taken to equal concentration. Ionic strength is generally ignored.",
        "Many constants and equations assume a reference temperature, usually 25 °C.",
        "3D shapes are single computer-generated conformers, not measured structures. Dipole "
        "estimates use Gasteiger charges on one such conformer.",
        "Built-in pKa values, A-values and other reference numbers are typical literature-style "
        "values for a kind of group, not data for your exact compound.",
    ]),
    ("Estimates and visual panels", [
        "The pKa and pKb inspectors and the equilibrium prediction use functional-group rules "
        "with rough adjustments. They are not measurements and assume water.",
        "Aromaticity, R/S labels, chair stability and similar analyses are rule-based and can "
        "be wrong for unusual structures.",
        "Curved arrows, orbitals and other drawings are your own annotations. The app does not "
        "check that a mechanism is correct.",
        "Names from PubChem and articles from Wikipedia come from third parties and are not "
        "verified by this app.",
    ]),
    ("Numerical and solver limits", [
        "Rounding and significant figures may differ from your course or lab conventions.",
        "Root-finding and iterative solvers (ICE tables, van der Waals, titration curves) can "
        "fail to converge or be inaccurate at extreme values.",
        "A wrong unit or mistyped input gives a wrong answer that can look reasonable. Check "
        "important results by hand.",
    ]),
    ("Machine learning", [
        "This version makes no machine-learning predictions.",
        "Any optional or experimental ML feature added later gives statistical estimates only, "
        "not experimental measurements, and may fail on molecules unlike its training data.",
    ]),
    ("Internet use and privacy", [
        "When the 3D view is open, the structure you draw is sent to PubChem to look up its "
        "name.",
        "Opening an element or compound article requests it from Wikipedia.",
        "The Lab panel's safety lookup sends the name, CAS number or structure to PubChem only when "
        "you press Look up or Use my drawing. Its other links open websites in your browser.",
        "Do not draw confidential or unpublished structures while connected to the internet.",
    ]),
    ("Lab safety and liability", [
        "Follow your institution's Environmental Health and Safety (EHS) rules, the Safety "
        "Data Sheets (SDS) and your supervisor's guidance.",
        "Never run a reaction, mix chemicals or prepare a solution based only on this app.",
        "Hazard information shown in the Lab panel comes from PubChem and may be incomplete or out of "
        "date. Finding nothing does not mean a chemical is safe. Use the SDS for your product.",
        "Bench timers stop when the app closes and can be missed if sound is off. Do not rely on them "
        "alone for anything safety-critical.",
        "The software is provided \"as is\", without warranty of any kind, express or implied. "
        "You use it at your own risk.",
        "To the extent the law allows, the authors are not liable for any damage, injury, loss, "
        "wrong result or academic consequence arising from its use.",
    ]),
]


# ---------- screens ----------
class DisclaimerView(tk.Frame):
    """Covers the window. With on_agree it is the startup gate; without it, a copy to read."""

    def __init__(self, root, on_agree=None, on_decline=None):
        super().__init__(root, bg="white")
        self.on_agree, self.on_decline = on_agree, on_decline
        gate = on_agree is not None
        self.place(x=0, y=0, relwidth=1, relheight=1)
        self.lift()
        # a centred column, so lines stay readable in a wide window
        page = tk.Frame(self, bg="white")
        page.place(relx=0.5, rely=0, relheight=1, anchor="n")
        self.bind("<Configure>", lambda e: page.place_configure(width=min(780, e.width)))
        if not gate:
            self.bind("<Escape>", lambda _e: self.destroy())

        tk.Label(page, text="Disclaimer", bg=PURPLE, fg="white", anchor="w", padx=12, pady=8,
                 font=font(14, "bold")).pack(fill=tk.X)
        # the controls are packed before the text, so a short screen never hides them
        bottom = tk.Frame(page, bg="white", padx=12, pady=8)
        bottom.pack(side=tk.BOTTOM, fill=tk.X)
        buttons = tk.Frame(bottom, bg="white")
        buttons.pack(side=tk.BOTTOM, fill=tk.X, pady=(6, 0))
        if gate:
            self.agreed = tk.BooleanVar(self, False)
            self.check = tk.Checkbutton(bottom, text=AGREEMENT, variable=self.agreed, bg="white",
                                        fg=INK, font=UI_FONT, anchor="w", justify=tk.LEFT,
                                        activebackground="white", highlightthickness=0,
                                        wraplength=640, command=self.update_button)
            self.check.pack(side=tk.BOTTOM, fill=tk.X)
            self.check.bind("<Configure>", lambda e: self.check.config(wraplength=max(200, e.width - 40)))
            self.continue_button = tk.Button(buttons, text="Agree and continue", bg=PURPLE,
                                             fg="white", font=UI_FONT, state=tk.DISABLED,
                                             relief=tk.FLAT, activebackground=PURPLE_LIT,
                                             activeforeground="white", disabledforeground=ACTIVE,
                                             command=self.agree)
            self.continue_button.pack(side=tk.RIGHT)
            self.decline_button = tk.Button(buttons, text="Decline", bg=CARD, fg=INK, font=UI_FONT,
                                            relief=tk.FLAT, activebackground=HOVER,
                                            command=self.decline)
            self.decline_button.pack(side=tk.RIGHT, padx=8)
        else:
            tk.Button(buttons, text="Close", bg=CARD, fg=INK, font=UI_FONT, relief=tk.FLAT, activebackground=HOVER,
                      command=self.destroy).pack(side=tk.RIGHT)
        tk.Button(buttons, text="Project page and issues", bg=CARD, fg=PURPLE, font=UI_FONT, relief=tk.FLAT, activebackground=HOVER,
                  command=lambda: webbrowser.open(REPO_URL)).pack(side=tk.LEFT)

        box = tk.Frame(page, bg=CARD, highlightthickness=1, highlightbackground=EDGE)
        box.pack(fill=tk.BOTH, expand=True, padx=12, pady=(10, 0))
        scroll = tk.Scrollbar(box, bg=ACTIVE, activebackground=ACTIVE, troughcolor=CARD, bd=0,
                              highlightthickness=0, elementborderwidth=0)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        self.text = tk.Text(box, wrap=tk.WORD, bg=CARD, fg=INK, font=UI_FONT, relief=tk.FLAT, highlightthickness=0,
                            padx=12, pady=8, width=20, height=5, yscrollcommand=scroll.set)
        self.text.pack(fill=tk.BOTH, expand=True)
        scroll.config(command=self.text.yview)
        self.write_text()

    def write_text(self):
        t = self.text
        t.tag_configure("head", font=font(11, "bold"), foreground=PURPLE,
                        spacing1=10, spacing3=4)
        t.tag_configure("item", lmargin1=8, lmargin2=20, spacing3=3)
        t.insert(tk.END, f"Chemistry-Tool version {APP_VERSION}\nBuild: {build_mode()}\n"
                         f"Project and issues: {REPO_URL}\n")
        for title, items in SECTIONS:
            t.insert(tk.END, f"{title}\n", "head")
            for item in items:
                t.insert(tk.END, f"•  {item}\n", "item")
        t.config(state=tk.DISABLED)

    def update_button(self):
        self.continue_button.config(state=tk.NORMAL if self.agreed.get() else tk.DISABLED)

    def agree(self):
        if not self.agreed.get():
            return
        self.on_agree()
        self.destroy()

    def decline(self):
        self.destroy()
        if self.on_decline:
            self.on_decline()


def ensure_agreed(root, on_decline=None):
    """Show the agreement over the window and wait. True to go on starting up."""
    answer = []
    view = DisclaimerView(root, lambda: answer.append(True), on_decline or root.destroy)
    root.protocol("WM_DELETE_WINDOW", view.decline)  # the X counts as declining
    view.focus_set()
    root.wait_window(view)
    if answer:
        root.protocol("WM_DELETE_WINDOW", root.destroy)
    return bool(answer)


def show_review(root):
    """Open the read-only copy over the window; Close or Esc goes back."""
    view = getattr(root, "_disclaimer_view", None)
    if view is None or not view.winfo_exists():
        view = root._disclaimer_view = DisclaimerView(root)
    view.lift()
    view.focus_set()
    return view
