"""Bench timers and a stopwatch. TimerBoard keeps time for the whole app, so closing the panel stops nothing."""
import time
import tkinter as tk
from tkinter import ttk

from ui.widgets.flow import Flow, Page
from ui.widgets.sound import Alarm
from ui.theme import (ACTIVE, CARD, EDGE, ERROR, INK, MUTED, PURPLE, UI_FONT, WHITE, font, hairline)


def clock(seconds, tenths=False):
    """75 gives 1:15, 3675 gives 1:01:15."""
    if tenths:
        whole, part = divmod(int(max(0, seconds) * 10 + 1e-6), 10)
    else:
        whole, part = int(max(0, seconds)), None
    hours, rest = divmod(whole, 3600)
    minutes, secs = divmod(rest, 60)
    text = f"{hours}:{minutes:02}:{secs:02}" if hours else f"{minutes}:{secs:02}"
    return text if part is None else f"{text}.{part}"


def read_duration(text):
    """Seconds from "90" (minutes), "5:00", "1:30:00", "45s", "2h 15m". ValueError otherwise."""
    text = text.strip().lower()
    try:
        if ":" in text:
            parts = [float(p) for p in text.split(":")]
            if len(parts) > 3 or any(p < 0 for p in parts) or any(p >= 60 for p in parts[1:]):
                raise ValueError
            seconds = 0.0
            for part in parts:
                seconds = seconds * 60 + part
        elif text and text[-1] in "hms":
            seconds, number = 0.0, ""
            for ch in text:
                if ch in "hms":
                    seconds += float(number) * {"h": 3600, "m": 60, "s": 1}[ch]
                    number = ""
                elif not ch.isspace():
                    number += ch
        else:
            seconds = float(text) * 60
    except ValueError:
        raise ValueError("Type minutes (5), or 5:00, 1:30:00, 45s, 2h 15m.") from None
    if not 1 <= seconds <= 100 * 3600:
        raise ValueError("Use between 1 second and 100 hours.")
    return seconds


MORE = (("+1 s", 1), ("+5 s", 5), ("+10 s", 10), ("+1 min", 60))


class Timer:
    """Kept as a finishing time on the computer's clock, so a busy or sleeping app can't make it run slow."""

    def __init__(self, name, seconds, now=time.time):
        self.name, self.seconds, self.now = name, seconds, now
        self.end, self.held, self.rang = now() + seconds, None, False

    def left(self):
        return self.held if self.held is not None else self.end - self.now()

    @property
    def running(self):
        return self.held is None and not self.rang

    def toggle(self):
        if self.rang:
            return
        if self.held is None:
            self.held = max(0.0, self.end - self.now())
        else:
            self.end, self.held = self.now() + self.held, None

    def add(self, seconds):
        """More time, whether it is running, paused or already done."""
        if self.rang:
            self.seconds = seconds
            self.restart()
            return
        self.seconds += seconds
        if self.held is not None:
            self.held += seconds
        else:
            self.end += seconds

    def restart(self, seconds=None):
        self.end, self.held, self.rang = self.now() + (seconds or self.seconds), None, False


class Stopwatch:
    def __init__(self, now=time.time):
        self.now, self.before, self.since, self.laps = now, 0.0, None, []

    def elapsed(self):
        return self.before + (self.now() - self.since if self.since is not None else 0)

    def toggle(self):
        if self.since is None:
            self.since = self.now()
        else:
            self.before, self.since = self.elapsed(), None

    def lap(self):
        if self.since is not None:
            self.laps.append(self.elapsed())

    def reset(self):
        self.before, self.since, self.laps = 0.0, None, []


class TimerBoard:
    """All the timers, one clock tick for them, and the alert when one finishes."""

    def __init__(self, root, now=time.time, alarm=None):
        self.root, self.now = root, now
        self.alarm, self.silent = alarm or Alarm(), False
        root.bind("<Destroy>", lambda e: self.alarm.stop() if e.widget is root else None, add="+")
        self.timers, self.watch = [], Stopwatch(now)
        self.watchers = []  # called on every tick and change
        self.job, self.rings, self.banners, self.title = None, 0, {}, None

    def add(self, name, seconds):
        timer = Timer(name.strip() or f"Timer {len(self.timers) + 1}", seconds, self.now)
        self.timers.append(timer)
        self.wake()
        return timer

    def remove(self, timer):
        if timer in self.timers:
            self.timers.remove(timer)
        self.dismiss(timer)

    def busy(self):
        return [t for t in self.timers if t.running]

    def next_up(self):
        return min(self.busy(), key=Timer.left, default=None)

    def wake(self):
        """Call after any change; the clock only runs while something needs it."""
        if self.job is None:
            self.tick()
        else:
            self.tell()

    def tell(self):
        for watcher in list(self.watchers):
            watcher()

    def tick(self):
        self.job = None
        for timer in self.timers:
            if timer.running and timer.left() <= 0:
                timer.rang = True
                self.alert(timer)
        if self.rings:
            self.rings -= 1
            self.alarm.keep_going()
            if self.silent and self.rings % 5 == 0:  # no player: the system bell, about once a second
                self.root.bell()
            if not self.rings:
                self.alarm.stop()
        self.tell()
        if self.busy() or self.rings or self.watch.since is not None:
            self.job = self.root.after(200, self.tick)

    def alert(self, timer):
        self.rings = 60 * 5  # a minute, or until it is dismissed
        self.silent = not self.alarm.start()
        if self.title is None:
            self.title = self.root.title()
        self.root.title(f"⏰ {timer.name} is done")
        banner = tk.Frame(self.root, bg=WHITE, highlightthickness=2, highlightbackground=PURPLE, highlightcolor=PURPLE,
                          padx=16, pady=10)
        tk.Label(banner, text="⏰", bg=WHITE, fg=PURPLE, font=font(18)).pack(side=tk.LEFT, padx=(0, 10))
        words = tk.Frame(banner, bg=WHITE)
        words.pack(side=tk.LEFT, padx=(0, 20))
        tk.Label(words, text=timer.name, bg=WHITE, fg=INK, font=font(13, "bold"), anchor="w").pack(fill=tk.X)
        tk.Label(words, text=f"{clock(timer.seconds)} is up (finished at {time.strftime('%H:%M:%S', time.localtime(timer.end))})",
                 bg=WHITE, fg=MUTED, font=UI_FONT, anchor="w").pack(fill=tk.X)
        for text, seconds in (("+1 min", 60), ("+5 min", 300)):
            ttk.Button(banner, text=text, width=-5, command=lambda s=seconds: self.more(timer, s), takefocus=False).pack(
                side=tk.LEFT, padx=2)
        ttk.Button(banner, text="Dismiss", style="Primary.TButton", takefocus=False,
                   command=lambda: (self.dismiss(timer), self.wake())).pack(side=tk.LEFT, padx=4)
        self.banners[timer] = banner
        self.stack()

    def stack(self):
        for i, banner in enumerate(self.banners.values()):
            banner.place(relx=0.5, y=56 + 74 * i, anchor="n")
            banner.lift()

    def more(self, timer, seconds):
        self.dismiss(timer)
        if timer in self.timers:
            timer.add(seconds)
        self.wake()

    def dismiss(self, timer):
        banner = self.banners.pop(timer, None)
        if banner is not None:
            banner.destroy()
        self.stack()
        if not self.banners:
            if self.rings:
                self.alarm.stop()
            self.rings = 0
            if self.title is not None:
                self.root.title(self.title)
                self.title = None
        self.tell()


class TimerView(Page):
    """The Timer tab. It only shows and edits the board it is given."""

    def __init__(self, parent, board):
        super().__init__(parent)
        self.board, self.cards = board, {}
        body = self.body
        new = tk.Frame(body, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=10)
        new.pack(fill=tk.X)
        look = dict(font=UI_FONT, relief=tk.FLAT, bd=4, bg=WHITE, fg=INK, highlightthickness=1,
                    highlightbackground=EDGE, highlightcolor=PURPLE)
        for column, text in enumerate(("Name", "Time")):
            tk.Label(new, text=text, bg=CARD, fg=MUTED, font=font(9), anchor="w").grid(row=0, column=column, sticky="w")
        self.name = tk.Entry(new, width=18, **look)
        self.name.grid(row=1, column=0, sticky="ew", padx=(0, 8))
        self.time = tk.Entry(new, width=9, **look)
        self.time.insert(0, "5:00")
        self.time.grid(row=1, column=1, padx=(0, 8))
        new.columnconfigure(0, weight=1)
        ttk.Button(new, text="Start", style="Primary.TButton", command=self.start).grid(row=1, column=2)
        for box in (self.name, self.time):
            box.bind("<Return>", lambda _e: self.start())
        for row, words, buttons in (
                (2, "Set", [(t, lambda t=t: self.fill(t)) for t in ("1:00", "5:00", "10:00", "15:00", "30:00", "60:00")]),
                (3, "Add", [(t, lambda s=s: self.add_time(s)) for t, s in MORE] + [("Clear", lambda: self.fill("0:00"))])):
            line = tk.Frame(new, bg=CARD)
            line.grid(row=row, column=0, columnspan=3, sticky="ew", pady=(8 if row == 2 else 4, 0))
            line.columnconfigure(1, weight=1)
            tk.Label(line, text=words, bg=CARD, fg=MUTED, font=font(9), width=4, anchor="w").grid(row=0, column=0, sticky="nw", pady=(3, 0))
            flow = Flow(line, CARD)
            flow.grid(row=0, column=1, sticky="ew")
            for text, command in buttons:
                ttk.Button(flow, text=text, style="Small.TButton", width=-4, takefocus=False, command=command)
            flow.arrange()
        self.note = tk.Label(body, bg=WHITE, fg=MUTED, font=font(9), anchor="w", justify=tk.LEFT,
                             text="A plain number is minutes. Timers keep going when this panel is closed, but not when the app is.")
        self.note.pack(fill=tk.X, pady=(6, 2))
        sound = Flow(body, WHITE, gap=6)
        sound.pack(fill=tk.X, pady=(0, 4))
        ttk.Button(sound, text="Test sound", style="Small.TButton", command=self.test_sound, takefocus=False)
        sound.arrange()
        self.note.bind("<Configure>", lambda e: self.note.config(wraplength=max(200, e.width - 8)))

        self.list = tk.Frame(body, bg=WHITE)
        self.list.pack(fill=tk.X)
        watch = tk.Frame(body, bg=WHITE)
        watch.pack(fill=tk.X)
        hairline(watch).pack(fill=tk.X, pady=(8, 8))
        tk.Label(watch, text="Stopwatch", bg=WHITE, fg=MUTED, font=font(9), anchor="w").pack(fill=tk.X)
        row = tk.Frame(watch, bg=WHITE)
        row.pack(fill=tk.X)
        self.elapsed = tk.Label(row, bg=WHITE, fg=INK, font=font(18, "bold"), width=8, anchor="w")
        self.elapsed.pack(side=tk.LEFT, padx=(0, 8))
        tools = Flow(row, WHITE)
        tools.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.go = ttk.Button(tools, text="Start", width=-5, takefocus=False,
                             command=lambda: (board.watch.toggle(), board.wake()))
        ttk.Button(tools, text="Lap", width=-4, takefocus=False, command=lambda: (board.watch.lap(), board.wake()))
        ttk.Button(tools, text="Reset", width=-5, takefocus=False, command=lambda: (board.watch.reset(), board.wake()))
        tools.arrange()
        self.laps = tk.Label(watch, bg=WHITE, fg=INK, font=font(9), justify=tk.LEFT, anchor="w")
        self.laps.pack(fill=tk.X, pady=(4, 0))

        board.watchers.append(self.refresh)
        self.bind("<Destroy>", self.gone, add="+")
        self.refresh()

    def gone(self, e):
        if e.widget is self and self.refresh in self.board.watchers:
            self.board.watchers.remove(self.refresh)

    def fill(self, text):
        self.time.delete(0, tk.END)
        self.time.insert(0, text)

    def add_time(self, seconds):
        """Add to what is typed. An empty or unreadable time counts as zero."""
        try:
            now = read_duration(self.time.get())
        except ValueError:
            now = 0
        self.fill(clock(min(100 * 3600, now + seconds)))

    def test_sound(self):
        if self.board.rings:
            return  # the real alarm is already sounding
        if self.board.alarm.start(loop=False):
            self.note.config(text="Playing now. Heard nothing? Turn up the volume, and check the app isn't muted in your "
                                  "computer's volume mixer.", fg=MUTED)
        else:
            self.bell()
            self.note.config(text="No sound player was found, so the alarm will use the system beep.", fg=ERROR)

    def start(self):
        try:
            seconds = read_duration(self.time.get())
        except ValueError as exc:
            self.note.config(text=str(exc), fg=ERROR)
            return
        self.note.config(text=f"Started. It finishes at {time.strftime('%H:%M', time.localtime(time.time() + seconds))}.", fg=MUTED)
        self.board.add(self.name.get(), seconds)
        self.name.delete(0, tk.END)

    def card(self, timer):
        frame = tk.Frame(self.list, bg=CARD, highlightthickness=1, highlightbackground=EDGE, padx=12, pady=6)
        frame.pack(fill=tk.X, pady=3)
        words = tk.Frame(frame, bg=CARD)  # the name gets its own line, so a narrow panel never hides it
        words.pack(fill=tk.X)
        tools = Flow(frame, CARD)
        tools.pack(fill=tk.X, pady=(2, 8))
        name = tk.Label(words, text=timer.name, bg=CARD, fg=INK, font=font(11, "bold"), anchor="w")
        left = tk.Label(words, bg=CARD, fg=PURPLE, font=font(18, "bold"), anchor="e")
        for text, seconds in MORE:
            ttk.Button(tools, text=text, width=-4, style="Small.TButton", takefocus=False,
                       command=lambda s=seconds: self.board.more(timer, s))
        pause = ttk.Button(tools, text="Resume", width=-7, style="Small.TButton", takefocus=False,  # the longer of its two words
                           command=lambda: (timer.toggle(), self.board.wake()))
        ttk.Button(tools, text="Restart", width=-7, style="Small.TButton", takefocus=False,
                   command=lambda: (self.board.dismiss(timer), timer.restart(), self.board.wake()))
        ttk.Button(tools, text="✕", width=-2, style="Small.TButton", takefocus=False,
                   command=lambda: (self.board.remove(timer), self.board.wake()))
        tools.arrange()
        left.pack(side=tk.RIGHT, padx=8)
        name.pack(side=tk.LEFT, fill=tk.X, expand=True)
        track = tk.Frame(frame, bg=ACTIVE, height=3)
        track.place(relx=0, rely=1.0, relwidth=1, anchor="sw")
        done = tk.Frame(track, bg=PURPLE)
        done.place(x=0, y=0, relwidth=0, relheight=1)
        return frame, left, pause, done

    def refresh(self):
        for timer in [t for t in self.cards if t not in self.board.timers]:
            self.cards.pop(timer)[0].destroy()
            self.list.config(height=1)
        for timer in self.board.timers:
            if timer not in self.cards:
                self.cards[timer] = self.card(timer)
            _frame, left, pause, done = self.cards[timer]
            # rounded up, so it reads 0:00 only once it has rung
            left.config(text="Done" if timer.rang else clock(timer.left() + 0.999), fg=MUTED if timer.held is not None else PURPLE)
            pause.config(text="Resume" if timer.held is not None else "Pause")
            pause.state(["disabled" if timer.rang else "!disabled"])
            done.place_configure(relwidth=1 if timer.rang else max(0, min(1, 1 - timer.left() / max(timer.seconds, timer.left(), 1))))
        watch = self.board.watch
        self.elapsed.config(text=clock(watch.elapsed(), tenths=True))
        self.go.config(text="Start" if watch.since is None else "Stop")
        recent = list(enumerate(watch.laps, 1))[-5:]
        self.laps.config(text="\n".join(
            f"Lap {n}    {clock(at - (watch.laps[n - 2] if n > 1 else 0), True)}    total {clock(at, True)}" for n, at in reversed(recent)))
