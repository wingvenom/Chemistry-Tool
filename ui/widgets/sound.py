"""The timer alarm: two-tone beeps played through the speakers, not the system "ding" (often silent)."""
import array
import math
import shutil
import subprocess
import sys
import tempfile
import wave
from pathlib import Path

RATE = 22050


def write_alarm(path):
    """Two seconds: four quick beeps, then a rest, so it can be looped."""
    samples = array.array("h")
    for start in range(4):
        for tone, seconds in ((880 if start % 2 == 0 else 1175, 0.16), (0, 0.09)):
            count = int(RATE * seconds)
            for i in range(count):
                edge = min(1, i / 200, (count - i) / 200)  # soft edges, so it doesn't click
                samples.append(int(24000 * edge * math.sin(math.tau * tone * i / RATE)))
    samples.extend([0] * (2 * RATE - len(samples)))
    if sys.byteorder == "big":
        samples.byteswap()
    with wave.open(str(path), "wb") as out:
        out.setnchannels(1)
        out.setsampwidth(2)
        out.setframerate(RATE)
        out.writeframes(samples.tobytes())


class Alarm:
    """start() loops until stop(). Both are safe to call at any time and never raise."""

    def __init__(self):
        self.path, self.player, self.playing = None, None, False

    def file(self):
        if self.path is None or not Path(self.path).exists():
            path = Path(tempfile.gettempdir()) / "chemistry_tool_alarm.wav"
            write_alarm(path)
            self.path = str(path)
        return self.path

    def start(self, loop=True):
        """True if a player was started. False means the caller should fall back to the system bell."""
        self.stop()
        try:
            path = self.file()
            if sys.platform == "win32":
                import winsound
                flags = winsound.SND_FILENAME | winsound.SND_ASYNC | winsound.SND_NODEFAULT
                winsound.PlaySound(path, flags | (winsound.SND_LOOP if loop else 0))
            else:
                name = next((n for n in ("afplay", "paplay", "aplay") if shutil.which(n)), None)
                if name is None:
                    return False
                self.player = subprocess.Popen([name, path], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            self.playing = loop
            return True
        except Exception:  # no sound device, a blocked temp folder...
            self.playing = False
            return False

    def keep_going(self):
        """Players outside Windows can't loop, so start the sound again once it has finished."""
        if self.playing and self.player is not None and self.player.poll() is not None:
            self.start()

    def stop(self):
        self.playing = False
        try:
            if sys.platform == "win32":
                import winsound
                winsound.PlaySound(None, 0)
            elif self.player is not None and self.player.poll() is None:
                self.player.terminate()
        except Exception:
            pass
        self.player = None
