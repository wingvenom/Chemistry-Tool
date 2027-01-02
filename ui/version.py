"""Version details shown in the disclaimer. Bump APP_VERSION with each release."""
import sys

APP_VERSION = "2.4.0"
REPO_URL = "https://github.com/wingvenom/Chemistry-Tool"


def build_mode():
    """"base" is the only feature set so far; there are no optional ML extras."""
    return "base (packaged)" if getattr(sys, "frozen", False) else "base (from source)"
