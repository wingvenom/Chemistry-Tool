"""Constants, unit tables and small helpers that every calculator module shares.

Nothing here imports another calculator module, so anything in engines/ can import it.
"""
from __future__ import annotations

import math

from rdkit import Chem

# ---------- constants ----------
R = 0.082057366  # L·atm/(mol·K)
R_J = 8.314462618  # J/(mol·K)
FARADAY = 96485.33212  # C/mol
LOG_SLOPE = math.log(10) * R_J * 298.15 / FARADAY  # 0.05916 V at 25 °C
H = 6.62607015e-34  # Planck constant, J·s
C_LIGHT = 299792458.0  # m/s

# ---------- units ----------
# unit -> (scale, offset) into the base unit, which is listed first
CONC = {"M": (1, 0), "mM": (1e-3, 0)}
VOL = {"L": (1, 0), "mL": (1e-3, 0)}
MASS = {"kg": (1, 0), "g": (1e-3, 0)}
TEMP = {"K": (1, 0), "°C": (1, 273.15)}
PRES = {"atm": (1, 0), "kPa": (1 / 101.325, 0), "mmHg": (1 / 760, 0), "bar": (1 / 1.01325, 0)}
ENERGY = {"kJ/mol": (1, 0), "J/mol": (1e-3, 0)}
ENTROPY = {"J/(mol·K)": (1, 0), "kJ/(mol·K)": (1000, 0)}
TIME = {"s": (1, 0), "min": (60, 0), "h": (3600, 0)}
LENGTH = {"nm": (1e-9, 0), "m": (1, 0)}

GRAMS = {"g": (1, 0), "mg": (1e-3, 0), "kg": (1000, 0)}
DENSITY = {"g/L": (1, 0), "g/mL": (1000, 0), "g/cm³": (1000, 0), "kg/m³": (1, 0)}

_TABLE = Chem.GetPeriodicTable()


# ---------- helpers ----------
def _positive(**values: float) -> None:
    for name, value in values.items():
        if not (math.isfinite(value) and value > 0):
            raise ValueError(f"{name.replace('_', ' ')} must be a positive number.")


def _n(x) -> str:
    return f"{x:.5g}" if isinstance(x, (int, float)) else str(x)


def work_line(kind: str, value) -> tuple:
    """("head", text), ("text", text) or ("eq", tokens). Tokens use "[ top | bottom ]" for fractions."""
    return kind, value.split() if kind == "eq" and isinstance(value, str) else value
