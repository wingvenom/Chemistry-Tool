"""Molecular properties. Pure Python + RDKit; no GUI imports."""
from __future__ import annotations

import re
from collections import Counter

from rdkit import Chem

_TABLE = Chem.GetPeriodicTable()
SYMBOLS = frozenset(_TABLE.GetElementSymbol(z) for z in range(1, 119))
_TOKEN = re.compile(r"([A-Z][a-z]?)|([(\[])|([)\]])|(\d+)")


def parse_formula(text: str) -> tuple[dict[str, int], int]:
    """Return ({element: count}, charge).

    Handles brackets, hydrates (CuSO4·5H2O), state labels, electrons (e-) and
    charges written as Na+, NH4+ or SO4^2-.
    """
    s = re.sub(r"\((aq|s|l|g)\)$", "", text.strip()).strip()
    if s in ("e-", "e^-"):
        return {}, -1
    charge = 0
    match = re.search(r"(?:\^(\d*))?([+-])$", s)
    if match:
        if match[1] is None and re.fullmatch(r"[A-Z][a-z]?\d+[+-]", s):
            raise ValueError(f"Ambiguous charge in '{text}': write it like Fe^3+ or O2^-.")
        charge = int(match[1] or 1) * (1 if match[2] == "+" else -1)
        s = s[:match.start()]
    total: Counter = Counter()
    for part in re.split(r"[·.*]", s):
        lead = re.match(r"\d*", part)[0]
        body = part[len(lead):]
        if not body:
            raise ValueError(f"Malformed formula: '{text}'")
        stack: list[Counter] = [Counter()]
        closers: list[str] = []
        last: Counter | None = None  # what a following number multiplies
        pos = 0
        while pos < len(body):
            tok = _TOKEN.match(body, pos)
            if not tok:
                raise ValueError(f"Unexpected '{body[pos]}' in formula '{text}'")
            element, opening, closing, number = tok.groups()
            if element:
                if element not in SYMBOLS:
                    raise ValueError(f"Unknown element '{element}' in '{text}'")
                last = Counter({element: 1})
                stack[-1].update(last)
            elif opening:
                stack.append(Counter())
                closers.append(")" if opening == "(" else "]")
                last = None
            elif closing:
                if not closers or closers.pop() != closing:
                    raise ValueError(f"Unbalanced brackets in '{text}'")
                last = stack.pop()
                stack[-1].update(last)
            else:
                if last is None or int(number) == 0:
                    raise ValueError(f"Misplaced number in '{text}'")
                for el, n in last.items():
                    stack[-1][el] += n * (int(number) - 1)
                last = None
            pos = tok.end()
        if closers:
            raise ValueError(f"Unbalanced brackets in '{text}'")
        for el, n in stack[0].items():
            total[el] += n * int(lead or 1)
    return dict(total), charge


def degree_of_unsaturation(formula_or_mol: str | Chem.Mol) -> float:
    """IHD / DoU = (2C + 2 + N - H - X + charge) / 2.

    C and Si count as tetravalent; N, P and B as trivalent; O and S are ignored.
    A formula string is treated as one molecule. A Mol is handled per fragment,
    so salts and mixtures give the sum of their parts. Metals are rejected.
    """
    if isinstance(formula_or_mol, Chem.Mol):
        counts: Counter = Counter()
        charge = 0
        for atom in formula_or_mol.GetAtoms():
            counts[atom.GetSymbol()] += 1
            counts["H"] += atom.GetTotalNumHs()
            charge += atom.GetFormalCharge()
        pieces = len(Chem.GetMolFrags(formula_or_mol))
    else:
        parsed, charge = parse_formula(formula_or_mol)
        counts, pieces = Counter(parsed), 1
    other = set(+counts) - {"C", "Si", "N", "P", "B", "H", "F", "Cl", "Br", "I", "O", "S"}
    if other or not +counts:
        raise ValueError(f"DoU is not defined for: {', '.join(sorted(other)) or 'an empty formula'}")
    value = (2 * (counts["C"] + counts["Si"]) + 2 * pieces
             + counts["N"] + counts["P"] + counts["B"]
             - counts["H"] - sum(counts[x] for x in ("F", "Cl", "Br", "I")) + charge) / 2
    if value < 0:
        raise ValueError("Impossible formula: too many hydrogens or halogens.")
    return value
