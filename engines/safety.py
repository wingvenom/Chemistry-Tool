"""Hazard information from PubChem, looked up only when asked for. No tkinter here.

Three outcomes are kept apart on purpose: hazards found, nothing on record, and could not look.
The last two never mean "safe", and the panel says so.
"""
from __future__ import annotations

import datetime
import json
import re
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field

BASE = "https://pubchem.ncbi.nlm.nih.gov/rest"
CAMEO_SEARCH = "https://cameochemicals.noaa.gov/search/simple"
CAMEO_REACTIVITY = "https://cameochemicals.noaa.gov/reactivity"
NIOSH = "https://www.cdc.gov/niosh/npg/"
NO_DATA = "No data found. This does not mean it's safe."


class Offline(Exception):
    """The lookup could not be made, which says nothing about the chemical."""


class NotFound(Exception):
    """PubChem doesn't know this name, number or structure."""


@dataclass
class Hazards:
    title: str
    cid: int
    cas: str = ""
    signal: str = ""
    pictograms: list[str] = field(default_factory=list)
    statements: list[tuple[str, int]] = field(default_factory=list)  # (text, how many sources list it)
    precautions: str = ""
    sources: list[str] = field(default_factory=list)
    fetched: str = ""

    @property
    def found(self) -> bool:
        return bool(self.statements or self.pictograms or self.signal)

    @property
    def url(self) -> str:
        return f"https://pubchem.ncbi.nlm.nih.gov/compound/{self.cid}#section=Safety-and-Hazards"


def valid_cas(text: str) -> bool:
    """Checks the shape and the check digit, so a mistyped number is caught before it is looked up."""
    if not re.fullmatch(r"\d{2,7}-\d\d-\d", text):
        return False
    digits = text.replace("-", "")
    return sum(i * int(d) for i, d in enumerate(reversed(digits[:-1]), 1)) % 10 == int(digits[-1])


def _get(url: str, data: bytes | None = None) -> dict:
    request = urllib.request.Request(url, data=data, headers={"User-Agent": "Chemistry-Tool"})
    try:
        with urllib.request.urlopen(request, timeout=20) as reply:
            return json.load(reply)
    except urllib.error.HTTPError as exc:
        if exc.code in (400, 404):
            raise NotFound from None
        raise Offline(f"PubChem answered with an error ({exc.code}). Try again in a minute.") from None
    except Exception:
        raise Offline("Couldn't reach PubChem. Check your internet connection.") from None


def find_cid(query: str, smiles: bool = False) -> int:
    if smiles:
        found = _get(f"{BASE}/pug/compound/smiles/cids/JSON", urllib.parse.urlencode({"smiles": query}).encode())
    else:
        found = _get(f"{BASE}/pug/compound/name/{urllib.parse.quote(query, safe='')}/cids/JSON")
    try:
        cid = int(found["IdentifierList"]["CID"][0])
    except (KeyError, IndexError, TypeError, ValueError):
        raise NotFound from None
    if not cid:  # PubChem answers 0 for a valid structure it has no record of
        raise NotFound
    return cid


def _entries(section: dict):
    """Every Information entry under the GHS Classification heading, however deeply it is nested."""
    if section.get("TOCHeading") == "GHS Classification":
        yield from section.get("Information", [])
    for child in section.get("Section", []):
        yield from _entries(child)


def parse_ghs(data: dict) -> Hazards:
    """Combine every source PubChem lists. Where they differ, the more severe reading is kept."""
    record = data["Record"]
    names = {r.get("ReferenceNumber"): r.get("SourceName", "") for r in record.get("Reference", [])}
    result = Hazards(record.get("RecordTitle", ""), int(record.get("RecordNumber", 0)))
    statements: dict[str, tuple[str, set]] = {}
    signals, used = set(), []
    for entry in _entries(record):
        source = entry.get("ReferenceNumber")
        strings = entry.get("Value", {}).get("StringWithMarkup", [])
        kind, useful = entry.get("Name", ""), False
        for item in strings:
            text = " ".join(item.get("String", "").split())
            if kind == "Pictogram(s)":
                for mark in item.get("Markup", []):
                    if mark.get("Type") == "Icon" and mark.get("Extra"):
                        useful = True
                        if mark["Extra"] not in result.pictograms:
                            result.pictograms.append(mark["Extra"])
            elif kind == "Signal" and text:
                signals.add(text)
                useful = True
            elif kind == "GHS Hazard Statements":
                found = re.match(r"(H\d{3}[A-Za-z]*(?:\+H\d{3}[A-Za-z]*)*)\s*(?:\([^)]*\))?\s*:\s*(.*)", text)
                if found:
                    words = re.sub(r"\s*\[[^\]]*\]\s*$", "", found[2])
                    statements.setdefault(found[1], (f"{found[1]}: {words}", set()))[1].add(source)
                    useful = True
            elif kind == "Precautionary Statement Codes" and text and not result.precautions:
                result.precautions = re.sub(r"\s*\(.*\)\s*$", "", text)
        if useful and names.get(source) and names[source] not in used:
            used.append(names[source])
    result.signal = "Danger" if "Danger" in signals else "Warning" if "Warning" in signals else ""
    result.statements = [(text, len(refs)) for _, (text, refs) in sorted(statements.items())]
    result.sources = used
    return result


def look_up(query: str, smiles: bool = False) -> Hazards:
    """Raises NotFound or Offline. A chemical with no GHS entry comes back with found == False."""
    query = query.strip()
    if not query:
        raise ValueError("Type a name or CAS number.")
    if not smiles and re.fullmatch(r"\d+-\d+-\d+", query) and not valid_cas(query):
        raise ValueError("That CAS number doesn't add up. Check for a mistyped digit.")
    cid = find_cid(query, smiles)
    try:
        result = parse_ghs(_get(f"{BASE}/pug_view/data/compound/{cid}/JSON?heading=GHS%20Classification"))
    except NotFound:  # a known compound without that section
        result = Hazards("", cid)
    except (KeyError, TypeError, AttributeError, ValueError):
        raise Offline("PubChem's answer couldn't be read. Use the link to its page instead.") from None
    result.cid = cid
    if not smiles and valid_cas(query):
        result.cas = query
    else:
        try:
            names = _get(f"{BASE}/pug/compound/cid/{cid}/synonyms/JSON")["InformationList"]["Information"][0]["Synonym"]
            result.cas = next((n for n in names if valid_cas(n)), "")
            result.title = result.title or names[0]
        except (Offline, NotFound, KeyError, IndexError, TypeError):
            pass  # the hazards matter more than the extra number
    result.title = result.title or query
    result.fetched = datetime.date.today().isoformat()
    return result
