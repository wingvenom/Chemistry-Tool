"""The safety lookup, against a saved copy of the shape PubChem answers with. Never goes online."""
import io
import json
import pathlib
import sys
import urllib.error

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import safety  # noqa: E402


def strings(name, *texts, ref=1, marks=()):
    return {"ReferenceNumber": ref, "Name": name,
            "Value": {"StringWithMarkup": [{"String": t, "Markup": list(marks)} for t in texts]}}


def icon(name):
    return {"Start": 0, "Length": 1, "URL": "x", "Type": "Icon", "Extra": name}


ACETONE = {"Record": {"RecordType": "CID", "RecordNumber": 180, "RecordTitle": "Acetone", "Section": [
    {"TOCHeading": "Safety and Hazards", "Section": [{"TOCHeading": "Hazards Identification", "Section": [
        {"TOCHeading": "GHS Classification", "Information": [
            strings("Pictogram(s)", "   ", marks=[icon("Flammable"), icon("Irritant")]),
            strings("Signal", "Warning"),
            strings("GHS Hazard Statements", "H225 (99.9%): Highly Flammable liquid and vapor [Danger Flammable liquids]",
                    "H319: Causes serious eye irritation [Warning Serious eye damage/eye irritation]"),
            strings("Precautionary Statement Codes", "P210, P233, and P501 (click each P-code to see the statement)"),
            strings("Signal", "Danger", ref=2),
            strings("GHS Hazard Statements", "H225: Highly Flammable liquid and vapor [Danger Flammable liquids]",
                    "H300+H310: Fatal if swallowed or in contact with skin [Danger]", "Not Classified", ref=2)]}]}]}],
    "Reference": [{"ReferenceNumber": 1, "SourceName": "ECHA"}, {"ReferenceNumber": 2, "SourceName": "NITE"}]}}


def test_sources_are_combined_and_the_worse_signal_kept():
    found = safety.parse_ghs(ACETONE)
    assert found.signal == "Danger" and found.pictograms == ["Flammable", "Irritant"] and found.sources == ["ECHA", "NITE"]
    assert found.statements == [("H225: Highly Flammable liquid and vapor", 2),
                                ("H300+H310: Fatal if swallowed or in contact with skin", 1),
                                ("H319: Causes serious eye irritation", 1)]
    assert found.precautions == "P210, P233, and P501" and found.found and "/180#" in found.url


def test_cas_check_digit():
    assert all(map(safety.valid_cas, ("67-64-1", "7732-18-5", "50-00-0")))
    assert not any(map(safety.valid_cas, ("67-64-2", "67641", "acetone", "")))


class Web:
    """Stands in for urlopen: {part of the address: reply or HTTP code}."""

    def __init__(self, **replies):
        self.replies, self.asked = replies, []

    def __call__(self, request, timeout):
        self.asked.append(request.full_url)
        for part, reply in self.replies.items():
            if part in request.full_url:
                if isinstance(reply, int):
                    raise urllib.error.HTTPError(request.full_url, reply, "", {}, None)
                if isinstance(reply, Exception):
                    raise reply
                return io.BytesIO(json.dumps(reply).encode())
        raise AssertionError(request.full_url)


CID = {"IdentifierList": {"CID": [180]}}
NAMES = {"InformationList": {"Information": [{"Synonym": ["acetone", "67-64-1"]}]}}


def test_look_up(monkeypatch):
    web = Web(cids=CID, pug_view=ACETONE, synonyms=NAMES)
    monkeypatch.setattr(safety.urllib.request, "urlopen", web)
    found = safety.look_up(" 2-propanone/x ")
    assert found.title == "Acetone" and found.cas == "67-64-1" and found.fetched
    assert "2-propanone%2Fx" in web.asked[0]


def test_nothing_on_record_is_not_the_same_as_offline(monkeypatch):
    monkeypatch.setattr(safety.urllib.request, "urlopen", Web(cids=CID, pug_view=404, synonyms=NAMES))
    found = safety.look_up("acetone")
    assert not found.found and found.title == "acetone"
    monkeypatch.setattr(safety.urllib.request, "urlopen", Web(cids=404))
    with pytest.raises(safety.NotFound):
        safety.look_up("nonsense")
    monkeypatch.setattr(safety.urllib.request, "urlopen", Web(cids={"IdentifierList": {"CID": [0]}}))
    with pytest.raises(safety.NotFound):
        safety.look_up("CCCC", smiles=True)
    for trouble in (Web(cids=OSError("down")), Web(cids=503), Web(cids=CID, pug_view=500), Web(cids=CID, pug_view={"odd": 1})):
        monkeypatch.setattr(safety.urllib.request, "urlopen", trouble)
        with pytest.raises(safety.Offline):
            safety.look_up("acetone")


def test_a_mistyped_cas_is_never_sent(monkeypatch):
    web = Web()
    monkeypatch.setattr(safety.urllib.request, "urlopen", web)
    for bad in ("67-64-2", "", "  "):
        with pytest.raises(ValueError):
            safety.look_up(bad)
    assert not web.asked
    assert "does not mean it's safe" in safety.NO_DATA
