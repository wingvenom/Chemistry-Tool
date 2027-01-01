"""Acid-base questions from UW CHEM 237 and 239 keys (Autumn 2023, Spring 2024)."""
import pathlib
import sys

import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from engines import acid_base_engine as ab  # noqa: E402
from test_acid_base_engine import one, drawing  # noqa: E402

acid = lambda s: one(s).most_acidic.pka
base = lambda s: one(s).most_basic.pka


def test_237_exam2_q18_most_and_least_acidic_and_more_basic():
    w, x, y, z = "CCCCN", "CC(Br)CO", "CCC(=O)O", "OCCC(C)C"
    assert acid(y) < min(acid(x), acid(z)) and acid(w) > max(acid(x), acid(z))
    assert base(z) > base(x)


def test_237_exam2_q12_morpholinium_is_more_acidic_than_quinuclidinium():
    assert acid("C1COCC[NH2+]1") < acid("C1C[NH+]2CCC1CC2")


def test_237_exam2_q13_tertiary_cation_is_more_stable_than_secondary():
    assert acid("CC[C@H]1CCCC[CH+]1") < acid("C[C+](C)C1CCCCC1")  # stabler = weaker acid


def test_239_exam1_q8b_nitroacetic_acetic_propanoic():
    assert acid("O=[N+]([O-])CC(=O)O") < acid("CC(=O)O") < acid("CCC(=O)O")


def test_239_final_q12a_lysine_side_chain_amine_is_more_basic():
    molecule = one("NCCCCC(N)C(=O)O")
    best = molecule.most_basic
    assert best.atom == 0
    assert len([s for s in molecule.sites if s.kind == "base" and s.pka == best.pka]) == 1


@pytest.mark.parametrize("pair, exponent", [
    ("CC(=O)O.CC(C)(C)[O-]", 12.24), ("O.N", -6.5), ("[OH3+].N", 10.9)])
def test_237_worksheet5_q1_keq(pair, exponent):
    acid_molecule, base_molecule = ab.analyze(*drawing(pair))
    assert ab.predict(acid_molecule, base_molecule).delta == pytest.approx(exponent, abs=0.3)


def test_237_worksheet5_q2_carboxylate_form_dominates():
    sites = one("OC(=O)C1CNCC1").sites
    pka = {s.group: s.pka for s in sites if s.kind == "acid"}
    assert min(pka, key=pka.get) == "carboxylic acid"


@pytest.mark.parametrize("stronger, weaker", [
    ("COCC(C)(O)COC", "CC(C)(O)COC"),
    ("CC(C(F)(F)F)C(C(Cl)(Cl)Cl)C[NH3+]", "CC(C(F)(F)F)CC[NH3+]"),
    ("OCc1ccccc1", "OCC1CCCCC1")])
def test_238_midterm2_q2a_more_acidic(stronger, weaker):
    assert acid(stronger) < acid(weaker)


def test_238_final_q2a_strongest_and_weakest_acid():
    values = {name: acid(s) for name, s in {
        "nitro": "OC1CCCCC1[N+](=O)[O-]", "cyano enol": "OC1=C(C#N)CCCC1",
        "CF3 enol": "OC1=C(C(F)(F)F)CCCC1", "CF3 allylic": "OC1CCCC=C1C(F)(F)F",
        "CF3 saturated": "OC1CCCCC1C(F)(F)F"}.items()}
    assert min(values, key=values.get) == "cyano enol"
    assert max(values, key=values.get) == "CF3 saturated", values


def test_238_final_q2c_carbocations():
    """Methoxy cation least acidic, chloro cation most."""
    assert acid("Cl[C+]1CCCCC1") < acid("C[C+]1CCCCC1") < acid("CO[C+]1CCCCC1")
