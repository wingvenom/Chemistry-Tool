"""Site detection, most acidic/basic choice, equilibrium direction and fallbacks."""
import pathlib
import sys

import pytest
from rdkit import Chem

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
from engines import acid_base_engine as ab  # noqa: E402


def drawing(smiles):
    """The same atom dicts and bond list the 2D editor keeps."""
    mol = Chem.MolFromSmiles(smiles)
    Chem.Kekulize(mol, clearAromaticFlags=True)
    atoms = [{"x": 40.0 * i, "y": 0.0, "el": a.GetSymbol(), "q": a.GetFormalCharge()}
             for i, a in enumerate(mol.GetAtoms())]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), int(b.GetBondTypeAsDouble())]
             for b in mol.GetBonds()]
    return atoms, bonds


def one(smiles):
    molecules = ab.analyze(*drawing(smiles))
    assert len(molecules) == 1 and not molecules[0].error, molecules
    return molecules[0]


@pytest.mark.parametrize("smiles, pka", [
    ("CC(=O)O", 4.8), ("OC(=O)c1ccccc1", 4.2), ("Oc1ccccc1", 10), ("CCO", 16), ("CCS", 10.5),
    ("O", 15.7), ("[NH4+]", 9.25), ("C#CC", 25), ("CC(C)=O", 19.5), ("CS(=O)(=O)O", -2.8),
    ("Cl", -7), ("CC(=O)CC(C)=O", 9.0), ("C", 50), ("c1cc[nH]c1", 17)])
def test_most_acidic_value(smiles, pka):
    assert one(smiles).most_acidic.pka == pka


@pytest.mark.parametrize("smiles, pka", [
    ("CCN", 10.6), ("N", 9.25), ("Nc1ccccc1", 4.6), ("c1ccncc1", 5.2), ("CC(=O)[O-]", 4.8),
    ("[OH-]", 15.7), ("CC[O-]", 16), ("c1c[nH]cn1", 7), ("NC(N)=N", 13.6), ("O", -1.7),
    ("CC(=O)NC", -0.5)])
def test_most_basic_value(smiles, pka):
    assert one(smiles).most_basic.pka == pka


def test_picks_the_right_sites_in_a_polyfunctional_molecule():
    m = one("NCCc1ccc(O)cc1C(=O)O")
    atoms, _ = drawing("NCCc1ccc(O)cc1C(=O)O")
    assert m.most_acidic.group == "aromatic carboxylic acid" and atoms[m.most_acidic.atom]["el"] == "O"
    assert m.most_basic.group == "alkylamine" and atoms[m.most_basic.atom]["el"] == "N"
    text = " ".join(m.flags)
    assert "Polyprotic" in text and "zwitterion" in text.lower()


def test_zwitterion_nitro_and_counterion():
    assert any("Zwitterion" in f for f in one("[NH3+]CC(=O)[O-]").flags)
    assert not any("witterion" in f for f in one("C[N+](=O)[O-]").flags)
    salt = ab.analyze(*drawing("[Na+].CC(=O)[O-]"))
    assert [m.spectator for m in salt] == [True, False]


def test_metal_drawn_with_a_bond_is_read_as_ionic():
    atoms = [{"el": "Na"}, {"el": "O"}]
    spectator, hydroxide = ab.analyze(atoms, [[0, 1, 1]])
    assert spectator.spectator and hydroxide.most_basic.pka == 15.7


def test_equilibrium_directions():
    acid, base = ab.analyze(*drawing("CC(=O)O.[OH-]"))
    eq = ab.predict(acid, base)
    assert eq.side == "products" and eq.delta == pytest.approx(10.9) and eq.log_k == 11
    ethanol, acetate = ab.analyze(*drawing("CCO.CC(=O)[O-]"))
    assert ab.predict(ethanol, acetate).side == "reactants"
    phenol, carbonate = ab.analyze(*drawing("Oc1ccccc1.[O-]C([O-])=O"))
    assert ab.predict(phenol, carbonate).side == "neither"


def test_best_pair_chooses_which_is_the_acid():
    molecules = ab.analyze(*drawing("CCN.CC(=O)O"))
    assert ab.best_pair(molecules) == (1, 0)
    assert ab.best_pair(molecules[:1]) is None


def test_percent_uses_phpka():
    site = one("CC(=O)O").most_acidic
    assert site.percent_changed(4.8) == pytest.approx(50)
    assert one("CCN").most_basic.percent_changed(7.4) > 99


def test_unsupported_and_broken_drawings_do_not_raise():
    assert ab.analyze([], []) == []
    xenon = ab.analyze([{"el": "Xe"}], [])[0]
    assert xenon.most_acidic is None and "No group" in xenon.flags[-1]
    crowded = [{"el": "C"}] + [{"el": "C"} for _ in range(5)]
    assert ab.analyze(crowded, [[0, i, 1] for i in range(1, 6)])[0].error
    assert ab.analyze([{"el": "Qq"}], [])[0].error
    assert ab.analyze([{"el": "C"}], [[0, 7, 1]])[0].error
    assert ab.predict(xenon, xenon) is None


def test_acid_alpha_carbon_is_not_read_as_an_ester():
    assert not any("ester" in s.group for s in one("NCC(=O)O").sites)
    assert one("CCOC(C)=O").most_acidic.group == "C-H beside an ester"


def test_exam_carbocations_rank_by_stabilization():
    """Chloro cation most acidic, methoxy cation least, methyl in between."""
    methoxy, chloro, methyl = (one(x).most_acidic.pka for x in
                               ("CO[C+]1CCCCC1", "Cl[C+]1CCCCC1", "C[C+]1CCCCC1"))
    assert chloro < methyl < methoxy


def test_either_drawing_of_an_oxocarbenium_agrees():
    assert one("CO[C+](C)C").most_acidic.pka == one("C[O+]=C(C)C").most_acidic.pka


def test_carbocation_without_a_neighbouring_h_has_no_acid_site_from_it():
    assert not any(s.group == ab.CATION_CH for s in one("[C+](c1ccccc1)(c1ccccc1)c1ccccc1").sites)
