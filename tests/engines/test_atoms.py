"""Electron configurations, ionic radii, Slater's rules, hydrogen's lines and the photoelectric effect."""
import pytest

from engines import atoms
from engines.element_data import load_elements, radius_words
from engines.mol_props import _TABLE

ELEMENTS = {el["symbol"]: el for el in load_elements()}


# ---------- configurations ----------
@pytest.mark.parametrize("symbol, charge, short, unpaired", [
    ("Cr", 0, "[Ar] 3d5 4s1", 6), ("Cu", 0, "[Ar] 3d10 4s1", 1), ("Fe", 0, "[Ar] 3d6 4s2", 4), ("Fe", 2, "[Ar] 3d6", 4),
    ("Fe", 3, "[Ar] 3d5", 5), ("Zn", 2, "[Ar] 3d10", 0), ("Pd", 0, "[Kr] 4d10", 0), ("O", 0, "[He] 2s2 2p4", 2),
    ("O", -2, "[Ne]", 0), ("Na", 1, "[Ne]", 0), ("Ne", 0, "[He] 2s2 2p6", 0), ("Pb", 2, "[Xe] 4f14 5d10 6s2", 0),
    ("Pr", 3, "[Xe] 4f2", 2), ("H", 0, "1s1", 1), ("H", 1, "no electrons", 0),
    ("Co", 1, "[Ar] 3d8", 2), ("V", 1, "[Ar] 3d4", 4)])  # the last two aren't what the simple rule gives
def test_configurations(symbol, charge, short, unpaired):
    found = atoms.electrons(symbol, charge)
    assert (found.short, found.unpaired) == (short, unpaired)
    assert found.magnetism == ("paramagnetic" if unpaired else "diamagnetic")


def test_every_atom_and_ion_has_the_right_number_of_electrons():
    for z in range(1, 119):
        symbol = _TABLE.GetElementSymbol(z)
        low, high = atoms.charge_limits(z)
        assert low <= 0 < high or z == 118 or atoms._core(z) == 0
        for charge in range(low, high + 1):
            found = atoms.electrons(symbol, charge)
            assert sum(found.config.values()) == z - charge, (symbol, charge)
            assert all(0 < n <= atoms.capacity(s) for s, n in found.config.items())
            for subshell, n in found.config.items():
                boxes = atoms.boxes(subshell, n)
                assert "".join(boxes).count("↑") + "".join(boxes).count("↓") == n
                assert sum(len(b) == 1 for b in boxes) == atoms.unpaired_in(subshell, n)


def test_exceptions_are_explained():
    assert "3d⁴ 4s²" in atoms.electrons("Cr").notes[0]
    assert "4s is emptied before 3d" in atoms.electrons("Fe", 2).notes[0]
    assert atoms.electrons("Co", 1).notes[0].startswith("Measured") and "3d⁷ 4s¹" in atoms.electrons("Co", 1).notes[0]
    assert not atoms.electrons("Fe").notes
    with pytest.raises(ValueError, match="charges from"):
        atoms.electrons("Na", 2)
    with pytest.raises(ValueError, match="Unknown element"):
        atoms.electrons("Xx")


@pytest.mark.parametrize("symbol, charge, valence", [("C", 0, 4), ("Cl", 0, 7), ("Cl", -1, 8), ("Zn", 0, 2), ("Ga", 0, 3), ("Fe", 0, 8),
                                                     ("Br", 0, 7), ("Tl", 0, 3), ("Na", 1, 0), ("He", 0, 2)])
def test_valence(symbol, charge, valence):
    assert atoms.electrons(symbol, charge).valence == valence


def test_last_electron():
    assert atoms.last_electron(atoms.electrons("N"))[:3] == ((2, 1), 1, 1)
    assert atoms.last_electron(atoms.electrons("O"))[:3] == ((2, 1), -1, -1)
    assert atoms.last_electron(atoms.electrons("Fe"))[:3] == ((3, 2), -2, -1)
    assert atoms.last_electron(atoms.electrons("Na"))[:3] == ((3, 0), 0, 1)
    with pytest.raises(ValueError):
        atoms.last_electron(atoms.electrons("H", 1))


@pytest.mark.parametrize("symbol, subshell, zeff", [("Fe", (4, 0), 3.75), ("Fe", (3, 2), 6.25), ("N", (2, 1), 3.90), ("Na", (3, 0), 2.20),
                                                    ("He", (1, 0), 1.70), ("Zn", (4, 0), 4.35)])
def test_slater(symbol, subshell, zeff):
    assert atoms.slater(atoms.electrons(symbol), subshell)[0] == pytest.approx(zeff)


def test_shells_agree_with_the_table():
    for symbol, el in ELEMENTS.items():
        assert atoms.shells(atoms.electrons(symbol)) == el["shells"], symbol
    assert atoms.shells(atoms.electrons("Na", 1)) == [2, 8] and atoms.shells(atoms.electrons("H", 1)) == []


def test_outer_zeff_rises_across_a_period():
    values = [atoms.outer_zeff(s) for s in "Li Be B C N O F Ne".split()]
    assert values == pytest.approx([1.30, 1.95, 2.60, 3.25, 3.90, 4.55, 5.20, 5.85])
    assert all(atoms.outer_zeff(s) >= 1 for s in ELEMENTS)


# ---------- periodic table data ----------
def test_ionic_radii():
    size = {s: ELEMENTS[s]["ionic"] for s in ("O", "F", "Na", "Mg")}
    assert size == {"O": 140, "F": 133, "Na": 102, "Mg": 72}  # Shannon, six neighbours: O²⁻ > F⁻ > Na⁺ > Mg²⁺
    assert [ELEMENTS[s]["ionic_charge"] for s in size] == [-2, -1, 1, 2]
    assert ELEMENTS["He"]["ionic"] is None and ELEMENTS["H"]["ionic"] is None
    iron = [r for r in ELEMENTS["Fe"]["radii"] if r[:3] == [2, "VI", "HS"]]
    assert iron[0][3] == 78 and radius_words(iron[0]) == "6 neighbours, high spin"
    assert all(radius_words(r) and r[3] > 0 for el in ELEMENTS.values() for r in el["radii"])


def test_second_ionization_energy():
    assert ELEMENTS["Na"]["ie2"] == pytest.approx(47.29, abs=0.01)
    assert ELEMENTS["Mg"]["ie2"] == pytest.approx(15.04, abs=0.01)
    assert ELEMENTS["H"]["ie2"] is None and ELEMENTS["Og"]["ie2"] is None
    assert ELEMENTS["W"]["ie2_estimate"] and not ELEMENTS["Na"]["ie2_estimate"]
    assert all(el["ie2"] > el["ie"] for el in ELEMENTS.values() if el["ie2"] and el["ie"])


# ---------- hydrogen ----------
def test_hydrogen_red_line():
    line = atoms.hydrogen_line(3, 2)
    assert line.nm == pytest.approx(656.47, abs=0.01) and line.region == "red" and not line.absorbed
    assert line.energy == pytest.approx(1.889, abs=0.001) and line.series == "Balmer"
    back = atoms.hydrogen_line(2, 3)
    assert back.absorbed and back.nm == line.nm
    assert atoms.hydrogen_line(2, 1).nm == pytest.approx(121.57, abs=0.01)
    assert atoms.hydrogen_line(2, 1).region == "ultraviolet" and atoms.hydrogen_line(4, 3).region == "infrared"


@pytest.mark.parametrize("levels", [(2, 2), (0, 1), (1.5, 2), (3, -1), (float("nan"), 1), (1, 1000)])
def test_hydrogen_bad_levels(levels):
    with pytest.raises(ValueError):
        atoms.hydrogen_line(*levels)


def test_every_visible_wavelength_has_a_colour():
    for nm in range(380, 751):
        assert atoms.light_region(nm) in {c[2] for c in atoms.COLOURS} and atoms.light_rgb(nm).startswith("#")
    assert atoms.light_region(379.9) == "ultraviolet" and atoms.light_region(750.1) == "infrared"


# ---------- photoelectric effect ----------
def test_photoelectric_sodium():
    found = atoms.photoelectric(atoms.WORK_FUNCTIONS["Na"], wavelength=400e-9)
    assert atoms.WORK_FUNCTIONS["Na"] == 2.28 and found.kinetic == pytest.approx(0.82, abs=0.005)
    assert found.threshold_hz == pytest.approx(5.513e14, rel=1e-3)
    assert "Stopping voltage = 0.82 V" in found.answer
    same = atoms.photoelectric_from(atoms.C_LIGHT / 400e-9, "Hz", 2.28)
    assert same.kinetic == pytest.approx(found.kinetic)


def test_photoelectric_below_the_threshold():
    found = atoms.photoelectric(5.1, wavelength=400e-9)
    assert found.kinetic is None and found.answer.startswith("No electrons")
    for bad in (dict(work_ev=0, wavelength=1e-7), dict(work_ev=2, wavelength=-1), dict(work_ev=2), dict(work_ev=2, wavelength=1, frequency=1)):
        with pytest.raises(ValueError):
            atoms.photoelectric(**bad)
