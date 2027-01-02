"""Enthalpy, entropy and free energy of a reaction: heats of formation, bond energies and Hess's law.

Pure Python + RDKit; no GUI imports. Sums are exact fractions, so they never pick up rounding noise, and answers are
rounded to the fewest decimal places among the values used. Bad input raises ValueError with a sentence to show.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from decimal import ROUND_HALF_UP, Decimal
from fractions import Fraction
from itertools import combinations

from rdkit import Chem, rdBase

from engines import calc_engine as ce
from engines.mol_props import parse_formula

# ---------- data ----------
SOURCE = ("OpenStax, Chemistry 2e, Appendix G: Standard Thermodynamic Properties for Selected Substances (CC BY 4.0), 25 °C; "
          "a few from the CRC Handbook of Chemistry and Physics, 84th ed. (2004), as listed by LibreTexts, table T1")
# substance, ΔH°f (kJ/mol), ΔG°f (kJ/mol), S° (J/(mol·K)), with the book's own digits; "-" means not listed.
# Every row with all three numbers was tested against ΔG°f = ΔH°f − TΔS°f. These rows of the book miss by more than
# 7 kJ/mol, so they are misprints or mixed sources and were left out: Al2S3, Al2(SO4)3, AlCl3·6H2O, CaCO3, CaSO3·H2O, IF,
# I-(aq), Mn3O4, Hg^2+, HgSO4, H2PO4 (also printed with the wrong charge), H3PO4(l) and KF. CaCO3 and I- are below.
_OPENSTAX = """
Al(s) 0 0 28.3 | Al(g) 324.4 285.7 164.54 | Al^3+(aq) -531 -485 -321.7 | Al2O3(s) -1676 -1582 50.92
AlF3(s) -1510.4 -1425 66.5 | AlCl3(s) -704.2 -628.8 110.67 | Sb(s) 0 0 45.69 | Sb(g) 262.34 222.17 180.16
Sb4O6(s) -1440.55 -1268.17 220.92 | SbCl3(g) -313.8 -301.2 337.80 | SbCl5(g) -394.34 -334.29 401.94
Sb2S3(s) -174.89 -173.64 182.00 | SbCl3(s) -382.17 -323.72 184.10 | SbOCl(s) -374.0 - - | As(s) 0 0 35.1
As(g) 302.5 261.0 174.21 | As4(g) 143.9 92.4 314 | As4O6(s) -1313.94 -1152.52 214.22 | As2O5(s) -924.87 -782.41 105.44
AsCl3(g) -261.50 -248.95 327.06 | As2S3(s) -169.03 -168.62 163.59 | AsH3(g) 66.44 68.93 222.78 | H3AsO4(s) -906.3 - -
Ba(s) 0 0 62.5 | Ba(g) 180 146 170.24 | Ba^2+(aq) -537.6 -560.8 9.6 | BaO(s) -548.0 -520.3 72.1
BaCl2(s) -855.0 -806.7 123.7 | BaSO4(s) -1473.2 -1362.3 132.2 | Be(s) 0 0 9.50 | Be(g) 324.3 286.6 136.27
BeO(s) -609.4 -580.1 13.8 | Bi(s) 0 0 56.74 | Bi(g) 207.1 168.2 187.00 | Bi2O3(s) -573.88 -493.7 151.5
BiCl3(s) -379.07 -315.06 176.98 | Bi2S3(s) -143.1 -140.6 200.4 | B(s) 0 0 5.86 | B(g) 565.0 521.0 153.4
B2O3(s) -1273.5 -1194.3 53.97 | B2H6(g) 36.4 87.6 232.1 | H3BO3(s) -1094.33 -968.92 88.83
BF3(g) -1136.0 -1119.4 254.4 | BCl3(g) -403.8 -388.7 290.1 | B3N3H6(l) -540.99 -392.79 199.58
HBO2(s) -794.25 -723.41 37.66 | Br2(l) 0 0 152.23 | Br2(g) 30.91 3.142 245.5 | Br(g) 111.88 82.429 175.0
Br^-(aq) -120.9 -102.82 80.71 | BrF3(g) -255.60 -229.45 292.42 | HBr(g) -36.3 -53.43 198.7 | Cd(s) 0 0 51.76
Cd(g) 112.01 77.41 167.75 | Cd^2+(aq) -75.90 -77.61 -73.2 | CdO(s) -258.2 -228.4 54.8 | CdCl2(s) -391.5 -343.9 115.3
CdSO4(s) -933.3 -822.7 123.0 | CdS(s) -161.9 -156.5 64.9 | Ca(s) 0 0 41.6 | Ca(g) 178.2 144.3 154.88
Ca^2+(aq) -542.96 -553.04 -55.2 | CaO(s) -634.9 -603.3 38.1 | Ca(OH)2(s) -985.2 -897.5 83.4
CaSO4(s) -1434.5 -1322.0 106.5 | CaSO4·2H2O(s) -2022.63 -1797.45 194.14 | C(s,graphite) 0 0 5.740
C(s,diamond) 1.89 2.90 2.38 | C(g) 716.681 671.2 158.1 | CO(g) -110.52 -137.15 197.7 | CO2(g) -393.51 -394.36 213.8
CO3^2-(aq) -677.1 -527.8 -56.9 | CH4(g) -74.6 -50.5 186.3 | CH3OH(l) -239.2 -166.6 126.8
CH3OH(g) -201.0 -162.3 239.9 | CCl4(l) -128.2 -62.5 214.4 | CCl4(g) -95.7 -58.2 309.7 | CHCl3(l) -134.1 -73.7 201.7
CHCl3(g) -103.14 -70.34 295.71 | CS2(l) 89.70 65.27 151.34 | CS2(g) 116.9 66.8 238.0 | C2H2(g) 227.4 209.2 200.9
C2H4(g) 52.4 68.4 219.3 | C2H6(g) -84.0 -32.0 229.2 | CH3CO2H(l) -484.3 -389.9 159.8
CH3CO2H(g) -434.84 -376.69 282.50 | C2H5OH(l) -277.6 -174.8 160.7 | C2H5OH(g) -234.8 -167.9 281.6
HCO3^-(aq) -691.11 -587.06 95 | C3H8(g) -103.8 -23.4 270.3 | C6H6(g) 82.927 129.66 269.2 | C6H6(l) 49.1 124.50 173.4
CH2Cl2(l) -124.2 -63.2 177.8 | CH2Cl2(g) -95.4 -65.90 270.2 | CH3Cl(g) -81.9 -60.2 234.6
C2H5Cl(l) -136.52 -59.31 190.79 | C2H5Cl(g) -112.17 -60.39 276.00 | C2N2(g) 308.98 297.36 241.90
HCN(l) 108.9 125.0 112.8 | HCN(g) 135.5 124.7 201.8 | Cs^+(aq) -248 -282.0 133 | Cl2(g) 0 0 223.1
Cl(g) 121.3 105.70 165.2 | Cl^-(aq) -167.2 -131.2 56.5 | ClF(g) -54.48 -55.94 217.78 | ClF3(g) -158.99 -118.83 281.50
Cl2O(g) 80.3 97.9 266.2 | Cl2O7(l) 238.1 - - | Cl2O7(g) 272.0 - - | HCl(g) -92.307 -95.299 186.9 | HClO4(l) -40.58 - -
Cr(s) 0 0 23.77 | Cr(g) 396.6 351.8 174.50 | CrO4^2-(aq) -881.2 -727.8 50.21 | Cr2O7^2-(aq) -1490.3 -1301.1 261.9
Cr2O3(s) -1139.7 -1058.1 81.2 | CrO3(s) -589.5 - - | (NH4)2Cr2O7(s) -1806.7 - - | Co(s) 0 0 30.0
Co^2+(aq) -67.4 -51.5 -155 | Co^3+(aq) 92 134 -305.0 | CoO(s) -237.9 -214.2 52.97 | Co3O4(s) -910.02 -794.98 114.22
Co(NO3)2(s) -420.5 - - | Cu(s) 0 0 33.15 | Cu(g) 338.32 298.58 166.38 | Cu^+(aq) 51.9 50.2 -26
Cu^2+(aq) 64.77 65.49 -99.6 | CuO(s) -157.3 -129.7 42.63 | Cu2O(s) -168.6 -146.0 93.14 | CuS(s) -53.1 -53.6 66.5
Cu2S(s) -79.5 -86.2 120.9 | CuSO4(s) -771.36 -662.2 109.2 | Cu(NO3)2(s) -302.9 - - | F2(g) 0 0 202.8
F(g) 79.4 62.3 158.8 | F^-(aq) -332.6 -278.8 -13.8 | F2O(g) 24.7 41.9 247.43 | HF(g) -273.3 -275.4 173.8
H2(g) 0 0 130.7 | H(g) 217.97 203.26 114.7 | H^+(aq) 0 0 0 | OH^-(aq) -230.0 -157.2 -10.75 | H3O^+(aq) -285.8 - 69.91
H2O(l) -285.83 -237.1 70.0 | H2O(g) -241.82 -228.59 188.8 | H2O2(l) -187.78 -120.35 109.6
H2O2(g) -136.3 -105.6 232.7 | HI(g) 26.48 1.70 206.59 | H2S(g) -20.6 -33.4 205.8 | H2Se(g) 29.7 15.9 219.0
I2(s) 0 0 116.14 | I2(g) 62.438 19.3 260.7 | I(g) 106.84 70.2 180.8 | ICl(g) 17.78 -5.44 247.44
IBr(g) 40.84 3.72 258.66 | IF7(g) -943.91 -818.39 346.44 | Fe(s) 0 0 27.3 | Fe(g) 416.3 370.7 180.5
Fe^2+(aq) -89.1 -78.90 -137.7 | Fe^3+(aq) -48.5 -4.7 -315.9 | Fe2O3(s) -824.2 -742.2 87.40
Fe3O4(s) -1118.4 -1015.4 146.4 | Fe(CO)5(l) -774.04 -705.42 338.07 | Fe(CO)5(g) -733.87 -697.26 445.18
FeCl2(s) -341.79 -302.30 117.95 | FeCl3(s) -399.49 -334.00 142.3 | FeO(s) -272.0 -255.2 60.75
Fe(OH)2(s) -569.0 -486.5 88 | Fe(OH)3(s) -823.0 -696.5 106.7 | FeS(s) -100.0 -100.4 60.29 | Fe3C(s) 25.10 20.08 104.60
Pb(s) 0 0 64.81 | Pb(g) 195.2 162 175.4 | Pb^2+(aq) -1.7 -24.43 10.5 | PbO(s,yellow) -217.32 -187.89 68.70
PbO(s,red) -218.99 -188.93 66.5 | Pb(OH)2(s) -515.9 - - | PbS(s) -100.4 -98.7 91.2 | Pb(NO3)2(s) -451.9 - -
PbO2(s) -277.4 -217.3 68.6 | PbCl2(s) -359.4 -314.1 136.0 | Li(s) 0 0 29.1 | Li(g) 159.3 126.6 138.8
Li^+(aq) -278.5 -293.3 13.4 | LiH(s) -90.5 -68.3 20.0 | LiOH(s) -487.5 -441.5 42.8 | LiF(s) -616.0 -587.5 35.7
Li2CO3(s) -1216.04 -1132.19 90.17 | Mg^2+(aq) -466.9 -454.8 -138.1 | Mn(s) 0 0 32.0 | Mn(g) 280.7 238.5 173.7
Mn^2+(aq) -220.8 -228.1 -73.6 | MnO(s) -385.2 -362.9 59.71 | MnO2(s) -520.03 -465.1 53.05
Mn2O3(s) -958.97 -881.15 110.46 | MnO4^-(aq) -541.4 -447.2 191.2 | MnO4^2-(aq) -653.0 -500.7 59 | Hg(l) 0 0 75.9
Hg(g) 61.4 31.8 175.0 | HgO(s,red) -90.83 -58.5 70.29 | HgO(s,yellow) -90.46 -58.43 71.13
HgCl2(s) -224.3 -178.6 146.0 | Hg2Cl2(s) -265.4 -210.7 191.6 | HgS(s,red) -58.16 -50.6 82.4
HgS(s,black) -53.56 -47.70 88.28 | Ni^2+(aq) -64.0 -46.4 -159 | N2(g) 0 0 191.6 | N(g) 472.704 455.5 153.3
NO(g) 90.25 87.6 210.8 | NO2(g) 33.2 51.30 240.1 | N2O(g) 81.6 103.7 220.0 | N2O3(g) 83.72 139.41 312.17
NO3^-(aq) -205.0 -108.7 146.4 | N2O4(g) 11.1 99.8 304.4 | N2O5(g) 11.3 115.1 355.7 | NH3(g) -45.9 -16.5 192.8
NH4^+(aq) -132.5 -79.31 113.4 | N2H4(l) 50.63 149.43 121.21 | N2H4(g) 95.4 159.4 238.5
NH4NO3(s) -365.56 -183.87 151.08 | NH4Cl(s) -314.43 -202.87 94.6 | NH4Br(s) -270.8 -175.2 113.0
NH4I(s) -201.4 -112.5 117.0 | NH4NO2(s) -256.5 - - | HNO3(l) -174.1 -80.7 155.6 | HNO3(g) -133.9 -73.5 266.9
HNO3(aq) -207.4 -110.5 146 | O2(g) 0 0 205.2 | O(g) 249.17 231.7 161.1 | O3(g) 142.7 163.2 238.9 | P4(s) 0 0 164.4
P4(g) 58.91 24.4 280.0 | P(g) 314.64 278.25 163.19 | PH3(g) 5.4 13.5 210.2 | PCl3(g) -287.0 -267.8 311.78
PCl5(g) -374.9 -305.0 364.4 | P4O6(s) -1640.1 - - | P4O10(s) -2984.0 -2697.0 228.86 | PO4^3-(aq) -1277 -1019 -222
HPO3(s) -948.5 - - | HPO4^2-(aq) -1292.1 -1089.3 -33 | H3PO2(s) -604.6 - - | H3PO3(s) -964.4 - -
H3PO4(s) -1279.0 -1119.1 110.50 | H4P2O7(s) -2241.0 - - | POCl3(l) -597.1 -520.8 222.5 | POCl3(g) -558.5 -512.9 325.5
K(s) 0 0 64.7 | K(g) 89.0 60.5 160.3 | K^+(aq) -252.4 -283.3 102.5 | KCl(s) -436.5 -408.5 82.6
Rb^+(aq) -246 -282.2 124 | Si(s) 0 0 18.8 | Si(g) 450.0 405.5 168.0 | SiO2(s) -910.7 -856.3 41.5
SiH4(g) 34.3 56.9 204.6 | H2SiO3(s) -1188.67 -1092.44 133.89 | H4SiO4(s) -1481.14 -1333.02 192.46
SiF4(g) -1615.0 -1572.8 282.8 | SiCl4(l) -687.0 -619.8 239.7 | SiCl4(g) -662.75 -622.58 330.62
SiC(s,beta cubic) -73.22 -70.71 16.61 | SiC(s,alpha hexagonal) -71.55 -69.04 16.48 | Ag(s) 0 0 42.55
Ag(g) 284.9 246.0 172.89 | Ag^+(aq) 105.6 77.11 72.68 | Ag2O(s) -31.05 -11.20 121.3 | AgCl(s) -127.0 -109.8 96.3
Ag2S(s) -32.6 -40.7 144.0 | Na(s) 0 0 51.3 | Na(g) 107.5 77.0 153.7 | Na^+(aq) -240.1 -261.9 59
Na2O(s) -414.2 -375.5 75.1 | NaCl(s) -411.2 -384.1 72.1 | Sr^2+(aq) -545.8 -557.3 -32.6 | S8(s,rhombic) 0 0 256.8
S(g) 278.81 238.25 167.82 | S^2-(aq) 41.8 83.7 22 | SO2(g) -296.83 -300.1 248.2 | SO3(g) -395.72 -371.06 256.76
SO4^2-(aq) -909.3 -744.5 20.1 | S2O3^2-(aq) -648.5 -522.5 67 | HS^-(aq) -17.7 12.6 61.1
H2SO4(l) -813.989 -690.00 156.90 | HSO4^-(aq) -885.75 -752.87 126.9 | H2S2O7(s) -1273.6 - -
SF4(g) -728.43 -684.84 291.12 | SF6(g) -1220.5 -1116.5 291.5 | SCl2(l) -50 - - | SCl2(g) -19.7 - -
S2Cl2(l) -59.4 - - | S2Cl2(g) -19.50 -29.25 319.45 | SOCl2(g) -212.55 -198.32 309.66 | SOCl2(l) -245.6 - -
SO2Cl2(l) -394.1 - - | SO2Cl2(g) -354.80 -310.45 311.83 | Sn(s) 0 0 51.2 | Sn(g) 301.2 266.2 168.5
SnO(s) -285.8 -256.9 56.5 | SnO2(s) -577.6 -515.8 49.0 | SnCl4(l) -511.3 -440.1 258.6 | SnCl4(g) -471.5 -432.2 365.8
Ti(s) 0 0 30.7 | Ti(g) 473.0 428.4 180.3 | TiO2(s) -944.0 -888.8 50.6 | TiCl4(l) -804.2 -737.2 252.4
TiCl4(g) -763.2 -726.3 353.2 | W(s) 0 0 32.6 | W(g) 849.4 807.1 174.0 | WO3(s) -842.9 -764.0 75.9 | Zn(s) 0 0 41.6
Zn(g) 130.73 95.14 160.98 | Zn^2+(aq) -153.9 -147.1 -112.1 | ZnO(s) -350.5 -320.5 43.7 | ZnCl2(s) -415.1 -369.43 111.5
ZnS(s) -206.0 -201.3 57.7 | ZnSO4(s) -982.8 -871.5 110.5 | ZnCO3(s) -812.78 -731.57 82.42
"""
_CRC = """
CaCO3(s,calcite) -1207.6 -1129.1 91.7 | I^-(aq) -55.2 -51.6 111.3 | C6H12O6(s,glucose) -1273.3 -910.4 212.1
CaCl2(s) -795.4 -748.8 108.4 | HCl(aq) -167.2 -131.2 56.5 | Na2CO3(s) -1130.7 -1044.4 135.0 | KClO3(s) -397.7 -296.3 143.1
KNO3(s) -494.6 -394.9 133.1 | AgNO3(s) -124.4 -33.4 140.9 | Mg(s) 0 0 32.7 | MgO(s) -601.6 -569.3 27.0
MgCl2(s) -641.3 -591.8 89.6 | Mg(OH)2(s) -924.5 -833.5 63.2 | Ni(s) 0 0 29.9 | PbSO4(s) -920.0 -813.0 148.5
"""
# one atom's worth of S8 and P4, for equations written with S(s) and P(s)
_PER_ATOM = "S(s,rhombic) 0 0 32.1 | P(s) 0 0 41.1"
# other ways to write a formula in the table
ALIASES = {"CH3COOH": "CH3CO2H", "HC2H3O2": "CH3CO2H", "CH3CH2OH": "C2H5OH", "OF2": "F2O", "CH3CH3": "C2H6", "CH2CH2": "C2H4",
           "CHCH": "C2H2", "CH3CH2CH3": "C3H8"}
NOBLE = ("He", "Ne", "Ar", "Kr", "Xe", "Rn")
MOLECULAR = ("H", "N", "O", "F", "Cl", "Br", "I", "P", "S")  # single atoms of these are not the element's standard state

BOND_SOURCE = "OpenStax, Chemistry 2e, section 7.5, Table 7.2: Bond Energies (CC BY 4.0). Averages over many molecules"
_BONDS = """
H-H 436 C-S 260 F-Cl 255 C-H 415 C-Cl 330 F-Br 235 N-H 390 C-Br 275 Si-Si 230 O-H 464 C-I 240 Si-P 215 H-F 569 N-N 160
Si-S 225 Si-H 395 N=N 418 Si-Cl 359 P-H 320 N≡N 946 Si-Br 290 S-H 340 N-O 200 Si-I 215 H-Cl 432 N-F 270 P-P 215 H-Br 370
N-P 210 P-S 230 H-I 295 N-Cl 200 P-Cl 330 C-C 345 N-Br 245 P-Br 270 C=C 611 O-O 140 P-I 215 C≡C 837 O=O 498 S-S 215
C-N 290 O-F 160 S-Cl 250 C=N 615 O-Si 370 S-Br 215 C≡N 891 O-P 350 Cl-Cl 243 C-O 350 O-Cl 205 Cl-Br 220 C=O 741 O-I 200
Cl-I 210 C≡O 1080 F-F 160 Br-Br 190 C-F 439 F-Si 540 Br-I 180 C-Si 360 F-P 489 I-I 150 C-P 265 F-S 285
"""
# formulas with only one sensible structure
MOLECULES = {
    "H2": "[H][H]", "O2": "O=O", "N2": "N#N", "F2": "FF", "Cl2": "ClCl", "Br2": "BrBr", "I2": "II", "HF": "F", "HCl": "Cl",
    "HBr": "Br", "HI": "I", "H2O": "O", "H2O2": "OO", "H2S": "S", "NH3": "N", "N2H4": "NN", "PH3": "P", "SiH4": "[SiH4]",
    "CO2": "O=C=O", "CO": "[C-]#[O+]", "HCN": "C#N", "CH4": "C", "C2H2": "C#C", "C2H4": "C=C", "C2H6": "CC", "C3H8": "CCC",
    "CH3OH": "CO", "C2H5OH": "CCO", "CH3CH2OH": "CCO", "CH2O": "C=O", "HCHO": "C=O", "CH3COOH": "CC(=O)O", "CH3CO2H": "CC(=O)O",
    "HCOOH": "OC=O", "CH3Cl": "CCl", "CH2Cl2": "ClCCl", "CHCl3": "ClC(Cl)Cl", "CCl4": "ClC(Cl)(Cl)Cl", "CH3Br": "CBr",
    "CH3F": "CF", "CF4": "FC(F)(F)F", "C2H5Cl": "CCCl", "CH3CH2Cl": "CCCl", "CH3CH2Br": "CCBr", "CH2CH2": "C=C", "CH3CH3": "CC",
    "CH3NH2": "CN", "COCl2": "ClC(Cl)=O", "CS2": "S=C=S", "SO2": "O=S=O", "SO3": "O=S(=O)=O", "NF3": "FN(F)F", "NCl3": "ClN(Cl)Cl", "OF2": "FOF", "PCl3": "ClP(Cl)Cl",
    "PCl5": "ClP(Cl)(Cl)(Cl)Cl", "SF6": "FS(F)(F)(F)(F)F", "SiCl4": "Cl[Si](Cl)(Cl)Cl", "ClF": "FCl", "ICl": "ClI"}
ODD_ELECTRON = ("NO", "NO2", "ClO2", "OH", "CH3", "CN")

BONDS = dict(zip(_BONDS.split()[::2], _BONDS.split()[1::2]))

QUANTITIES = {"ΔH°": ("ΔH°f", "kJ/mol", "kJ"), "ΔS°": ("S°", "J/(mol·K)", "J/K"), "ΔG°": ("ΔG°f", "kJ/mol", "kJ")}
_COLUMN = {"ΔH°": 0, "ΔG°": 1, "ΔS°": 2}
_PLAIN = str.maketrans("₀₁₂₃₄₅₆₇₈₉−–", "0123456789--")
_SUPER = str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻", "0123456789+-")
_ARROW = re.compile(r"<=>|->|→|⟶|⇌|=")


# ---------- reading equations ----------
@dataclass(frozen=True)
class Species:
    formula: str        # without the state; charges always as Na^+ or Ca^2+
    state: str = ""     # s, l, g, aq or "" when not typed
    form: str = ""      # which solid, such as graphite
    raw: str = ""       # as typed

    @property
    def key(self) -> tuple[str, str, str]:
        return self.formula, self.state, self.form

    @property
    def text(self) -> str:
        label = ", ".join(filter(None, (self.state, self.form)))
        return self.formula + (f"({label})" if label else "")


def _plain(text: str) -> str:
    text = re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻]+", lambda m: "^" + m[0].translate(_SUPER), text)
    return text.translate(_PLAIN).strip()


def read_species(text: str) -> Species:
    """A formula with an optional state: H2O(l), Ca^2+(aq), C(graphite), C(s, diamond)."""
    plain = _plain(text)
    state = form = ""
    label = re.search(r"\s*\((aq|s|l|g)?(?:(?:^|[,\s]|(?<=\())\s*([a-z][a-z ]{2,}))?\)$", plain)
    if label and (label[1] or label[2]):
        state, form = label[1] or "s", (label[2] or "").strip()
        plain = plain[:label.start()]
    _counts, charge = parse_formula(plain)
    if charge:
        body = re.sub(r"(\^\d*)?[+-]$", "", plain)
        plain = f"{body}^{abs(charge) if abs(charge) > 1 else ''}{'+' if charge > 0 else '-'}"
    return Species(plain, state, form, text.strip())


def _split_side(side: str) -> list[tuple[Fraction, str, bool]]:
    """(coefficient, rest of the term, was the coefficient typed) for each term of one side."""
    # a plus sign joins terms unless it is a charge, as in Na+(aq) or Ag+ + Cl-
    terms = re.split(r"\s\+\s+|\s\+(?=\S)|\+(?=\s*[A-Z\[\d])", side.strip())
    found = []
    for term in map(str.strip, terms):
        if not term:
            raise ValueError("A side of the equation has a missing species.")
        number = re.match(r"(\d+\s*/\s*\d+|\d*\.\d+|\d+)\s*(?=\S)", term)
        try:
            size = Fraction(number[1].replace(" ", "")) if number else Fraction(1)
        except ZeroDivisionError:
            size = Fraction(0)
        if size <= 0:
            raise ValueError(f"The coefficient in '{term}' must be above zero.")
        found.append((size, term[number.end():] if number else term, bool(number)))
    return found


def _count_text(n: Fraction) -> str:
    return "" if n == 1 else f"{n} "


def _write(left, right) -> str:
    return " -> ".join(" + ".join(_count_text(n) + name for n, name in side) for side in (left, right))


def _net(terms) -> dict[str, Fraction]:
    """Atoms and charge of right minus left. terms: (signed coefficient, counts, charge)."""
    net: dict[str, Fraction] = {}
    for n, counts, charge in terms:
        for el, k in (*counts.items(), ("charge", charge)):
            net[el] = net.get(el, Fraction(0)) + n * k
    return {el: v for el, v in net.items() if v}


@dataclass(frozen=True)
class Equation:
    left: tuple[tuple[Fraction, Species], ...]
    right: tuple[tuple[Fraction, Species], ...]
    typed: bool = False  # coefficients were given

    @property
    def text(self) -> str:
        return _write(*([(n, s.text) for n, s in side] for side in (self.left, self.right)))

    @property
    def balanced(self) -> bool:
        return not _net([(sign * n, *parse_formula(s.formula)) for sign, side in ((-1, self.left), (1, self.right))
                         for n, s in side])

    def balance(self) -> Equation:
        """This equation if it balances as typed, otherwise the smallest whole-number version."""
        if self.balanced:
            return self
        done = ce.balance_equation(_write(*([(1, s.formula) for _, s in side] for side in (self.left, self.right))))
        sides = [tuple((Fraction(n), s) for (n, _), (_, s) in zip(new, old))
                 for new, old in ((done.reactants, self.left), (done.products, self.right))]
        return Equation(*sides, self.typed)


def read_equation(text: str) -> Equation:
    sides = _ARROW.split(_plain(text))
    if len(sides) != 2 or not all(map(str.strip, sides)):
        raise ValueError("Write the equation as: reactants -> products")
    found = [_split_side(side) for side in sides]
    return Equation(*(tuple((n, read_species(name)) for n, name, _ in side) for side in found),
                    any(typed for side in found for *_, typed in side))


def with_state(side: str, raw: str, label: str) -> str:
    """One side of an equation with the species typed as `raw` rewritten as `label`."""
    return " + ".join(_count_text(n) + (label if name == _plain(raw) else name) for n, name, _ in _split_side(_plain(side)))


# ---------- numbers ----------
def _places(text: str) -> int:
    return max(0, -Decimal(text).as_tuple().exponent)


def _number(text: str) -> Fraction:
    try:
        value = Decimal(_plain(text))
        if value.is_finite() and abs(value) < 10 ** 12:
            return Fraction(value)
    except ArithmeticError:
        pass
    raise ValueError(f"'{text}' is not a number that can be used.")


def _round(value: Fraction, places: int) -> str:
    exact = Decimal(value.numerator) / Decimal(value.denominator)
    shown = f"{exact.quantize(Decimal(1).scaleb(-places), ROUND_HALF_UP):f}"
    return shown.lstrip("-") if not float(shown) else shown


def _show(value: Fraction) -> str:
    """Up to three decimals, without trailing zeros."""
    shown = _round(value, 3)
    return shown.rstrip("0").rstrip(".") if "." in shown else shown


def _signed(text: str) -> str:
    return f"({text})" if text.startswith("-") else text


def _sum_text(parts: list[str]) -> str:
    return " + ".join(parts) or "0"


# ---------- heats of formation ----------
def _read_table() -> dict[tuple[str, str, str], tuple[str, str, str]]:
    table = {}
    for block in (_OPENSTAX, _CRC, _PER_ATOM):
        for entry in re.split(r"\s*[|\n]\s*", block.strip()):
            name, *values = entry.rsplit(" ", 3)
            formula, _, label = name.rpartition("(")
            state, _, form = label.rstrip(")").partition(",")
            table[formula, state, form] = tuple(values)
    return table


FORMATION = _read_table()
_BY_FORMULA: dict[str, list[tuple[str, str, str]]] = {}
for _key in FORMATION:
    _BY_FORMULA.setdefault(_key[0], []).append(_key)


@dataclass(frozen=True)
class Row:
    coefficient: Fraction
    sign: int                       # -1 reactant, +1 product
    species: Species                # with the state that was settled on
    table: str = ""                 # the built-in value, or ""
    value: str = ""                 # the value used: typed over the table's, or the table's
    options: tuple[str, ...] = ()   # states to choose from, when the value depends on it
    note: str = ""
    problem: str = ""

    @property
    def raw(self) -> str:
        return self.species.raw


def _look_up(species: Species, quantity: str) -> tuple[Species, str, tuple[str, ...], str]:
    """(species with its state filled in, table value, options, note)."""
    formula = ALIASES.get(species.formula, species.formula)
    rows = [k for k in _BY_FORMULA.get(formula, ()) if species.state in ("", k[1]) and species.form in ("", k[2])]
    raw = species.raw
    if not rows:
        counts, charge = parse_formula(species.formula)
        element = next(iter(counts), "")
        usual = "g" if element in NOBLE else "s"
        if (list(counts.values()), charge) == ([1], 0) and element not in MOLECULAR and species.state in ("", usual):
            found = Species(species.formula, usual, species.form, raw)
            if quantity == "ΔS°" or formula in _BY_FORMULA:
                return found, "", (), "not in the table"
            return found, "0", (), "an element in its standard state is 0"
        others = [k for k in _BY_FORMULA.get(formula, ())]
        states = " and ".join(dict.fromkeys(f"({k[1]})" for k in others))
        return species, "", (), f"the table only has {states}" if others else "not in the table"
    if len(rows) > 1:  # an element means its standard state unless something else was typed
        standard = [k for k in rows if FORMATION[k][0] == "0" and not parse_formula(k[0])[1]]
        if len(standard) != 1:
            return species, "", tuple(Species(species.formula, *k[1:]).text for k in rows), "choose one: the values differ"
        rows = standard
    _, state, form = rows[0]
    value = FORMATION[rows[0]][_COLUMN[quantity]]
    guessed = ([] if species.state else [f"({state})"]) + ([form] if form and not species.form else [])
    notes = [f"taken as {', '.join(guessed)}"] if guessed else []
    if value == "-":
        value = ""
        notes.append("not listed")
    return Species(species.formula, state, form, raw), value, (), ", ".join(notes)


@dataclass(frozen=True)
class Reaction:
    """A sum over a reaction, by heats of formation or by bond energies."""
    balanced: str
    rows: tuple
    answer: str = ""        # with its unit; "" while a value is missing
    total: float | None = None
    steps: tuple[str, ...] = ()
    notes: tuple[str, ...] = ()
    verdict: str = ""
    missing: tuple[str, ...] = ()


def _verdict(quantity: str, total: Fraction) -> str:
    if quantity == "ΔS°":
        return "entropy rises" if total > 0 else "entropy falls" if total < 0 else "entropy does not change"
    if quantity == "ΔG°":
        return f"{ce.spontaneity(float(total))} under standard conditions at 25 °C"
    return "exothermic: heat is released" if total < 0 else "endothermic: heat is absorbed" if total > 0 else "no heat change"


def _balance_note(typed: Equation, done: Equation) -> list[str]:
    if typed is done:
        return []
    return ["The coefficients you typed don't balance, so they were replaced."] if typed.typed else []


def formation(equation: str, quantity: str = "ΔH°", typed: dict[str, str] | None = None) -> Reaction:
    """Products minus reactants, using the table. typed: {species as written: value} replaces or adds to the table."""
    first = read_equation(equation)
    done = first.balance()
    typed = {read_species(k).key: v for k, v in (typed or {}).items() if str(v).strip()}
    rows = []
    for sign, side in ((-1, done.left), (1, done.right)):
        for n, species in side:
            found, table, options, note = _look_up(species, quantity)
            own = typed.get(species.key, typed.get(found.key, ""))
            problem = ""
            if own:
                try:
                    _number(own)
                except ValueError:
                    problem = "is not a number"
                note = "your value"
            value = _plain(own) if own else table
            if not value:
                problem = "choose the state" if options else "type a value"
            rows.append(Row(n, sign, found, table, value, options, note, problem))
    missing = tuple(dict.fromkeys(f"{r.species.text} ({r.problem})" for r in rows if r.problem))
    notes = _balance_note(first, done)
    symbol, per, unit = QUANTITIES[quantity]
    if missing:
        return Reaction(done.text, tuple(rows), notes=tuple(notes), missing=missing)
    shown = _write(*([(r.coefficient, r.species.text) for r in rows if r.sign == s] for s in (-1, 1)))
    sums, total, places = {}, Fraction(0), []
    for sign in (1, -1):
        mine = [r for r in rows if r.sign == sign]
        sums[sign] = sum((r.coefficient * _number(r.value) for r in mine), Fraction(0))
        total += sign * sums[sign]
    places = [_places(r.value) for r in rows if r.value != "0"]
    steps = [f"Balanced: {shown}", f"{quantity} = Σ n·{symbol}(products) − Σ n·{symbol}(reactants)"]
    for sign, word in ((1, "Products"), (-1, "Reactants")):
        parts = [f"{r.coefficient} × {_signed(r.value)}" for r in rows if r.sign == sign]
        steps.append(f"{word}: {_sum_text(parts)} = {_show(sums[sign])} {unit}")
    steps.append(f"{quantity} = {_signed(_show(sums[1]))} − {_signed(_show(sums[-1]))} = {_show(total)} {unit}")
    answer = _round(total, min(min(places, default=0), 3))
    if answer != _show(total):
        steps.append(f"Rounded to the fewest decimal places used: {answer} {unit}")
    taken = [r.species.text for r in rows if r.note.startswith("taken")]
    own = [r.species.text for r in rows if r.note == "your value"]
    notes += ([f"No state was typed, so the usual one was used: {', '.join(taken)}."] if taken else []) + ([f"Your own value was used for {', '.join(own)}."] if own else [])
    if quantity == "ΔS°":
        notes.append("S° is never zero for an element, unlike ΔH°f and ΔG°f.")
    return Reaction(shown, tuple(rows), f"{quantity} = {answer} {unit}", float(total), tuple(steps), tuple(notes),
                    _verdict(quantity, total))


# ---------- bond energies ----------
_BOND = re.compile(r"(?:(\d+)\s*[×x*]?\s*)?([A-Z][a-z]?)\s*([-=≡#])\s*([A-Z][a-z]?)")
_ORDER = {1: "-", 2: "=", 3: "≡"}


def bond_name(a: str, kind: str, b: str) -> str:
    """One name per bond, whichever way round it was typed."""
    kind = "≡" if kind == "#" else kind
    for name in (f"{a}{kind}{b}", f"{b}{kind}{a}"):
        if name in BONDS:
            return name
    return kind.join(sorted((a, b)))


@dataclass(frozen=True)
class BondRow:
    bond: str
    broken: Fraction
    formed: Fraction
    table: str = ""
    value: str = ""
    note: str = ""
    problem: str = ""


def read_bonds(text: str) -> dict[str, Fraction]:
    """ "4 C-H + 2 O=O" as {bond: how many}."""
    found: dict[str, Fraction] = {}
    for part in filter(str.strip, re.split(r"[,;+]", _plain(text))):
        match = _BOND.fullmatch(part.strip())
        if not match:
            raise ValueError(f"Write '{part.strip()}' as a count and a bond, like 4 C-H or 2 O=O. Use # or ≡ for a triple bond.")
        count, a, kind, b = match.groups()
        for element in (a, b):
            parse_formula(element)
        name = bond_name(a, kind, b)
        found[name] = found.get(name, Fraction(0)) + int(count or 1)
    return found


def _structure(name: str) -> tuple[Chem.Mol, str]:
    """(molecule with its hydrogens, how the text was read)."""
    plain = re.sub(r"\((aq|s|l|g)\)$", "", name.strip())
    if plain in ODD_ELECTRON:
        raise ValueError(f"{plain} has an unpaired electron, so average bond energies don't fit it.")
    known = MOLECULES.get(plain)
    with rdBase.BlockLogs():
        mol = Chem.MolFromSmiles(known or plain)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"'{plain}' isn't one of the built-in formulas. Write its structure as SMILES, like CCO for ethanol, "
                         "or type the bonds yourself.")
    mol = Chem.AddHs(mol)
    if len(Chem.GetMolFrags(mol)) > 1:
        raise ValueError(f"'{plain}' is more than one molecule. Bond energies only work for molecules, not ionic solids.")
    return mol, plain if known else f"{plain} (SMILES, {ce._hill(_atoms(mol))})"


def _atoms(mol: Chem.Mol) -> dict[str, int]:
    counts: dict[str, int] = {}
    for atom in mol.GetAtoms():
        counts[atom.GetSymbol()] = counts.get(atom.GetSymbol(), 0) + 1
    return counts


def count_bonds(reactants: str, products: str) -> tuple[dict[str, Fraction], dict[str, Fraction], str, list[str]]:
    """(bonds broken, bonds formed, balanced equation, notes). Species are common formulas or SMILES."""
    sides, typed = [], False
    for side in (reactants, products):
        terms = [t.strip() for t in re.split(r"\s+\+\s+", side.strip())]
        if not all(terms):
            raise ValueError("Type both sides of the reaction, with spaces around each +.")
        found = []
        for term in terms:
            number = re.match(r"(\d+(?:/[1-9]\d*)?)\s*(?=\S)", term)
            typed = typed or bool(number)
            size = Fraction(number[1]) if number else Fraction(1)
            if not size:
                raise ValueError(f"The coefficient in '{term}' must be above zero.")
            found.append((size, *_structure(_plain(term[number.end():]) if number else _plain(term))))
        sides.append(found)
    notes = []
    if _net([(sign * n, _atoms(m), Chem.GetFormalCharge(m)) for sign, side in zip((-1, 1), sides) for n, m, _ in side]):
        done = ce.balance_equation(_write(*([(1, ce._hill(_atoms(m))) for _, m, _ in side] for side in sides)))
        sides = [[(Fraction(n), m, name) for (n, _), (_, m, name) in zip(new, old)]
                 for new, old in zip((done.reactants, done.products), sides)]
        if typed:
            notes.append("The coefficients you typed don't balance, so they were replaced.")
    totals, aromatic = [], False
    for side in sides:
        bonds: dict[str, Fraction] = {}
        for n, mol, _ in side:
            aromatic = aromatic or any(b.GetIsAromatic() for b in mol.GetBonds())
            Chem.Kekulize(mol, clearAromaticFlags=True)
            for bond in mol.GetBonds():
                name = bond_name(bond.GetBeginAtom().GetSymbol(), _ORDER.get(int(bond.GetBondTypeAsDouble()), "-"),
                                 bond.GetEndAtom().GetSymbol())
                bonds[name] = bonds.get(name, Fraction(0)) + n
        totals.append(bonds)
    if aromatic:
        notes.append("An aromatic ring is counted as alternating single and double bonds. It is really more stable than that.")
    if any("CO2" == name or name.startswith("O=C=O") for side in sides for _, _, name in side):
        notes.append("C=O in CO2 is stronger than the average C=O: about 804 kJ/mol from its heat of formation. "
                     "Type that in, or your textbook's value, for a closer answer.")
    return totals[0], totals[1], _write(*([(n, name) for n, _, name in side] for side in sides)), notes


def bond_energy(broken: dict[str, Fraction], formed: dict[str, Fraction], typed: dict[str, str] | None = None,
                balanced: str = "", notes=()) -> Reaction:
    """ΔH estimated as bonds broken minus bonds formed. typed: {bond: kJ/mol} replaces or adds to the table."""
    if not broken and not formed:
        raise ValueError("Type at least one bond that is broken or formed.")
    own = {}
    for name, value in (typed or {}).items():
        own.update({bond: value for bond in read_bonds(name)} if str(value).strip() else {})
    rows = []
    for bond in dict.fromkeys((*broken, *formed)):
        table, mine, problem = BONDS.get(bond, ""), own.get(bond, ""), ""
        value = _plain(mine) if mine else table
        if not value:
            problem = "type a value"
        elif mine:
            try:
                problem = "" if _number(mine) > 0 else "must be above zero"
            except ValueError:
                problem = "is not a number"
        rows.append(BondRow(bond, broken.get(bond, Fraction(0)), formed.get(bond, Fraction(0)), table, value,
                            "your value" if mine else "" if table else "not in the table", problem))
    missing = tuple(f"{r.bond} ({r.problem})" for r in rows if r.problem)
    if missing:
        return Reaction(balanced, tuple(rows), notes=tuple(notes), missing=missing)
    steps, sums = [f"Balanced: {balanced}"] if balanced else [], []
    steps.append("ΔH ≈ Σ energies of bonds broken − Σ energies of bonds formed")
    for word, attribute in (("Broken", "broken"), ("Formed", "formed")):
        used = [(getattr(r, attribute), r) for r in rows if getattr(r, attribute)]
        sums.append(sum((n * _number(r.value) for n, r in used), Fraction(0)))
        steps.append(f"{word}: {_sum_text([f'{n} {r.bond} × {r.value}' for n, r in used])} = {_show(sums[-1])} kJ")
    total = sums[0] - sums[1]
    answer = _round(total, min(_places(r.value) for r in rows))
    steps.append(f"ΔH ≈ {_show(sums[0])} − {_show(sums[1])} = {_show(total)} kJ")
    notes = [*notes, "This is an estimate. Bond energies are averages for gases, so expect to be off by several percent, "
                     "and by more when a liquid or solid takes part."]
    return Reaction(balanced, tuple(rows), f"ΔH ≈ {answer} kJ (estimate)", float(total), tuple(steps), tuple(notes),
                    _verdict("ΔH°", total))


# ---------- Hess's law ----------
MOST_STEPS = 8


@dataclass(frozen=True)
class Hess:
    answer: str
    total: float
    multipliers: tuple[Fraction, ...]  # one per reaction given; negative means reversed, 0 means not needed
    steps: tuple[str, ...]
    notes: tuple[str, ...]
    verdict: str


def _same_species(equations: list[Equation]) -> list[Equation]:
    """Fill in a state left out somewhere when the other equations show only one."""
    every = [s for e in equations for side in (e.left, e.right) for _, s in side]

    def settle(species: Species) -> Species:
        for part in ("state", "form"):
            if getattr(species, part):
                continue
            seen = {getattr(s, part) for s in every if s.formula == species.formula and getattr(s, part)
                    and (part == "state" or s.state == species.state)}
            if len(seen) > 1:
                names = " and ".join(f"({x})" for x in sorted(seen))
                raise ValueError(f"{species.formula} appears as {names}. Add one of them to every {species.formula}, "
                                 "because they have different enthalpies.")
            if seen:
                species = Species(species.formula, *((seen.pop(), species.form) if part == "state"
                                                     else (species.state, seen.pop())), species.raw)
        return species

    return [Equation(*(tuple((n, settle(s)) for n, s in side) for side in (e.left, e.right)), e.typed) for e in equations]


def _vector(equation: Equation) -> dict[tuple, Fraction]:
    net: dict[tuple, Fraction] = {}
    for sign, side in ((-1, equation.left), (1, equation.right)):
        for n, s in side:
            net[s.key] = net.get(s.key, Fraction(0)) + sign * n
    return net


def _combination(vectors, target) -> list[Fraction] | None:
    """Multipliers that turn `vectors` into `target`, if the vectors are independent and it can be done."""
    keys = {k for v in (*vectors, target) for k in v}
    rows = [[v.get(k, Fraction(0)) for v in vectors] + [-target.get(k, Fraction(0))] for k in keys]
    basis = ce._nullspace(rows, len(vectors) + 1)
    return basis[0][:-1] if len(basis) == 1 and basis[0][-1] else None


def _scaled(equation: Equation, m: Fraction) -> str:
    left, right = [[(abs(m) * n, s.text) for n, s in side] for side in (equation.left, equation.right)]
    return _write(left, right) if m > 0 else _write(right, left)


def hess(reactions: list[tuple[str, str]], target: str) -> Hess:
    """Combine reactions, given as (equation, ΔH in kJ as written), into the target equation."""
    if not reactions:
        raise ValueError("Enter at least one reaction with its ΔH.")
    if len(reactions) > MOST_STEPS:
        raise ValueError(f"Use {MOST_STEPS} reactions or fewer.")
    equations, heats, places = [], [], []
    for i, (text, dh) in enumerate(reactions, 1):
        try:
            equation = read_equation(text)
            balanced = equation.balanced
            if not balanced:  # ΔH belongs to particular coefficients, so they can't be guessed
                hint = equation.balance().text
        except ValueError as exc:
            raise ValueError(f"Reaction {i}: {exc}") from None
        if not balanced:
            raise ValueError(f"Reaction {i} isn't balanced. ΔH goes with the coefficients, so type them, like {hint}")
        if not dh.strip():
            raise ValueError(f"Reaction {i} needs its ΔH.")
        try:
            heats.append(_number(dh))
        except ValueError as exc:
            raise ValueError(f"Reaction {i}: {exc}") from None
        places.append(_places(_plain(dh)))
        equations.append(equation)
    try:
        wanted = read_equation(target)
        goal = wanted.balance()
    except ValueError as exc:
        raise ValueError(f"Target: {exc}") from None
    notes = _balance_note(wanted, goal) or (["The target was balanced for you."] if goal is not wanted else [])
    *equations, goal = _same_species([*equations, goal])
    vectors, aim = [_vector(e) for e in equations], _vector(goal)
    aim = {k: v for k, v in aim.items() if v}
    if not aim:
        raise ValueError("The target has the same substances on both sides, so nothing happens in it.")
    found = None
    for size in range(1, len(vectors) + 1):  # the fewest steps that do it
        for chosen in combinations(range(len(vectors)), size):
            answer = _combination([vectors[i] for i in chosen], aim)
            if answer and all(answer):
                found = dict(zip(chosen, answer))
                break
        if found:
            break
    if not found:
        seen = {k for v in vectors for k, n in v.items() if n}
        absent = [Species(*k).text for k in aim if k not in seen]
        raise ValueError("The target can't be made from these reactions: " + (
            f"none of them has {' or '.join(absent)}." if absent else
            "no multiples of them cancel everything that isn't in the target."))
    multipliers = tuple(found.get(i, Fraction(0)) for i in range(len(vectors)))
    total = sum((m * h for m, h in zip(multipliers, heats)), Fraction(0))
    steps, shares = [f"Target: {goal.text}"], []
    for i, m in enumerate(multipliers):
        if not m:
            notes.append(f"Reaction {i + 1} isn't needed.")
            continue
        change = " and ".join(filter(None, ("reverse it" if m < 0 else "", f"multiply by {abs(m)}" if abs(m) != 1 else "")))
        steps.append(f"Reaction {i + 1}, {change or 'as written'}: {_scaled(equations[i], m)}, "
                     f"ΔH = {m} × {_signed(_show(heats[i]))} = {_show(m * heats[i])} kJ")
        shares.append(_signed(_show(m * heats[i])))
    cancelled = sorted({Species(*k).text for i in found for k in vectors[i] if k not in aim})
    steps.append("Add them up. " + (f"{', '.join(cancelled)} cancel{'s' if len(cancelled) == 1 else ''}, which leaves "
                                    if cancelled else "This gives ") + goal.text)
    steps.append(f"ΔH = {_sum_text(shares)} = {_show(total)} kJ" if len(shares) > 1 else f"ΔH = {_show(total)} kJ")
    answer = _round(total, min(min(places[i] for i in found), 3))
    if answer != _show(total):
        steps.append(f"Rounded to the fewest decimal places used: {answer} kJ")
    # reactions that can be built from each other must agree about ΔH
    keys = {k for v in vectors for k in v}
    for loop in ce._nullspace([[v.get(k, Fraction(0)) for v in vectors] for k in keys], len(vectors)):
        gap = abs(sum((m * h for m, h in zip(loop, heats)), Fraction(0)))
        if gap > Fraction(1, 10 ** min(places)) * len(vectors):
            notes.append(f"Check the ΔH values: these reactions can be combined in more than one way, and the ways disagree by "
                         f"{_show(gap)} kJ.")
            break
    return Hess(f"ΔH = {answer} kJ", float(total), multipliers, tuple(steps), tuple(notes), _verdict("ΔH°", total))
