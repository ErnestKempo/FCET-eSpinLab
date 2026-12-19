# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Solvent properties: tabulated values + RDKit descriptors + mixing rules.

Origin of each datum:
  [T] tabulated (experimental) value from a handbook, at about 20–25 °C. Rounded literature
      values are entered; before publication check them against the source (e.g. the CRC Handbook).
  [R] computed with RDKit from the structure (SMILES): molar mass, TPSA, logP,
      molar refractivity, hydrogen-bond donors/acceptors, diffusion volume.
  [P] model estimate: dipole moment from Gasteiger charges and a 3D conformer,
      permittivity from the Onsager equation, vapor pressure from Clausius–Clapeyron
      (boiling point + enthalpy of vaporization), vapor diffusivity from the Fuller correlation.
RDKit does NOT give the boiling point or the experimental dipole moment. For a solvent that is not
in the table you have to enter the boiling point and the enthalpy of vaporization yourself (or the enthalpy
is estimated with Trouton's rule).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache

R_GAS = 8.314462  # J/(mol K)

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, Crippen, Descriptors, rdMolDescriptors
    IMA_RDKIT = True
except Exception:
    IMA_RDKIT = False


@dataclass
class Otapalo:
    naziv: str
    smiles: str
    M: float              # g/mol                       [T]/[R]
    gustoca: float        # g/cm³                       [T]
    vreliste_C: float     # °C at 1 atm                 [T] or user
    dipol_D: float        # D (gas phase)               [T], otherwise [P]
    permitivnost: float   # relative, ~20–25 °C         [T], otherwise [P]
    napetost: float       # mN/m, ~20–25 °C             [T]
    viskoznost_mPas: float  # mPa·s, ~25 °C             [T]
    p25_kPa: float | None = None   # vapor pressure at 25 °C [T]; None → Trouton's rule [P]
    izvor: dict = field(default_factory=dict)

    # --- derived quantities ---
    def dHvap(self) -> float:
        """Effective enthalpy of vaporization, J/mol: from two points of the vapor-pressure curve
        (25 °C and the boiling point) if p25 is known [T], otherwise Trouton's rule [P]."""
        Tb = self.vreliste_C + 273.15
        if self.p25_kPa is not None and abs(Tb - 298.15) > 1.0:
            return R_GAS * math.log(101.325 / self.p25_kPa) / (1.0 / 298.15 - 1.0 / Tb)
        return 88.0 * Tb

    def tlak_para_Pa(self, T: float) -> float:
        """Clausius–Clapeyron through the boiling point and the vapor pressure at 25 °C. Between these two points
        the error is typically within 10 %; without p25 (Trouton) it can be a factor of 2–3."""
        Tb = self.vreliste_C + 273.15
        return 101325.0 * math.exp(-self.dHvap() / R_GAS * (1.0 / T - 1.0 / Tb))

    def gustoca_zasicene_pare(self, T: float) -> float:
        """g/cm³ (ideal gas)."""
        return self.tlak_para_Pa(T) * self.M / (R_GAS * T) * 1e-6

    def difuzivnost_u_zraku(self, T: float) -> float:
        """cm²/s, Fuller–Schettler–Giddings [P]; diffusion volume from RDKit [R]."""
        Va = difuzijski_volumen(self.smiles)
        return 1e-3 * T ** 1.75 * math.sqrt(1 / self.M + 1 / 28.97) / (Va ** (1 / 3) + 19.7 ** (1 / 3)) ** 2


#        name                  SMILES            M      ρ      Tb     µ/D   ε     γ     η     p25/kPa
_TAB = [
    ("water",                "O",              18.015, 0.997, 100.0, 1.85, 78.4, 72.0, 0.89, 3.17),
    ("formic acid",    "OC=O",           46.03,  1.220, 100.8, 1.41, 51.1, 37.7, 1.61, 5.7),
    ("acetic acid",     "CC(O)=O",        60.05,  1.049, 117.9, 1.74, 6.2,  27.1, 1.06, 2.1),
    ("DMF",                 "CN(C)C=O",       73.09,  0.944, 153.0, 3.82, 36.7, 36.4, 0.80, 0.5),
    ("DMSO",                "CS(C)=O",        78.13,  1.100, 189.0, 3.96, 46.7, 43.5, 1.99, 0.08),
    ("dichloromethane",         "ClCCl",          84.93,  1.327, 39.6,  1.60, 8.93, 27.2, 0.41, 58.0),
    ("chloroform",           "ClC(Cl)Cl",      119.38, 1.489, 61.2,  1.04, 4.81, 26.7, 0.54, 26.2),
    ("acetone",              "CC(C)=O",        58.08,  0.784, 56.1,  2.88, 20.7, 23.0, 0.31, 30.8),
    ("ethanol",              "CCO",            46.07,  0.789, 78.4,  1.69, 24.5, 22.1, 1.07, 7.9),
    ("methanol",             "CO",             32.04,  0.792, 64.7,  1.70, 32.7, 22.5, 0.54, 16.9),
    ("THF",                 "C1CCOC1",        72.11,  0.889, 66.0,  1.75, 7.58, 26.4, 0.46, 21.6),
]

OTAPALA = {t[0]: Otapalo(*t, izvor={"all": "T"}) for t in _TAB}

_FULLER = {"C": 15.9, "H": 2.31, "O": 6.11, "N": 4.54, "F": 14.7, "Cl": 21.0, "S": 22.9, "Br": 21.9}


@lru_cache(maxsize=None)
def difuzijski_volumen(smiles: str) -> float:
    """Fuller diffusion volume of the molecule; the atoms are counted with RDKit."""
    if not IMA_RDKIT:
        return 50.0
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    v = sum(_FULLER.get(a.GetSymbol(), 16.0) for a in mol.GetAtoms())
    if mol.GetRingInfo().NumRings():
        v -= 18.3 * mol.GetRingInfo().NumRings()
    return max(v, 5.0)


@lru_cache(maxsize=None)
def rdkit_deskriptori(smiles: str) -> dict:
    """Descriptors from the structure [R] and an estimate of the dipole moment [P]."""
    if not IMA_RDKIT:
        return {}
    mol = Chem.MolFromSmiles(smiles)
    d = {
        "M": Descriptors.MolWt(mol),
        "TPSA": rdMolDescriptors.CalcTPSA(mol),
        "logP": Crippen.MolLogP(mol),
        "molarna_refrakcija": Crippen.MolMR(mol),
        "HBD": rdMolDescriptors.CalcNumHBD(mol),
        "HBA": rdMolDescriptors.CalcNumHBA(mol),
        "rotabilne_veze": rdMolDescriptors.CalcNumRotatableBonds(mol),
    }
    try:
        mh = Chem.AddHs(mol)
        if AllChem.EmbedMolecule(mh, randomSeed=7) == 0:
            AllChem.MMFFOptimizeMolecule(mh)
            AllChem.ComputeGasteigerCharges(mh)
            conf = mh.GetConformer()
            mx = my = mz = 0.0
            for a in mh.GetAtoms():
                q = float(a.GetProp("_GasteigerCharge"))
                p = conf.GetAtomPosition(a.GetIdx())
                mx += q * p.x; my += q * p.y; mz += q * p.z
            d["dipol_D_procjena"] = 4.803 * math.sqrt(mx * mx + my * my + mz * mz)
    except Exception:
        pass
    return d


def permitivnost_onsager(dipol_D: float, M: float, gustoca: float, molarna_refrakcija: float,
                         T: float = 298.15) -> float:
    """Estimate of the relative permittivity from the dipole moment (Onsager) [P].
    Valid for non-associated liquids; it underestimates for water, alcohols and acids."""
    Vm = M / gustoca                                   # cm³/mol
    x = min(molarna_refrakcija / Vm, 0.9)              # (n²-1)/(n²+2), Lorentz–Lorenz
    n2 = (1 + 2 * x) / (1 - x)
    mu = dipol_D * 3.33564e-30                         # C·m
    N = 6.02214e23 / (Vm * 1e-6)                       # 1/m³
    g = N * mu * mu / (9 * 8.8541878e-12 * 1.380649e-23 * T)
    lo, hi = n2, 300.0                                 # solving (ε-n²)(2ε+n²)/(ε(n²+2)²) = g
    for _ in range(80):
        e = 0.5 * (lo + hi)
        if (e - n2) * (2 * e + n2) / (e * (n2 + 2) ** 2) < g:
            lo = e
        else:
            hi = e
    return 0.5 * (lo + hi)


def novo_otapalo(naziv: str, smiles: str, gustoca: float, vreliste_C: float,
                 napetost: float, viskoznost_mPas: float, dipol_D: float | None = None,
                 permitivnost: float | None = None, p25_kPa: float | None = None,
                 M: float | None = None) -> Otapalo:
    """A solvent that is not in the table: the structure comes from SMILES, the rest is entered by the user.
    If the dipole moment or the permittivity are not given, they are estimated [P]. The solvent is
    entered in OTAPALA under its name, so it can be used in a mixture: Smjesa({naziv: 1, "water": 1})."""
    d = rdkit_deskriptori(smiles)
    if M is None:
        if "M" not in d:
            raise ValueError("RDKit is not installed: provide the molar mass M.")
        M = d["M"]
    izvor = {"M": "R", "density": "user", "boiling point": "user"}
    if dipol_D is None:
        dipol_D = d.get("dipol_D_procjena", 1.5); izvor["dipole"] = "P (Gasteiger)"
    if permitivnost is None:
        permitivnost = permitivnost_onsager(dipol_D, M, gustoca, d.get("molarna_refrakcija", 0.25 * M / gustoca))
        izvor["permittivity"] = "P (Onsager)"
    if p25_kPa is None:
        izvor["vapor pressure"] = "P (Trouton)"
    o = Otapalo(naziv, smiles, M, gustoca, vreliste_C, dipol_D, permitivnost,
                napetost, viskoznost_mPas, p25_kPa, izvor)
    OTAPALA[naziv] = o
    return o


@dataclass
class Smjesa:
    """Solvent mixture given by volume ratios of names from OTAPALA, e.g. {"formic acid": 1, "acetic acid": 1}.
    The mixing rules are linear (ideal mixture) [P]."""
    sastav: dict

    def __post_init__(self):
        uk = sum(self.sastav.values())
        self.otapala = [OTAPALA[k] for k in self.sastav]
        self.vol = [v / uk for v in self.sastav.values()]
        mase = [v * o.gustoca for v, o in zip(self.vol, self.otapala)]
        self.mas = [m / sum(mase) for m in mase]
        mol = [m / o.M for m, o in zip(mase, self.otapala)]
        self.mol = [m / sum(mol) for m in mol]

    def _vol_sr(self, f):
        return sum(v * f(o) for v, o in zip(self.vol, self.otapala))

    def _mol_sr(self, f):
        return sum(x * f(o) for x, o in zip(self.mol, self.otapala))

    @property
    def gustoca(self): return self._vol_sr(lambda o: o.gustoca)
    @property
    def permitivnost(self): return self._vol_sr(lambda o: o.permitivnost)
    @property
    def dipol_D(self): return self._mol_sr(lambda o: o.dipol_D)
    @property
    def napetost(self): return self._mol_sr(lambda o: o.napetost)
    @property
    def vreliste_C(self): return self._mol_sr(lambda o: o.vreliste_C)
    @property
    def viskoznost_mPas(self):
        return math.exp(self._mol_sr(lambda o: math.log(o.viskoznost_mPas)))

    def zasicena_para(self, T: float, voda: bool = False) -> float:
        """Σ x_i ρ_sat,i (Raoult), g/cm³: the driving force of evaporation. Water is treated
        separately (voda=True) because it is opposed by the humidity of the air."""
        return sum(x * o.gustoca_zasicene_pare(T) for x, o in zip(self.mol, self.otapala)
                   if (o.smiles == "O") == voda)

    def para_u_okolini(self, T: float, RH: float) -> float:
        """Density of water vapor in the air, g/cm³."""
        return RH * OTAPALA["water"].gustoca_zasicene_pare(T)

    def difuzivnost(self, T: float) -> float:
        return self._mol_sr(lambda o: o.difuzivnost_u_zraku(T))

    def tlak_para_Pa(self, T: float) -> float:
        return self._mol_sr(lambda o: o.tlak_para_Pa(T))

    def opis(self) -> str:
        return " : ".join(o.naziv for o in self.otapala) + " (" + ":".join(f"{v:g}" for v in self.sastav.values()) + ")"
