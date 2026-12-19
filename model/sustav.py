# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Description of the whole system (process + solution + environment) and its translation into the jet-model parameters.

Chain of influence of the physical quantities:
  viscosity, relaxation time           → viscoelastic resistance to stretching (µ, G = µ/θ)
  surface tension                      → critical voltage of the Taylor cone, current, jet stabilization
  conductivity, permittivity (dipole)  → jet current I, i.e. the charge carried by the jet (scaling law)
  temperature                          → vapor pressure and diffusivity (evaporation), viscosity (Arrhenius), air properties
  relative humidity                    → slows the evaporation of water from the mixture; water condensation index
  boiling point, enthalpy of vaporiz.  → solvent vapor pressure (Clausius–Clapeyron) → drying rate
  voltage, distance, flow rate, needle → field E = U/h, inflow of volume and charge
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import mlaz as M
from .otapala import OTAPALA, R_GAS, Smjesa

STATV = 299.792458            # V per statV
STATC_PO_C = 2.99792458e9
# Needles on the Birmingham gauge (G): outer and inner diameter in mm, standard
# (regular wall) medical/dispensing needles (ISO 9626). Thin-wall (TW) needles and
# needles of individual manufacturers deviate; in that case set Sustav(unutarnji_promjer_igle_mm=...).
IGLE_MM = {
    8: (4.191, 3.429), 9: (3.759, 2.997), 10: (3.404, 2.692), 11: (3.048, 2.388),
    12: (2.769, 2.159), 13: (2.413, 1.804), 14: (2.108, 1.600), 15: (1.829, 1.372),
    16: (1.651, 1.194), 17: (1.473, 1.067), 18: (1.270, 0.838), 19: (1.067, 0.686),
    20: (0.908, 0.603), 21: (0.819, 0.514), 22: (0.718, 0.413), 23: (0.641, 0.337),
    24: (0.565, 0.311), 25: (0.514, 0.260), 26: (0.464, 0.260), 27: (0.413, 0.210),
    28: (0.362, 0.184), 29: (0.337, 0.184), 30: (0.311, 0.159),
}
IGLA_G_MIN, IGLA_G_MAX = min(IGLE_MM), max(IGLE_MM)
IGLA_G_MM = {g: d[1] for g, d in IGLE_MM.items()}      # inner diameter (old name of the table)


def igla_mm(G) -> tuple:
    """(outer, inner) diameter of the needle of gauge G in mm."""
    g = int(round(G))
    if g not in IGLE_MM:
        raise ValueError(f"Needle G{g} is not in the table; available gauges are G{IGLA_G_MIN} to G{IGLA_G_MAX}.")
    return IGLE_MM[g]


TAYLOR_KUT = math.radians(49.3)   # half-angle of the Taylor cone
EPS0 = 8.8541878e-12              # F/m
POVLACENJE_STOSCA = 2.6           # U/U_crit above which the cone recedes into the needle

@dataclass
class Sustav:
    # --- process ---
    napon_kV: float = 15.0
    udaljenost_cm: float = 13.0
    protok_uL_min: float = 14.0           # µL/min = 10⁻³ mL/min (the unit of the DoE tables)
    igla_G: int = 21                      # needle gauge, G8 (thickest) to G30 (thinnest); table IGLE_MM
    unutarnji_promjer_igle_mm: float | None = None   # None → from the table; set for a non-standard needle
    divergencija_polja: float = 0.9       # 0 = uniform field (JETSPIN), 1 = point–plate field [P]
    polumjer_elektrode_cm: float = 1.0    # effective radius of the needle tip with the holder and the drop [P]
    # --- solution ---
    smjesa: Smjesa = field(default_factory=lambda: Smjesa({"formic acid": 1, "acetic acid": 1}))
    maseni_udio_polimera: float = 0.12
    gustoca_polimera: float = 1.145       # g/cm³ (PCL)
    viskoznost_Pas: float = 0.8           # at T_ref; measure with a rheometer
    T_ref_C: float = 25.0
    Ea_viskoznosti_kJ: float = 20.0       # Arrhenius activation energy of flow [P]
    relaksacija_ms: float = 2.0           # relaxation time θ = µ/G [P]; CaBER or calibration
    vodljivost_S_m: float = 5e-3          # measure with a conductivity meter
    napetost_mN_m: float | None = None    # None → from the solvent mixture
    # --- environment ---
    temperatura_C: float = 22.0
    vlaznost: float = 0.45                # relative humidity 0–1
    # --- model / calibration ---
    k_naboj: float = 0.15                 # factor in the current scaling law (calibration)
    struja_nA: float | None = None        # if the current has been measured, it takes precedence
    k_isparavanje: float = 1.0            # factor in the evaporation rate (calibration)
    a0_um: float = 50.0                   # initial jet radius at the exit of the cone
    korak_perli_cm: float = 0.012
    perturbacija_um: float = 10.0
    perturbacija_Hz: float = 1.6e3
    sum_brzine: float = 150.0             # random lateral disturbance (air flow), cm s⁻³ᐟ²; 0 = off
    max_perli: int = 220                  # upper limit on the number of beads in refinement (speed)
    profinjenje_cm: float = 0.5           # a segment longer than this is split in two; 0 = off
    isparavanje: bool = True
    otpor_zraka: bool = True
    k_otpor: float = 0.15                 # fraction of the transverse drag of still air (the air partly flows with the jet) [P]
    B_yarin: float = 7.0                  # µ/µ0 = 10^[B(φ^m − φ0^m)] (Yarin 2001)
    m_yarin: float = 0.1
    udio_polimera_suho: float = 0.9       # evaporation stops at this polymer fraction
    min_promjer_niti_nm: float = 40.0     # stretching limit (finite chain extensibility) [P]
    modul_suhog_MPa: float = 300.0        # elastic modulus of the dried fiber (solidification)
    nacin: str = "protok"                 # "protok" (flow) or "jetspin"

    # --- derived quantities ---
    @property
    def T(self): return self.temperatura_C + 273.15
    @property
    def promjer_igle_mm(self) -> float:
        """Inner diameter of the needle (the opening through which the solution leaves)."""
        if self.unutarnji_promjer_igle_mm is not None:
            return self.unutarnji_promjer_igle_mm
        return igla_mm(self.igla_G)[1]
    @property
    def vanjski_promjer_igle_mm(self) -> float:
        vanjski, unutarnji = igla_mm(self.igla_G)
        if self.unutarnji_promjer_igle_mm is not None:      # the same wall thickness as in the table
            return self.unutarnji_promjer_igle_mm + (vanjski - unutarnji)
        return vanjski
    @property
    def polumjer_igle_cm(self): return self.promjer_igle_mm / 20
    @property
    def brzina_u_igli_cm_s(self): return self.protok_cm3_s / (math.pi * self.polumjer_igle_cm ** 2)
    @property
    def a0_cm(self):
        """Initial jet radius; it cannot be larger than the needle opening."""
        return min(self.a0_um * 1e-4, self.polumjer_igle_cm)
    @property
    def protok_cm3_s(self): return self.protok_uL_min * 1e-3 / 60
    @property
    def napetost(self): return self.napetost_mN_m if self.napetost_mN_m is not None else self.smjesa.napetost
    @property
    def gustoca(self):
        w = self.maseni_udio_polimera
        return 1.0 / (w / self.gustoca_polimera + (1 - w) / self.smjesa.gustoca)
    @property
    def vol_udio_polimera(self): return self.maseni_udio_polimera * self.gustoca / self.gustoca_polimera

    def viskoznost_P(self) -> float:
        """Viscosity of the solution at ambient temperature, in poise (1 Pa·s = 10 P)."""
        Tr = self.T_ref_C + 273.15
        return 10 * self.viskoznost_Pas * math.exp(self.Ea_viskoznosti_kJ * 1e3 / R_GAS * (1 / self.T - 1 / Tr))

    @property
    def omjer_napona(self) -> float:
        return self.napon_kV / self.kriticni_napon_kV()

    @property
    def ima_mlaz(self) -> bool:
        return self.omjer_napona >= 1.0

    def kriticni_napon_kV(self) -> float:
        """Voltage at which the meniscus at the needle tip turns into a Taylor cone and ejects a jet
        (Smith 1986, needle–plate geometry): U = 0.707·[2 γ r cos θ_T / ε0]^½ · ln(4 h / r).
        It depends weakly (logarithmically) on the distance, which agrees with the experiments (threshold around 6–8 kV)."""
        r = self.polumjer_igle_cm * 1e-2
        gama = self.napetost * 1e-3
        return 0.707 * math.sqrt(2 * gama * r * math.cos(TAYLOR_KUT) / EPS0) \
            * math.log(4 * self.udaljenost_cm * 1e-2 / r) * 1e-3

    def rezim(self) -> str:
        x = self.omjer_napona
        if x < 1.0:
            return "dripping (voltage below critical, no jet)"
        if x < POVLACENJE_STOSCA:
            return "stable cone and jet"
        return "cone recedes into the needle, multiple jets possible"

    def struja_A(self) -> float:
        """Jet current. Scaling law of Fernández de la Mora and Loscertales (1994):
        I = f(ε)·(γ K Q / ε)^½, f(ε) ≈ min(18, 0.45 ε), multiplied by U/U_crit and the factor k_naboj."""
        if self.struja_nA is not None:
            return self.struja_nA * 1e-9
        eps = self.smjesa.permitivnost
        f = min(18.0, 0.45 * eps)
        I0 = f * math.sqrt(self.napetost * 1e-3 * self.vodljivost_S_m * self.protok_cm3_s * 1e-6 / eps)
        return self.k_naboj * I0 * max(self.napon_kV / self.kriticni_napon_kV(), 0.0)

    def gustoca_naboja_C_L(self) -> float:
        return self.struja_A() / (self.protok_cm3_s * 1e-3)

    def indeks_kondenzacije_vode(self) -> float:
        """Ratio of the partial pressure of water vapor in the air to the solvent vapor pressure.
        Larger values mean a higher risk of pores and a rough surface (cf. Zhang et al. 2020)."""
        return self.vlaznost * OTAPALA["water"].tlak_para_Pa(self.T) / max(self.smjesa.tlak_para_Pa(self.T), 1e-9)

    def parametri(self) -> np.ndarray:
        p = np.zeros(M.P_N)
        mu = self.viskoznost_P()
        p[M.P_E] = self.napon_kV * 1e3 / STATV / self.udaljenost_cm
        p[M.P_MU0] = mu
        p[M.P_G0] = mu / (self.relaksacija_ms * 1e-3)
        p[M.P_ALFA] = self.napetost
        p[M.P_RHO] = self.gustoca
        p[M.P_PHI0] = self.vol_udio_polimera
        p[M.P_B] = self.B_yarin; p[M.P_M] = self.m_yarin
        p[M.P_GRAV] = 981.0
        p[M.P_RHOA] = 1.204e-3 * 293.15 / self.T
        p[M.P_NUA] = 0.1516 * (self.T / 293.15) ** 1.75
        p[M.P_DIFF] = self.smjesa.difuzivnost(self.T)
        p[M.P_CSAT] = self.k_isparavanje * self.smjesa.zasicena_para(self.T)
        p[M.P_CSATW] = self.k_isparavanje * self.smjesa.zasicena_para(self.T, voda=True)
        p[M.P_CINF] = self.k_isparavanje * self.smjesa.para_u_okolini(self.T, self.vlaznost)
        p[M.P_RHOS] = self.smjesa.gustoca
        p[M.P_Q] = self.protok_cm3_s
        p[M.P_I] = self.struja_A() * STATC_PO_C
        p[M.P_LSTEP] = self.korak_perli_cm
        p[M.P_H] = self.udaljenost_cm
        p[M.P_A0] = self.a0_cm
        p[M.P_MOD] = 0.0 if self.nacin == "protok" else 1.0
        p[M.P_PAMP] = self.perturbacija_um * 1e-4
        p[M.P_POMEGA] = 2 * math.pi * self.perturbacija_Hz
        p[M.P_PHIMAX] = self.udio_polimera_suho
        p[M.P_GCAP] = 1e3
        p[M.P_SUM] = self.sum_brzine
        p[M.P_DTMAX] = 1e-6
        p[M.P_ISP] = 1.0 if self.isparavanje else 0.0
        p[M.P_ZRAK] = 1.0 if self.otpor_zraka else 0.0
        p[M.P_LREF] = self.profinjenje_cm
        p[M.P_GSOL] = self.modul_suhog_MPa * 1e7
        p[M.P_NMAXREF] = self.max_perli
        p[M.P_AC] = self.min_promjer_niti_nm * 0.5e-7
        p[M.P_KOTP] = self.k_otpor
        p[M.P_WDIV] = self.divergencija_polja
        p[M.P_R0] = self.polumjer_elektrode_cm
        return p

    def sazetak(self) -> dict:
        s = self.smjesa
        return {
            "solvent": s.opis(),
            "needle": f"G{int(round(self.igla_G))}",
            "needle inner diameter / mm": round(self.promjer_igle_mm, 3),
            "needle outer diameter / mm": round(self.vanjski_promjer_igle_mm, 3),
            "critical voltage / kV": round(self.kriticni_napon_kV(), 2),
            "regime": self.rezim(),
            "field / kV cm⁻¹": round(self.napon_kV / self.udaljenost_cm, 3),
            "current / nA": round(self.struja_A() * 1e9, 1),
            "charge density / C L⁻¹": round(self.gustoca_naboja_C_L(), 3),
            "viscosity at T / Pa·s": round(self.viskoznost_P() / 10, 3),
            "surface tension / mN m⁻¹": round(self.napetost, 1),
            "mixture permittivity": round(s.permitivnost, 1),
            "mixture dipole moment / D": round(s.dipol_D, 2),
            "mixture boiling point / °C": round(s.vreliste_C, 1),
            "solvent vapor pressure / kPa": round(s.tlak_para_Pa(self.T) / 1e3, 2),
            "vapor diffusivity / cm² s⁻¹": round(s.difuzivnost(self.T), 3),
            "water condensation index": round(self.indeks_kondenzacije_vode(), 2),
        }
