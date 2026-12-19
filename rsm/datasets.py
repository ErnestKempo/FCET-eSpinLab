# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Definitions of the data sets from the DoE experiments (extracted from the reports and presentations).

Each set has a list of factors (inputs) and responses (outputs). The factors are coded
to the interval [-1, 1] according to the min/max values in the table, as in Design-Expert.
"""
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

DATA_DIR = Path(__file__).resolve().parent.parent / "data"


@dataclass
class Dataset:
    key: str
    naziv: str
    datoteka: str
    faktori: dict  # column -> plot label
    odzivi: dict   # column -> plot label
    napomena: str = ""
    izvor: str = ""

    def load(self) -> pd.DataFrame:
        return pd.read_csv(DATA_DIR / self.datoteka)


DATASETS = {
    "pcl": Dataset(
        key="pcl",
        naziv="PCL 12 % (formic : acetic acid 1:1), CCD",
        datoteka="pcl.csv",
        faktori={"napon_kV": "Voltage / kV",
                 "udaljenost_cm": "Distance / cm",
                 "protok_1e-3_mL_min": "Flow rate / 10⁻³ mL/min"},
        odzivi={"sirina_cm": "Width / cm", "visina_cm": "Height / cm"},
        izvor="KIV report by Blažek, Kuzman, Popović, Table 4; published in Dragun et al., "
              "Polymers 18 (2026) 1547, https://doi.org/10.3390/polym18121547",
    ),
    "pcl_zelatina": Dataset(
        key="pcl_zelatina",
        naziv="PCL 12 % + gelatin 8 %, CCD",
        datoteka="pcl_zelatina.csv",
        faktori={"napon_kV": "Voltage / kV",
                 "udaljenost_cm": "Distance / cm",
                 "protok_1e-3_mL_min": "Flow rate / 10⁻³ mL/min"},
        odzivi={"sirina_cm": "Width / cm", "visina_cm": "Height / cm",
                "povrsina_cm2": "Area / cm²"},
        izvor="KIV report by Blažek, Kuzman, Popović, Table 5",
    ),
    "zelatina": Dataset(
        key="zelatina",
        naziv="Gelatin, Box–Behnken",
        datoteka="zelatina.csv",
        faktori={"napon_kV": "Voltage / kV",
                 "udaljenost_cm": "Distance / cm",
                 "protok_raw": "Flow rate (unit unclear)",
                 "maseni_udio_pct": "Mass fraction / %"},
        odzivi={"sirina_cm": "Width / cm", "visina_cm": "Height / cm",
                "povrsina_cm2": "Area / cm²"},
        napomena="The flow rate in the table is 1–2, while the header says ×10⁻³ mL/min; the unit needs to be checked.",
        izvor="KIV report by Blažek, Kuzman, Popović, Table 6",
    ),
    "krhlanko_2025": Dataset(
        key="krhlanko_2025",
        naziv="Krhlanko, Jarak, Artuković (April 2025), 20 preliminary experiments",
        datoteka="krhlanko_2025.csv",
        faktori={"napon_kV": "Voltage / kV",
                 "igla_G": "Needle / G",
                 "protok_1e-3_mL_min": "Flow rate / 10⁻³ mL/min"},
        odzivi={"visina_cm": "Height / cm", "sirina_cm": "Width / cm"},
        izvor="Presentation by Krhlanko, Jarak, Artuković, 22 April 2025.",
    ),
}
