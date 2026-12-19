# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Minimal example (primjer = example): one command that exercises both parts of the program.

    python primjer.py

1. Fits the response-surface model to the PCL experiments and prints its equation.
2. Simulates 30 ms of the jet for one of those experiments (16.8 kV, 13 cm, 14 µL/min)
   and prints the fiber diameter, the arrival speed and the mat diameter.
3. Saves a picture of the jet and the collector to rezultati/primjer.png.

It takes about a minute on the first run (Numba compiles the model) and a few seconds afterwards.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

from model import mlaz as M
from model import napravi
from rsm import DATASETS, QuadraticRSM
from vizualizacija.prikaz import Prikaz

SUSTAV = "pcl_12_mravlja_octena"
UVJETI = dict(napon_kV=16.8, udaljenost_cm=13.0, protok_uL_min=14.0)


def main():
    ds = DATASETS["pcl"]
    rsm = QuadraticRSM(list(ds.faktori), "sirina_cm").fit(ds.load())
    print("1. Response-surface model,", ds.naziv)
    print("  ", rsm.sazetak())
    print("  ", rsm.jednadzba())

    s = napravi(SUSTAV, **UVJETI)
    print(f"\n2. Jet model, {s.napon_kV} kV, {s.udaljenost_cm} cm, {UVJETI['protok_uL_min']} µL/min")
    print(f"   critical voltage {s.kriticni_napon_kV():.1f} kV, jet current {s.struja_A() * 1e9:.0f} nA")
    fig = Figure(figsize=(13, 7.2), dpi=80)
    FigureCanvasAgg(fig)
    pr = Prikaz(s, fig=fig, ms_po_slici=0.5, max_koraka_po_slici=10_000_000)
    for _ in range(60):                                   # 60 x 0.5 ms = 30 ms
        pr.mlaz.napreduj(0.5e-3)
    d = pr.mlaz.depozit()
    st = M.statistika_depozita(d[len(d) // 4:])
    print(f"   {len(d)} beads on the collector: fiber diameter {st['promjer_niti_nm']:.0f} nm, "
          f"arrival speed {st['brzina_m_s']:.1f} m/s, mat diameter {st['promjer_sloja_cm']:.1f} cm")

    izlaz = Path(__file__).resolve().parent / "rezultati" / "primjer.png"
    izlaz.parent.mkdir(parents=True, exist_ok=True)
    pr.nacrtaj()
    fig.savefig(izlaz, dpi=110)
    print("\n3. Saved:", izlaz)


if __name__ == "__main__":
    main()
