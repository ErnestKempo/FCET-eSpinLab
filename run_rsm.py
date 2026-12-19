# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Fits the RSM model for all (or selected) data sets.

Options: --skup (data set), --bez-nula (without zeros), --alpha.

Examples:
    python run_rsm.py                      # all sets, all responses
    python run_rsm.py --skup pcl           # PCL only
    python run_rsm.py --bez-nula           # leave out the experiments without fibers (response = 0)
    python run_rsm.py --alpha 0.1          # elimination of non-significant terms (p > 0.1)

The results are saved in the folder rezultati/<skup>/.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works from Spyder, regardless of the working directory
from pathlib import Path

from rsm import DATASETS, QuadraticRSM
from rsm.plots import konture, parity

OUT = Path(__file__).resolve().parent / "rezultati"


def obradi(ds, bez_nula: bool, alpha):
    df = ds.load()
    faktori = list(ds.faktori)
    mapa = OUT / ds.key
    mapa.mkdir(parents=True, exist_ok=True)
    izvj = [f"# {ds.naziv}", f"Source: {ds.izvor}"]
    if ds.napomena:
        izvj.append(f"Note: {ds.napomena}")
    izvj.append("Factors: " + ", ".join(f"{chr(65 + i)} = {f}" for i, f in enumerate(faktori)))
    for odziv, oznaka in ds.odzivi.items():
        d = df[df[odziv] > 0] if bez_nula else df
        m = QuadraticRSM(faktori, odziv).fit(d, eliminacija_alpha=alpha)
        anova = m.anova()
        izvj += ["", f"## {odziv}", m.sazetak(), "Coded equation:", m.jednadzba(),
                 anova.to_string(index=False, float_format=lambda v: f"{v:.4g}")]
        opt = m.optimiraj("min", donja_granica_odziva=1.0)
        if opt:
            izvj.append("Smallest response with response > 1 cm (within the studied range): "
                        + ", ".join(f"{k} = {v:.3g}" for k, v in opt.items()))
        anova.to_csv(mapa / f"anova_{odziv}.csv", index=False)
        parity(m, oznaka, mapa / f"usporedba_{odziv}.png")
        konture(m, list(ds.faktori.values()), oznaka, mapa / f"konture_{odziv}.png")
    (mapa / "sazetak.md").write_text("\n".join(izvj), encoding="utf-8")
    print("\n".join(izvj), "\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skup", choices=list(DATASETS), nargs="*")
    ap.add_argument("--bez-nula", action="store_true")
    ap.add_argument("--alpha", type=float, default=None)
    a = ap.parse_args()
    for key in a.skup or DATASETS:
        obradi(DATASETS[key], a.bez_nula, a.alpha)


if __name__ == "__main__":
    main()
