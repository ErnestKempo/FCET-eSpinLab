# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Plots: model/experiment comparison and contour plots of the response surface."""
from itertools import combinations
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
import numpy as np


def parity(model, oznaka: str, putanja: Path):
    pred = model.y - model.reziduali
    fig = Figure(figsize=(4.5, 4.5)); FigureCanvasAgg(fig)     # draws to a file, without a window
    ax = fig.subplots()
    ax.scatter(model.y, pred, s=28, color="#2a6f97", edgecolor="white", linewidth=0.6)
    lo = min(model.y.min(), pred.min()); hi = max(model.y.max(), pred.max())
    pad = 0.05 * (hi - lo)
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="#888", lw=1, ls="--")
    ax.set_xlabel(f"Experiment: {oznaka}")
    ax.set_ylabel(f"Model: {oznaka}")
    ax.set_title(f"R² = {model.r2:.3f}, predicted R² = {model.r2_pred:.3f}", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(putanja, dpi=150)


def konture(model, oznake_faktora: list[str], oznaka_odziva: str, putanja: Path):
    k = len(model.faktori)
    parovi = list(combinations(range(k), 2))
    fig = Figure(figsize=(4.2 * len(parovi), 3.8)); FigureCanvasAgg(fig)
    axes = fig.subplots(1, len(parovi), squeeze=False)
    X = model.dekodiraj(model.Xc)
    for ax, (i, j) in zip(axes[0], parovi):
        gi = np.linspace(model.xmin[i], model.xmax[i], 60)
        gj = np.linspace(model.xmin[j], model.xmax[j], 60)
        GI, GJ = np.meshgrid(gi, gj)
        tocke = np.tile(model.centar, (GI.size, 1))
        tocke[:, i] = GI.ravel(); tocke[:, j] = GJ.ravel()
        Z = model.predict(tocke).reshape(GI.shape)
        cs = ax.contourf(GI, GJ, Z, levels=14, cmap="viridis")
        ax.contour(GI, GJ, Z, levels=14, colors="white", linewidths=0.4, alpha=0.6)
        ax.scatter(X[:, i], X[:, j], s=12, c="white", edgecolor="black", linewidth=0.5)
        ax.set_xlabel(oznake_faktora[i]); ax.set_ylabel(oznake_faktora[j])
        fig.colorbar(cs, ax=ax, label=oznaka_odziva)
    fig.suptitle("Other factors at the centre of the studied range", fontsize=9)
    fig.tight_layout(); fig.savefig(putanja, dpi=150)
