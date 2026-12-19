# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Saves the simulation to a video (MP4) or GIF, without a window. The format is set by the file extension
in --izlaz; if ffmpeg is not available (pip install imageio-ffmpeg), a GIF is saved instead of an MP4.

Options: --predlozak or --sustav (system: name or file name in sustavi/), --napon (voltage), --udaljenost (distance), --protok (flow rate),
--igla (needle), --temperatura (temperature), --vlaznost (humidity), --trajanje-ms (duration),
--ms-po-slici (ms per frame), --izlaz (output), --slika (still image).

Examples:
    python animacija.py --napon 16.8 --udaljenost 13 --protok 14 --trajanje-ms 60
    python animacija.py --predlozak "Gelatin 16 %, acetic acid:water 3:1" --vlaznost 0.7 --izlaz gelatin.mp4
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works from Spyder, regardless of the working directory
from pathlib import Path

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.animation import FuncAnimation

from model import PREDLOSCI, GreskaSustava, nadji, napravi
from model.sustav import IGLA_G_MAX, IGLA_G_MIN
from vizualizacija.prikaz import Prikaz
from vizualizacija.snimanje import napravi_pisac


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--predlozak", "--sustav", default=next(iter(PREDLOSCI)),
                    help="name of the system or the name of its file in sustavi/ (default: %(default)s)")
    ap.add_argument("--napon", type=float, default=None, help="default 16.8 or the value in the system file; kV")
    ap.add_argument("--udaljenost", type=float, default=None, help="default 13.0 or the value in the system file; cm")
    ap.add_argument("--protok", type=float, default=None, help="default 14.0 or the value in the system file; µL/min = 10⁻³ mL/min")
    ap.add_argument("--igla", type=int, default=None, choices=range(IGLA_G_MIN, IGLA_G_MAX + 1), metavar="G",
                    help=f"needle gauge, {IGLA_G_MIN} to {IGLA_G_MAX} (default 21 or the value in the system file)")
    ap.add_argument("--temperatura", type=float, default=None, help="default 22.0 or the value in the system file; °C")
    ap.add_argument("--vlaznost", type=float, default=None, help="default 0.45 or the value in the system file; 0–1")
    ap.add_argument("--trajanje-ms", type=float, default=60.0, help="simulated time")
    ap.add_argument("--ms-po-slici", type=float, default=0.5)
    ap.add_argument("--izlaz", default="rezultati/animacija.mp4", help=".mp4 or .gif file")
    ap.add_argument("--fps", type=int, default=20, help="frames per second in the video")
    ap.add_argument("--slika", action="store_true", help="save only the last frame (PNG)")
    a = ap.parse_args()
    # an option given on the command line wins; otherwise the value from the system file; otherwise the default
    zadano = dict(napon_kV=16.8, udaljenost_cm=13.0, protok_uL_min=14.0, igla_G=21, temperatura_C=22.0, vlaznost=0.45)
    opcije = dict(napon_kV=a.napon, udaljenost_cm=a.udaljenost, protok_uL_min=a.protok, igla_G=a.igla,
                  temperatura_C=a.temperatura, vlaznost=a.vlaznost)
    try:
        zapis = nadji(a.predlozak)
    except GreskaSustava as e:
        raise SystemExit(str(e))
    s = napravi(zapis.naziv, **{k: (v if v is not None else zapis.parametri.get(k, zadano[k]))
                                for k, v in opcije.items()})
    print("System:", zapis.naziv)
    for u in zapis.upozorenja:
        print("  !", u)
    fig = Figure(figsize=(13, 7.2), dpi=80)     # drawn to a file, without a window and without changing the display in Spyder
    FigureCanvasAgg(fig)
    pr = Prikaz(s, fig=fig, ms_po_slici=a.ms_po_slici, max_koraka_po_slici=10_000_000)
    n = int(a.trajanje_ms / a.ms_po_slici)
    izlaz = Path(a.izlaz)
    if not izlaz.is_absolute():
        izlaz = Path(__file__).resolve().parent / izlaz
    izlaz.parent.mkdir(parents=True, exist_ok=True)
    if a.slika:
        for _ in range(n):
            pr.mlaz.napreduj(a.ms_po_slici * 1e-3)
        pr.nacrtaj()
        fig.savefig(izlaz.with_suffix(".png"), dpi=110)
        print("Saved:", izlaz.with_suffix(".png"))
        return
    anim = FuncAnimation(fig, lambda i: pr.korak(), frames=n, interval=50)
    pisac, izlaz = napravi_pisac(izlaz, fps=a.fps)
    anim.save(izlaz, writer=pisac)
    print("Saved:", izlaz)


if __name__ == "__main__":
    main()
