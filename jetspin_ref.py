# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Reference simulation with the original JETSPIN (Fortran) for the same system as in the Python model.

Used to check the Python model; it takes minutes. JETSPIN uses a uniform field and
a constant jet radius a0, and has neither transverse air drag nor a needle–plate field.

Options: --predlozak (template), --napon (voltage, kV), --udaljenost (distance, cm),
--protok (flow rate, µL/min), --vrijeme-ms (simulated time, ms).

Example:
    python jetspin_ref.py --napon 16.8 --udaljenost 13 --protok 14 --vrijeme-ms 30
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works from Spyder, regardless of the working directory
import math
import platform
import re
import subprocess
from pathlib import Path

import numpy as np

from model import PREDLOSCI, napravi
from model.sustav import STATC_PO_C, STATV

KORIJEN = Path(__file__).resolve().parent


def izvrsna_datoteka() -> Path:
    if os.environ.get("JETSPIN_EXE"):
        return Path(os.environ["JETSPIN_EXE"])
    return KORIJEN / "jetspin" / "bin" / ("jetspin.exe" if platform.system() == "Windows" else "main.x")


def ulaz(s, vrijeme_s: float) -> str:
    a0 = s.a0_um * 1e-4
    mu = s.viskoznost_P()
    red = [
        "system 3", "integrator 2", "timestep 1.d-8", "print time 1.d-3",
        f"final time {vrijeme_s:.6e}", "seed 317", "print binary removed yes",
        "print list t x vn vc yz n lp rc", "printstat list t x vn vc yz n curn curc lp rc",
        "inserting yes", "removing yes", "gravity yes", "points 1",
        f"initial length {max(4 * a0, 0.02):.6e}",
        f"nozzle velocity {s.protok_cm3_s / (math.pi * a0 * a0):.10e}",
        "nozzle stress 0.d0", "yield stress 0.d0",
        f"nozzle cross {a0:.6e}",
        f"density mass {s.gustoca:.6e}",
        f"density charge {s.struja_A() * STATC_PO_C / s.protok_cm3_s:.6e}",
        f"viscosity {mu:.6e}",
        f"elastic modulus {mu / (s.relaksacija_ms * 1e-3):.6e}",
        f"collector distance {s.udaljenost_cm:.6e}",
        f"external potential {s.napon_kV * 1e3 / STATV:.10e}",
        f"surface tension {s.napetost:.6e}",
        "perturbation yes",
        f"perturbation frequency {2 * math.pi * s.perturbacija_Hz:.6e}",
        f"perturbation amplitude {s.perturbacija_um * 1e-4:.6e}",
        "finish",
    ]
    return "\n".join(red) + "\n"


def procitaj_perle(mapa: Path) -> np.ndarray:
    """bead.dat: beads that have landed on the collector. The record is dimensionless; the units
    of length and time are read from log.txt. Returns the columns t/s, x, y, z/cm, radius/cm."""
    log = (mapa / "log.txt").read_text(errors="replace")
    L = float(re.search(r"Length unit\s*=\s*([\d.E+-]+)", log).group(1))
    T = float(re.search(r"Time unit\s*=\s*([\d.E+-]+)", log).group(1))
    raw = (mapa / "bead.dat").read_bytes()
    redovi, i = [], 0
    while i + 4 <= len(raw):                      # Fortran record: [n][n bytes][n]
        n = int.from_bytes(raw[i:i + 4], "little")
        if n >= 52:
            v = np.frombuffer(raw[i + 4:i + 56], dtype="<f4")
            redovi.append([v[0] * T, v[1] * L, v[2] * L, v[3] * L, v[11] * L])
        i += 8 + n
    return np.array(redovi) if redovi else np.zeros((0, 5))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--predlozak", "--sustav", default=next(iter(PREDLOSCI)),
                    help="name of the system or the name of its file in sustavi/ (default: %(default)s)")
    ap.add_argument("--napon", type=float, default=16.8)
    ap.add_argument("--udaljenost", type=float, default=13.0)
    ap.add_argument("--protok", type=float, default=14.0)
    ap.add_argument("--vrijeme-ms", type=float, default=30.0)
    a = ap.parse_args()
    s = napravi(a.predlozak, napon_kV=a.napon, udaljenost_cm=a.udaljenost, protok_uL_min=a.protok)
    mapa = KORIJEN / "rezultati" / "jetspin_ref"
    mapa.mkdir(parents=True, exist_ok=True)
    (mapa / "input.dat").write_text(ulaz(s, a.vrijeme_ms * 1e-3))
    exe = izvrsna_datoteka()
    if not exe.exists():
        raise SystemExit(f"No JETSPIN executable: {exe} (see jetspin/README.md or set JETSPIN_EXE).")
    for stari in ("bead.dat", "statout.dat"):
        (mapa / stari).unlink(missing_ok=True)
    with open(mapa / "log.txt", "w") as log:
        kod = subprocess.run([str(exe)], cwd=mapa, stdout=log, stderr=subprocess.STDOUT).returncode
    tekst = (mapa / "log.txt").read_text(errors="replace")
    if kod != 0 or "Program closed correctly" not in tekst or not (mapa / "bead.dat").exists():
        raise SystemExit(f"JETSPIN did not finish cleanly (return code {kod}). See {mapa / 'log.txt'}.")
    d = procitaj_perle(mapa)
    if len(d) < 5:
        print("Too few beads on the collector; increase --vrijeme-ms. The output is in", mapa)
        return
    r = np.hypot(d[:, 2], d[:, 3])
    print(f"JETSPIN: {len(d)} beads on the collector, first contact {d[0, 0] * 1e3:.1f} ms, "
          f"mat diameter (95 %) {2 * np.percentile(r, 95):.1f} cm, "
          f"wet jet diameter at the collector {2e4 * np.median(d[:, 4]):.2f} µm")


if __name__ == "__main__":
    main()
