# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Checks the polymer/solvent system files in the folder sustavi/ and prints what the model computes from them.

Use it after writing or changing a system file, before starting the simulation: it reports mistakes in the file
(with the name of the section and of the key), lists the values that are only estimated, and prints the derived
quantities (critical voltage, current, vapor pressure ...), so that an implausible entry is noticed at once.

Examples:
    python provjeri_sustave.py                        # short list of all systems
    python provjeri_sustave.py kitozan_3_octena       # details of one system (name or file name)
    python provjeri_sustave.py sustavi/_novi_sustav_primjer.toml
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works from Spyder, regardless of the working directory

from model import GRESKE, MAPA_SUSTAVA, ZAPISI, GreskaSustava, nadji, napravi


def detalji(z):
    s = napravi(z.naziv)
    print(f"\n{z.naziv}")
    print(f"  file: {z.putanja}")
    if z.polimer:
        print(f"  polymer: {z.polimer}")
    print("  entered values:")
    for k, v in z.parametri.items():
        if k == "smjesa":
            v = ", ".join(f"{ime} {dio:g}" for ime, dio in v.items()) + " (volume parts)"
        izvor = z.izvor.get(k)
        print(f"    {k:24s} {v}" + (f"   [{izvor}]" if izvor else ""))
    print("  computed by the model:")
    for k, v in s.sazetak().items():
        print(f"    {k:32s} {v}")
    if z.pokusi:
        print(f"  experiments for calibration: {z.pokusi}")
    for u in z.upozorenja:
        print("  ! " + u)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    print(f"Folder with the systems: {MAPA_SUSTAVA}")
    for greska in GRESKE.values():
        print("ERROR  " + greska)
    if argv:
        for naziv in argv:
            try:
                detalji(nadji(naziv))
            except GreskaSustava as e:
                print("\nERROR  " + str(e))
                return 1
        return 0
    print(f"\n{'file':30s} {'system':46s} U_crit/kV  warnings")
    for z in ZAPISI.values():
        print(f"{z.oznaka:30s} {z.naziv:46s} {napravi(z.naziv).kriticni_napon_kV():8.1f}  {len(z.upozorenja)}")
    print("\nDetails of one system:  python provjeri_sustave.py <file name>")
    return 1 if GRESKE else 0


if __name__ == "__main__":
    kod = main()
    if kod:                 # sys.exit(0) would only clutter the Spyder console
        sys.exit(kod)
