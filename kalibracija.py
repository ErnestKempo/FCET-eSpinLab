# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Comparison of the physical model with the DoE experiments and calibration of the free parameters.

For each experiment (voltage, distance, flow rate) the jet is simulated and the mat diameter
on the collector (95 % of the fibers) is computed. It is compared with the measured width/height and with
the RSM model. The parameters that cannot be measured directly are calibrated (given as a grid of values):
  k_naboj (charge), k_otpor (drag), k_isparavanje (evaporation), divergencija_polja (field divergence),
  sum_brzine (velocity noise).

The system and its experiments are taken from a file in sustavi/: the section [pokusi] names the CSV table
(columns run, napon_kV, udaljenost_cm, protok_1e-3_mL_min, sirina_cm, visina_cm; optionally igla_G,
temperatura_C, vlaznost_pct, maseni_udio_pct). With --mreza the best combination is written into the section
[kalibracija] of the system file, so every later simulation of that system uses it (--ne-zapisuj prevents this).

Options: --sustav (system: name or file name), --skup (older way: name of the data set), --trajanje-ms
(simulated time), --procesi (processes), --mreza (grid), --ne-zapisuj (do not write to the system file).

Examples:
    python kalibracija.py --sustav pcl_12_mravlja_octena       # comparison only, parameters from the file
    python kalibracija.py --sustav pcl_12_mravlja_octena --mreza k_naboj=0.1,0.3,1 k_otpor=0.05,0.15
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works from Spyder, regardless of the working directory
import itertools
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from model import ZAPISI, GreskaSustava, Mlaz, nadji, napravi, zapisi_kalibraciju
from model import mlaz as M
from rsm import DATASETS, QuadraticRSM

OUT = Path(__file__).resolve().parent / "rezultati" / "kalibracija"
PROTOK = "protok_1e-3_mL_min"
OBAVEZNI_STUPCI = ("run", "napon_kV", "udaljenost_cm", PROTOK, "sirina_cm", "visina_cm")
PO_POKUSU = {"igla_G": ("igla_G", 1), "temperatura_C": ("temperatura_C", 1.0),
             "vlaznost_pct": ("vlaznost", 0.01), "maseni_udio_pct": ("maseni_udio_polimera", 0.01)}
MAX_KORAKA = 3_000_000    # upper limit on the number of steps per simulation (reproducible, independent of computer speed)


def simuliraj(args):
    sustav, red, izmjene, trajanje = args
    uvjeti = dict(napon_kV=red["napon_kV"], udaljenost_cm=red["udaljenost_cm"], protok_uL_min=red[PROTOK])
    for stupac, (atribut, faktor) in PO_POKUSU.items():     # optional columns: conditions of a single experiment
        v = red.get(stupac)
        if v is not None and not (isinstance(v, float) and np.isnan(v)):
            uvjeti[atribut] = int(round(v)) if atribut == "igla_G" else float(v) * faktor
    s = napravi(sustav, **(uvjeti | izmjene))
    rez = {"run": int(red["run"]), "U_krit_kV": s.kriticni_napon_kV()}
    if not s.ima_mlaz:
        return rez | {"promjer_sloja_cm": 0.0}          # model: no jet
    m = Mlaz(s.parametri())
    koraka = 0
    while m.t < trajanje and koraka < MAX_KORAKA:
        koraka += m.napreduj(1e-3, 200_000)
    rez["simulirano_ms"] = m.t * 1e3
    if m.t < trajanje:                                   # simulation too slow: not compared
        return rez | {"promjer_sloja_cm": np.nan}
    d = m.depozit()
    d = d[len(d) // 4:]                                # skip the initial transient
    if len(d) < 10:
        return rez | {"promjer_sloja_cm": np.nan}
    st = M.statistika_depozita(d)
    return rez | {k: st[k] for k in ("promjer_sloja_cm", "promjer_niti_nm", "brzina_m_s", "udio_polimera_na_meti")}


def usporedi(sustav, izmjene, trajanje, procesi, df):
    zadaci = [(sustav, r, izmjene, trajanje) for r in df.to_dict("records")]
    try:
        if procesi <= 1:
            raise RuntimeError
        with ProcessPoolExecutor(procesi) as ex:
            rezultati = list(ex.map(simuliraj, zadaci))
    except Exception as e:      # e.g. a console in which parallel processes do not work: compute sequentially
        if procesi > 1:
            print(f"Parallel computation failed ({type(e).__name__}); continuing with a single process.", flush=True)
        rezultati = [simuliraj(z) for z in zadaci]
    sim = pd.DataFrame(rezultati)
    tab = df.merge(sim, on="run")
    tab["izmjereno_cm"] = 0.5 * (tab["sirina_cm"] + tab["visina_cm"])
    ok = tab["promjer_sloja_cm"].notna()
    x, y = tab.loc[ok, "promjer_sloja_cm"], tab.loc[ok, "izmjereno_cm"]
    potpuno = bool(ok.all())
    stat = {
        "n": int(ok.sum()),
        "neuspjelih": int((~ok).sum()),
        "korelacija": float(np.corrcoef(x, y)[0, 1]) if ok.sum() > 2 else np.nan,
        "srednji_omjer_model_pokus": float(np.mean(x[y > 0] / y[y > 0])) if (y > 0).any() else np.nan,
        # a combination in which some simulation gave no result cannot be the best
        "RMSE_cm": float(np.sqrt(np.mean((x - y) ** 2))) if potpuno else np.inf,
    }
    return tab, stat


def odaberi(a):
    """(Zapis of the system, table of experiments, RSM factors, name of the results folder)."""
    if a.sustav:
        try:
            z = nadji(a.sustav)
        except GreskaSustava as e:
            raise SystemExit(str(e))
    else:                                   # older way: the system whose [pokusi] file is data/<skup>.csv
        z = next((z for z in ZAPISI.values() if z.pokusi and z.pokusi.stem == a.skup), None)
        if z is None:
            raise SystemExit(f'No system file has [pokusi] datoteka = "data/{a.skup}.csv". Use --sustav.')
    if z.pokusi is None or not z.pokusi.exists():
        raise SystemExit(f'The system "{z.naziv}" has no table of experiments. Add to {z.putanja.name}:\n'
                         '[pokusi]\ndatoteka = "data/my_experiments.csv"')
    df = pd.read_csv(z.pokusi)
    fale = [c for c in OBAVEZNI_STUPCI if c not in df.columns]
    if fale:
        raise SystemExit(f"{z.pokusi.name}: missing column(s) {', '.join(fale)}. "
                         f"Required: {', '.join(OBAVEZNI_STUPCI)}.")
    ds = DATASETS.get(z.pokusi.stem)
    faktori = list(ds.faktori) if ds else [c for c in ("napon_kV", "udaljenost_cm", PROTOK) if df[c].nunique() > 2]
    return z, df, faktori, (z.pokusi.stem if ds else z.oznaka)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sustav", help="name of the system or the name of its file in sustavi/")
    ap.add_argument("--skup", default="pcl", help="name of the data set (used when --sustav is not given)")
    ap.add_argument("--trajanje-ms", type=float, default=60.0)
    ap.add_argument("--procesi", type=int, default=4)
    ap.add_argument("--mreza", nargs="*", default=[], help="e.g. k_naboj=0.1,0.3 k_otpor=0.05,0.15")
    ap.add_argument("--ne-zapisuj", action="store_true",
                    help="do not write the best parameters into the system file")
    a = ap.parse_args()
    z, df, faktori, ime = odaberi(a)
    print(f"System: {z.naziv}   experiments: {z.pokusi.name} ({len(df)})", flush=True)
    mreza = {k: [float(v) for v in vals.split(",")] for k, vals in (m.split("=") for m in a.mreza)}
    kombinacije = [dict(zip(mreza, v)) for v in itertools.product(*mreza.values())] or [{}]
    mapa = OUT / ime
    mapa.mkdir(parents=True, exist_ok=True)
    zapis, najbolje = [], None
    for izm in kombinacije:
        tab, stat = usporedi(z.naziv, izm, a.trajanje_ms * 1e-3, a.procesi, df)
        zapis.append(izm | stat)
        print(izm or "parameters from the system file", stat, flush=True)
        if najbolje is None or stat["RMSE_cm"] < najbolje[1]["RMSE_cm"]:
            najbolje = (izm, stat, tab)
    izm, stat, tab = najbolje
    try:                                    # RSM for comparison; needs enough experiments for a quadratic model
        for odz in ("sirina_cm", "visina_cm"):
            tab[odz + "_rsm"] = QuadraticRSM(faktori, odz).fit(df).predict(tab[faktori].to_numpy(float))
    except Exception as e:
        print(f"RSM comparison skipped ({type(e).__name__}: {e})")
    tab.to_csv(mapa / "usporedba.csv", index=False)
    pd.DataFrame(zapis).to_csv(mapa / "mreza.csv", index=False)
    (mapa / "parametri.json").write_text(json.dumps({"sustav": z.naziv, "parametri": izm, "statistika": stat}, indent=2))
    if izm and not a.ne_zapisuj:
        if np.isfinite(stat["RMSE_cm"]):
            napomena = (f"Written by kalibracija.py from {z.pokusi.name}: n = {stat['n']}, "
                        f"RMSE = {stat['RMSE_cm']:.1f} cm, correlation = {stat['korelacija']:.2f}.")
            print("Written to", zapisi_kalibraciju(z.naziv, izm, napomena))
        else:
            print("Nothing written to the system file: no combination gave a result for all experiments.")
    print("\nBest parameters:", izm or "default", stat)
    stupci = [c for c in ("run", "napon_kV", "udaljenost_cm", PROTOK, "izmjereno_cm", "sirina_cm_rsm",
                          "promjer_sloja_cm", "promjer_niti_nm", "brzina_m_s") if c in tab.columns]
    print(tab[stupci].to_string(index=False, float_format=lambda v: f"{v:.1f}"))


if __name__ == "__main__":
    main()
