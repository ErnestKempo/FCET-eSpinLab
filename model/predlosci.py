# FCET-eSpinLab: electrospinning simulation
# Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# Copyright (c) 2026 Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović
# SPDX-License-Identifier: MIT
# License: MIT; the full text is in the LICENSE file in the repository root.
"""Polymer/solvent systems, read from text files in the folder sustavi/.

One system = one .toml file. To add a system, copy sustavi/_novi_sustav_primjer.toml under a new name,
fill it in and start the program again; no code has to be changed. Files whose name starts with "_"
are not loaded (examples, drafts).

Sections of a file (all keys are described in sustavi/_novi_sustav_primjer.toml):
  naziv, redoslijed          name shown in the program and the position in the list
  [polimer]                  naziv, maseni_udio (0–1), gustoca_g_cm3
  [otapala]                  solvent name = volume part
  [nova_otapala.<name>]      a solvent that is not in the table of model/otapala.py
  [otopina]                  viskoznost_Pas, vodljivost_S_m, relaksacija_ms, napetost_mN_m, ...
  [okolina], [proces], [model]   any other field of Sustav (temperature, voltage, ...)
  [kalibracija]              calibrated factors (k_naboj, k_otpor, ...); kalibracija.py writes them here
  [izvor]                    quantity = "measured" / "estimated" / "literature" ...
  [pokusi]                   datoteka = CSV with the experiments used for calibration
"""
from __future__ import annotations

import dataclasses
import re
from dataclasses import dataclass, field
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:          # Python 3.10
    import tomli as tomllib

from .otapala import OTAPALA, Smjesa, novo_otapalo
from .sustav import Sustav

KORIJEN = Path(__file__).resolve().parent.parent
MAPA_SUSTAVA = KORIJEN / "sustavi"

_POLJA = {f.name for f in dataclasses.fields(Sustav)} - {"smjesa"}
_POLIMER = {"maseni_udio": "maseni_udio_polimera", "gustoca_g_cm3": "gustoca_polimera"}
_SLOBODNE_SEKCIJE = ("otopina", "okolina", "proces", "model", "kalibracija")
_SEKCIJE = {"naziv", "redoslijed", "opis", "polimer", "otapala", "nova_otapala", "izvor", "pokusi",
            *_SLOBODNE_SEKCIJE}
_NOVO_OTAPALO = {"smiles", "gustoca", "vreliste_C", "napetost", "viskoznost_mPas",
                 "dipol_D", "permitivnost", "p25_kPa", "M"}
_NOVO_OTAPALO_OBAVEZNO = ("smiles", "gustoca", "vreliste_C", "napetost", "viskoznost_mPas")
# Quantities that the model cannot estimate reliably; a warning is given unless they are marked as measured.
MJERITI = {"viskoznost_Pas": "solution viscosity (rheometer)",
           "vodljivost_S_m": "solution conductivity (conductivity meter)",
           "relaksacija_ms": "relaxation time (CaBER or calibration)"}
_IZMJERENO = ("meas", "izmj", "mjer", "calib", "kalibr")


class GreskaSustava(ValueError):
    """An error in a system file, with the file name in the message."""


@dataclass
class Zapis:
    """Everything read from one system file."""
    naziv: str
    putanja: Path | None
    parametri: dict                      # arguments of Sustav; "smjesa" is a dict {solvent: volume part}
    polimer: str = ""
    opis: str = ""
    redoslijed: float = 100.0
    izvor: dict = field(default_factory=dict)        # quantity -> origin of the value
    kalibracija: dict = field(default_factory=dict)
    pokusi: Path | None = None           # CSV with the experiments
    upozorenja: list = field(default_factory=list)

    @property
    def oznaka(self) -> str:
        """Short name: the file name without the extension."""
        return self.putanja.stem if self.putanja else self.naziv


def _greska(putanja, poruka):
    return GreskaSustava(f"{Path(putanja).name}: {poruka}")


def _broj(putanja, sekcija, kljuc, v):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise _greska(putanja, f"[{sekcija}] {kljuc} must be a number (got {v!r}).")
    return v


def _registriraj_otapala(putanja, podaci) -> list:
    """Enters the solvents from [nova_otapala.<name>] in the solvent table. Returns their names."""
    imena = []
    for ime, d in (podaci.get("nova_otapala") or {}).items():
        if not isinstance(d, dict):
            raise _greska(putanja, f"[nova_otapala.{ime}] must be a section with the solvent properties.")
        nepoznato = set(d) - _NOVO_OTAPALO - {"izvor"}
        if nepoznato:
            raise _greska(putanja, f"[nova_otapala.{ime}] unknown key(s): {', '.join(sorted(nepoznato))}. "
                                   f"Allowed: {', '.join(sorted(_NOVO_OTAPALO))}.")
        fale = [k for k in _NOVO_OTAPALO_OBAVEZNO if k not in d]
        if fale:
            raise _greska(putanja, f"[nova_otapala.{ime}] missing required: {', '.join(fale)}.")
        arg = {k: (v if k == "smiles" else _broj(putanja, f"nova_otapala.{ime}", k, v))
               for k, v in d.items() if k in _NOVO_OTAPALO}
        try:
            novo_otapalo(ime, **arg)
        except Exception as e:
            raise _greska(putanja, f"[nova_otapala.{ime}] {e}") from e
        imena.append(ime)
    return imena


def _zapis(putanja, podaci) -> Zapis:
    nepoznato = set(podaci) - _SEKCIJE
    if nepoznato:
        raise _greska(putanja, f"unknown section or key: {', '.join(sorted(nepoznato))}. "
                               f"Allowed: {', '.join(sorted(_SEKCIJE))}.")
    naziv = podaci.get("naziv")
    if not isinstance(naziv, str) or not naziv.strip():
        raise _greska(putanja, 'the line  naziv = "..."  (name of the system) is missing at the top of the file.')
    par, upoz = {}, []

    # --- solvents ---
    otapala = podaci.get("otapala")
    if not isinstance(otapala, dict) or not otapala:
        raise _greska(putanja, '[otapala] is missing; give at least one solvent, e.g.  "acetic acid" = 3')
    for ime, dio in otapala.items():
        if ime not in OTAPALA:
            raise _greska(putanja, f'[otapala] the solvent "{ime}" is not known. Known solvents: '
                                   f'{", ".join(OTAPALA)}. Describe a new one in [nova_otapala."{ime}"].')
        if _broj(putanja, "otapala", ime, dio) < 0:
            raise _greska(putanja, f"[otapala] the volume part of {ime} must not be negative.")
    if sum(otapala.values()) <= 0:
        raise _greska(putanja, "[otapala] the volume parts must not all be zero.")
    par["smjesa"] = dict(otapala)

    # --- polymer ---
    polimer = podaci.get("polimer")
    if not isinstance(polimer, dict):
        raise _greska(putanja, "[polimer] is missing (maseni_udio, gustoca_g_cm3).")
    nepoznato = set(polimer) - set(_POLIMER) - {"naziv"}
    if nepoznato:
        raise _greska(putanja, f"[polimer] unknown key(s): {', '.join(sorted(nepoznato))}. "
                               f"Allowed: naziv, {', '.join(_POLIMER)}.")
    for kljuc, atribut in _POLIMER.items():
        if kljuc not in polimer:
            raise _greska(putanja, f"[polimer] {kljuc} is required.")
        par[atribut] = _broj(putanja, "polimer", kljuc, polimer[kljuc])
    w = par["maseni_udio_polimera"]
    if not 0 < w < 1:
        raise _greska(putanja, f"[polimer] maseni_udio is a fraction between 0 and 1 (12 % is 0.12), got {w}.")
    if not 0.5 <= par["gustoca_polimera"] <= 3:
        raise _greska(putanja, f"[polimer] gustoca_g_cm3 = {par['gustoca_polimera']} does not look like g/cm³.")

    # --- the remaining sections: keys are the field names of Sustav ---
    for sekcija in _SLOBODNE_SEKCIJE:
        d = podaci.get(sekcija) or {}
        if not isinstance(d, dict):
            raise _greska(putanja, f"[{sekcija}] must be a section.")
        for kljuc, v in d.items():
            if kljuc not in _POLJA:
                slicno = [p for p in sorted(_POLJA) if kljuc.split("_")[0].lower() in p.lower()]
                raise _greska(putanja, f"[{sekcija}] unknown key {kljuc}."
                              + (f" Did you mean: {', '.join(slicno)}?" if slicno else "")
                              + " The keys are the field names of Sustav in model/sustav.py.")
            if kljuc != "nacin" and not isinstance(v, bool):
                _broj(putanja, sekcija, kljuc, v)
            par[kljuc] = v
    for kljuc in ("viskoznost_Pas", "vodljivost_S_m"):
        if kljuc not in par:
            raise _greska(putanja, f"[otopina] {kljuc} is required ({MJERITI[kljuc]}).")
        if par[kljuc] <= 0:
            raise _greska(putanja, f"[otopina] {kljuc} must be positive.")
    if par.get("vlaznost", 0.5) > 1:
        raise _greska(putanja, "[okolina] vlaznost is a fraction between 0 and 1 (45 % is 0.45).")

    # --- origin of the values and warnings ---
    izvor = {str(k): str(v) for k, v in (podaci.get("izvor") or {}).items()}
    if "relaksacija_ms" not in par:
        upoz.append(f"relaksacija_ms is not given: the default {Sustav.relaksacija_ms} ms is assumed "
                    "(the most uncertain parameter; measure it or calibrate).")
    for kljuc, opis in MJERITI.items():
        if kljuc in par and not izvor.get(kljuc, "").strip().lower().startswith(_IZMJERENO):
            upoz.append(f"{kljuc} = {par[kljuc]:g} is not marked as measured in [izvor]: {opis}.")
    for ime in otapala:
        procjene = [f"{k} {v}" for k, v in OTAPALA[ime].izvor.items() if str(v).startswith("P")]
        if procjene:
            upoz.append(f"solvent {ime}: estimated {', '.join(procjene)}.")
    kalibracija = dict(podaci.get("kalibracija") or {})
    if not kalibracija:
        upoz.append("no [kalibracija]: default calibration factors, results are qualitative.")

    pokusi = None
    p = podaci.get("pokusi") or {}
    if p:
        if set(p) != {"datoteka"} or not isinstance(p["datoteka"], str):
            raise _greska(putanja, '[pokusi] takes one line:  datoteka = "data/my_experiments.csv"')
        pokusi = Path(p["datoteka"])
        if not pokusi.is_absolute():
            kandidati = [Path(putanja).parent / pokusi, KORIJEN / pokusi]
            pokusi = next((k for k in kandidati if k.exists()), kandidati[-1])
        if not pokusi.exists():
            upoz.append(f"the experiments file {p['datoteka']} was not found.")

    try:                                # the values must give a working system
        s = Sustav(**(par | {"smjesa": Smjesa(par["smjesa"])}))
        s.parametri()
    except Exception as e:
        raise _greska(putanja, f"the system cannot be built from these values: {e}") from e

    return Zapis(naziv=naziv.strip(), putanja=Path(putanja), parametri=par,
                 polimer=str(polimer.get("naziv", "")), opis=str(podaci.get("opis", "")),
                 redoslijed=float(podaci.get("redoslijed", 100)), izvor=izvor,
                 kalibracija=kalibracija, pokusi=pokusi, upozorenja=upoz)


def _procitaj(putanja) -> dict:
    try:
        with open(putanja, "rb") as f:
            return tomllib.load(f)
    except tomllib.TOMLDecodeError as e:
        raise _greska(putanja, f"the file is not written correctly: {e}. Text values go in quotes, "
                               "decimal numbers use a point (0.15), and each key may appear only once.") from e


def ucitaj_datoteku(putanja, registriraj: bool = True) -> Zapis:
    """Reads one system file. With registriraj=True the system is entered in PREDLOSCI under its name."""
    putanja = Path(putanja)
    podaci = _procitaj(putanja)
    _registriraj_otapala(putanja, podaci)
    z = _zapis(putanja, podaci)
    if registriraj:
        ZAPISI[z.naziv] = z
        PREDLOSCI[z.naziv] = z.parametri
    return z


def ucitaj_sustave(mapa=None, strogo: bool = False) -> dict:
    """Reads all .toml files of the folder (default: sustavi/) into PREDLOSCI and ZAPISI.
    A file with an error is skipped and reported in GRESKE (with strogo=True the error is raised)."""
    mapa = Path(mapa) if mapa else MAPA_SUSTAVA
    PREDLOSCI.clear(); ZAPISI.clear(); GRESKE.clear()
    procitano = []
    for putanja in sorted(mapa.glob("*.toml")):
        if putanja.name.startswith("_"):
            continue
        try:                            # all new solvents first, so that any file can use them
            podaci = _procitaj(putanja)
            _registriraj_otapala(putanja, podaci)
            procitano.append((putanja, podaci))
        except GreskaSustava as e:
            if strogo:
                raise
            GRESKE[putanja.name] = str(e)
    zapisi = []
    for putanja, podaci in procitano:
        try:
            z = _zapis(putanja, podaci)
            if any(z.naziv == d.naziv for d in zapisi):
                raise _greska(putanja, f'the name "{z.naziv}" is already used by another file.')
            zapisi.append(z)
        except GreskaSustava as e:
            if strogo:
                raise
            GRESKE[putanja.name] = str(e)
    for z in sorted(zapisi, key=lambda z: (z.redoslijed, z.naziv)):
        ZAPISI[z.naziv] = z
        PREDLOSCI[z.naziv] = z.parametri
    return PREDLOSCI


def nadji(naziv) -> Zapis:
    """Finds a system by its name, by its file name (with or without .toml) or by the path of a file."""
    naziv = str(naziv)
    if naziv in ZAPISI:
        return ZAPISI[naziv]
    for z in ZAPISI.values():
        if z.putanja and naziv in (z.putanja.stem, z.putanja.name):
            return z
    p = Path(naziv)
    if p.suffix == ".toml":
        for kandidat in (p, MAPA_SUSTAVA / p):
            if kandidat.exists():
                return ucitaj_datoteku(kandidat)
    if naziv in PREDLOSCI:               # entered directly in PREDLOSCI by a script
        return Zapis(naziv=naziv, putanja=None, parametri=PREDLOSCI[naziv])
    dostupno = "\n".join(f"  {z.oznaka:28s} {z.naziv}" for z in ZAPISI.values())
    raise GreskaSustava(f'System "{naziv}" was not found. Available systems (file name, name):\n{dostupno}\n'
                   f"New systems are added as .toml files in {MAPA_SUSTAVA}.")


def napravi(naziv: str, **izmjene) -> Sustav:
    """Sustav for the system of the given name (or file name); izmjene override the values from the file."""
    d = dict(nadji(naziv).parametri)
    d["smjesa"] = Smjesa(d["smjesa"])
    d.update(izmjene)
    return Sustav(**d)


def upozorenja(naziv) -> list:
    return list(nadji(naziv).upozorenja)


def _toml_vrijednost(v) -> str:
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, (int, float)):
        return repr(float(v)) if isinstance(v, float) else str(v)
    return '"' + str(v).replace("\\", "\\\\").replace('"', '\\"') + '"'


def zapisi_kalibraciju(naziv, parametri: dict, napomena: str = "") -> Path:
    """Writes the calibrated factors into the [kalibracija] section of the system file; the rest of the
    file (including the comments) stays as it is. Existing keys of the section that are not in
    `parametri` are kept."""
    z = nadji(naziv)
    if z.putanja is None:
        raise GreskaSustava(f'The system "{naziv}" has no file to write to.')
    nepoznato = set(parametri) - _POLJA
    if nepoznato:
        raise GreskaSustava(f"Unknown parameter(s): {', '.join(sorted(nepoznato))}.")
    novo = dict(z.kalibracija) | dict(parametri)
    tekst = z.putanja.read_text(encoding="utf-8")
    # remove the old section: from its header to the next section header or the end of the file
    tekst = re.sub(r"(?ms)^[ \t]*\[kalibracija\][ \t]*(#[^\n]*)?\n.*?(?=^[ \t]*\[|\Z)", "", tekst).rstrip() + "\n"
    blok = ["", "[kalibracija]"]
    if napomena:
        blok += ["# " + red for red in napomena.splitlines()]
    blok += [f"{k} = {_toml_vrijednost(v)}" for k, v in novo.items()]
    z.putanja.write_text(tekst + "\n".join(blok) + "\n", encoding="utf-8")
    ucitaj_datoteku(z.putanja)
    return z.putanja


PREDLOSCI: dict = {}     # name -> arguments of Sustav
ZAPISI: dict = {}        # name -> Zapis (file, origin of the values, warnings)
GRESKE: dict = {}        # file name -> error message, for files that could not be loaded
ucitaj_sustave()
