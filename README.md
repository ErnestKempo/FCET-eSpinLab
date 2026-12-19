# FCET-eSpinLab

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25426975.svg)](https://doi.org/10.5281/zenodo.25426975)

**FCET-eSpinLab** is an electrospinning simulation developed at the University of Zagreb Faculty of Chemical
Engineering and Technology (FCET). It is a hybrid model: a statistical model (DoE/RSM, a replacement for
Design-Expert) plus a physical jet model
(the JETSPIN / Reneker–Yarin equations, written in Python) with an interactive visualization.

## Installation
```
git clone https://github.com/ErnestKempo/FCET-eSpinLab.git
cd FCET-eSpinLab
python -m pip install -r requirements.txt
```
Python 3.10 or newer is required. Numba compiles the model on the first run (about 20–40 s, then it is cached).
Without RDKit the program works, but without descriptors and with a coarser estimate of vapor diffusion.

## Quick start
```
python primjer.py
```
fits the response-surface model to the PCL experiments, simulates 30 ms of the jet for one of them, prints the
fiber diameter, arrival speed and mat diameter, and saves a picture to `rezultati/primjer.png`.

## Running
| Command | What it does |
|---|---|
| `python interaktivno.py` | Interactive simulation: Taylor cone, jet, fiber formation on the collector, sliders for all parameters |
| `python animacija.py --napon 16.8 --udaljenost 13 --protok 14 --igla 21` | Saves a video of the simulation (MP4, or GIF with `--izlaz name.gif`) without a window; `--slika` saves only the last frame |
| `python run_rsm.py` | DoE/RSM models for all sets of experiments (ANOVA, R², contours, optimum) |
| `python provjeri_sustave.py` | Lists the polymer/solvent systems read from `sustavi/`; with a file name it checks that file and prints what the model computes from it |
| `python kalibracija.py --sustav pcl_12_mravlja_octena` | Comparison of the physical model with the experiments and with RSM; `--mreza` calibrates and writes the result into the system file |
| `python primjer.py` | Minimal example of both models (see Quick start) |
| `python jetspin_ref.py` | Reference simulation with the original JETSPIN (Fortran, takes minutes); JETSPIN is not included, see `jetspin/README.md` |

## Adding a new polymer/solvent system
Every system is one text file in the folder `sustavi/`. The program reads all of them when it starts, so a new
system is added without touching the code:

1. Copy `sustavi/_novi_sustav_primjer.toml` under a new name without the leading `_`, for example
   `sustavi/kitozan_3_octena.toml`, and open it in any text editor (Notepad, Spyder). Every line is explained
   in the file itself.
2. Enter your values. Required: the name, the mass fraction and the density of the polymer, the solvents with
   their volume parts, and the viscosity and the conductivity of the solution. Text goes in "quotes" and
   decimal numbers use a point (`0.15`).
3. Check the file with `python provjeri_sustave.py kitozan_3_octena`. A mistake is reported with the section and
   the key, and the quantities the model derives (critical voltage, current, vapor pressure) are printed.
4. Start `python interaktivno.py`; the system is in the list. In the other scripts it is chosen with
   `--sustav kitozan_3_octena` (the file name) or with its full name.

| Section of the file | Content |
|---|---|
| `naziv`, `redoslijed` | name shown in the program; position in the list |
| `[polimer]` | `maseni_udio` (0–1), `gustoca_g_cm3`, optional `naziv` |
| `[otapala]` | solvent name = volume part, e.g. `"acetic acid" = 3` |
| `[nova_otapala."name"]` | a solvent that is not in the table: `smiles`, `gustoca`, `vreliste_C`, `napetost`, `viskoznost_mPas` (required); `dipol_D`, `permitivnost`, `p25_kPa` (estimated if left out) |
| `[otopina]` | `viskoznost_Pas`, `vodljivost_S_m` (required), `relaksacija_ms`, `napetost_mN_m`, `T_ref_C` |
| `[okolina]`, `[proces]`, `[model]` | optional starting values of any other field of `Sustav` (`temperatura_C`, `vlaznost`, `napon_kV`, `igla_G` ...) |
| `[izvor]` | where a value comes from: `"measured"`, `"estimated"`, `"literature"` |
| `[pokusi]` | `datoteka = "data/name.csv"`, the experiments used for calibration |
| `[kalibracija]` | calibrated factors (`k_naboj`, `k_otpor`, `k_isparavanje` ...); written by `kalibracija.py` |

The program prints a warning for a system whose viscosity, conductivity or relaxation time is not marked as
measured, whose new solvent has estimated properties, or which has not been calibrated. A file with a mistake is
skipped and reported, and the other systems still load. A blend of two polymers is entered as one effective
polymer (total mass fraction, mean density).

**Calibration of a new system.** Save the experiments as a CSV table with the columns `run`, `napon_kV`,
`udaljenost_cm`, `protok_1e-3_mL_min`, `sirina_cm`, `visina_cm` (optionally `igla_G`, `temperatura_C`,
`vlaznost_pct`, `maseni_udio_pct`; these are the column names of the sheet "3 Experiments" of the form in
`obrasci/`), name it in `[pokusi]`, and run
`python kalibracija.py --sustav kitozan_3_octena --mreza k_naboj=0.1,0.3,1 k_otpor=0.05,0.15`.
The best combination is written into `[kalibracija]` of the system file and is used from then on.

## A note on names
The code was developed in Croatian, so the file names, identifiers and command-line options are Croatian.
All comments, docstrings, messages and the user interface are in English. The most common terms:

| Croatian | English | Croatian | English |
|---|---|---|---|
| `napon` | voltage | `mlaz` | jet |
| `udaljenost` | distance (needle to collector) | `perla` | bead |
| `protok` | flow rate | `meta` | collector |
| `igla` | needle | `otapalo` / `smjesa` | solvent / mixture |
| `vlaznost` | humidity | `sustav` | system |
| `viskoznost` | viscosity | `predlozak` | template |
| `vodljivost` | conductivity | `isparavanje` | evaporation |
| `napetost` | surface tension | `kalibracija` | calibration |
| `relaksacija` | relaxation time | `rezultati` | results |
| `sirina` / `visina` / `povrsina` | width / height / area | `skup` | data set |
| `trajanje` / `vrijeme` | duration / time | `izlaz` / `slika` | output / frame |

## Recording the simulation as a video
- **In the interactive program:** the **Record video** button starts recording the whole window (jet, cone,
  collector, the printed quantities and the sliders), and the same button (**Stop recording**) saves the file.
  The duration of the recording is shown above the button, and the file name after saving. The video is saved
  to `rezultati/video/simulation_<date>_<time>.mp4`. You can change the sliders and the system while recording;
  nothing is recorded while the simulation is paused. The video has the aspect ratio that the window had at the
  start of the recording and is at least 1500 pixels wide, regardless of the screen.
- **From the console (Spyder):** `APLIKACIJA.snimi("experiment1.mp4")` and `APLIKACIJA.zaustavi_snimanje()`
  (a relative path is relative to the repository root).
- **Without a window:** `python animacija.py --trajanje-ms 60 --izlaz rezultati/experiment1.mp4` (the `--fps`
  option sets the number of frames per second).

MP4 needs ffmpeg; the `imageio-ffmpeg` package from `requirements.txt` brings it along, so nothing else has to be
installed on Windows (`pip install imageio-ffmpeg`). If there is no ffmpeg, a GIF is saved (in the interactive
program at most 250 frames). The video plays at 20 frames per second, so it can run faster than on screen.

## Choosing the needle (G8 to G30)
The needle is chosen by its gauge G: in the interactive program with the **Needle / G** slider (the inner
diameter is printed next to the gauge), in `animacija.py` with the option `--igla 18`, and in your own scripts
with `napravi(template, igla_G=18)`. The default is G21. The outer and inner diameters (regular wall) are in the
table `IGLE_MM` in `model/sustav.py`; for a thin-wall or non-standard needle enter the actual opening:
`napravi(template, unutarnji_promjer_igle_mm=0.60)`.

The inner diameter enters the critical voltage of the Taylor cone (a thicker needle needs a higher voltage: for
PCL about 11.8 kV for G8, 6.1 kV for G21, 3.9 kV for G30), and through the ratio U/U_crit the cone regime and the
jet current. The initial jet radius does not depend on the needle because the jet leaves from the tip of the cone.
For G8 to G12 the critical voltage is only indicative (the opening is so wide that the solution can drip even
without a field, which the model does not describe).

## Running from Spyder
1. **The packages must be installed in the Python that Spyder uses.** In the Spyder console type
   `%pip install -r <path to the repository>/requirements.txt`
   and then restart the console (Consoles > Restart kernel). If you use a standalone Spyder installation
   (not Anaconda), install the packages in your own Python/conda environment together with `spyder-kernels`
   and select it in Tools > Preferences > Python interpreter.
2. Open `interaktivno.py` and press **Run (F5)**. The script itself switches the display from the console to a
   separate window (Qt), because sliders do not work in "inline" figures. The first run takes 20–40 s (Numba
   compiles the model). If the window still does not open: Tools > Preferences > IPython console > Graphics >
   Backend: **Qt**, then Restart kernel.
3. The other scripts (`run_rsm.py`, `animacija.py`, `kalibracija.py`, `jetspin_ref.py`) are run the same way,
   with F5. They work from any working directory and save their results in the `rezultati/` folder next to the scripts.
4. Options such as `--napon 18 --udaljenost 15` are entered in Run > Configuration per file > Command line options,
   or in the console: `%run animacija.py --napon 18 --udaljenost 15`.
5. After `interaktivno.py` has been started, the application is available in the console as `APLIKACIJA`
   (e.g. `APLIKACIJA.sustav.sazetak()` returns the computed properties of the system).

## Structure
- `data/` – tables of experiments from the reports and the presentation (CSV)
- `rsm/` – quadratic response-surface models
- `model/otapala.py` – solvent properties: table + RDKit + mixing rules
- `model/sustav.py` – the whole system (process, solution, environment) and its translation into model parameters
- `model/mlaz.py` – jet model (Numba)
- `sustavi/` – polymer/solvent systems, one text file (TOML) each; `_novi_sustav_primjer.toml` is the example to copy
- `model/predlosci.py` – reads the system files; `provjeri_sustave.py` – checks them
- `vizualizacija/prikaz.py` – drawing; `vizualizacija/snimanje.py` – video recording; `interaktivno.py` – sliders; `animacija.py` – video without a window
- `jetspin/README.md` – how to get and build the original JETSPIN v1.22 for `jetspin_ref.py` (not included)
- `tests/` – automatic checks (`python -m pytest`); `primjer.py` – minimal example
- `obrasci/` – spreadsheet form for describing a new material and its experiments
- `LITERATURA.md` – literature overview and the reasoning behind the choice of parameters
- `dokumentacija/` – user manual (`User_manual`; Croatian: `hr/Korisnicki_prirucnik`) and description of the model

## The physical model in brief
The jet is a chain of beads connected by viscoelastic (Maxwell) elements. Forces: the electric field,
Coulomb repulsion of the charges in the jet, viscoelastic tension, surface tension, gravity and
air drag. The solvent evaporates (Yarin, Koombhongse, Reneker 2001), the viscosity rises and the fiber solidifies.

Extensions relative to JETSPIN:
1. **Flow rate and current**: volume enters the jet at the rate Q and charge at the current I, so the jet radius
   at the nozzle follows from the flow rate (JETSPIN uses a constant radius a0).
2. **Current from the solution properties**: I = k·f(ε)·(γKQ/ε)^½·U/U_crit (Fernández de la Mora and Loscertales 1994).
3. **Evaporation from the solvent properties**: vapor pressure from the boiling point and the tabulated pressure at 25 °C
   (Clausius–Clapeyron through two points), vapor diffusivity after Fuller, Raoult's law for mixtures; humidity acts on water.
4. **Solidification**: the dried fiber becomes an elastic solid and stops stretching.
5. **Transverse air drag** and the **needle–plate field** (spreading of the jet towards the collector).
6. **Taylor cone**: the critical voltage (Smith 1986) depends on the inner diameter of the needle (G8 to G30); below it there is no jet.
7. **Collector**: a bead that touches the collector is recorded in the mat, loses its charge (the collector is grounded) and stays pinned.
8. Numerics: Coulomb forces with multiple time steps, refinement and coarsening of the beads.

## What is computed, what is estimated, what you have to measure
| Quantity | Source |
|---|---|
| Molar mass, TPSA, logP, molar refractivity, HBD/HBA, diffusion volume | RDKit from SMILES (computed) |
| Boiling point, density, dipole moment, permittivity, surface tension, solvent viscosity | table in `otapala.py` (literature values, check before publication) |
| Vapor pressure, vapor diffusivity, mixture properties | estimate (Clausius–Clapeyron, Fuller, linear mixing rules) |
| Dipole moment and permittivity of a new solvent | estimate (Gasteiger charges + conformer; Onsager), poor for associated liquids |
| **Solution viscosity, conductivity, relaxation time** | **estimates for now; they need to be measured** (rheometer, conductivity meter, CaBER) |
| k_naboj, k_otpor, k_isparavanje, field divergence, air disturbance | calibration parameters |

RDKit does not give the boiling point or the experimental dipole moment. For a new solvent use
the section `[nova_otapala."name"]` of the system file (see "Adding a new polymer/solvent system"), or in your
own script `model.novo_otapalo(naziv, smiles, gustoca, vreliste_C, napetost, viskoznost_mPas)`
(name, SMILES, density, boiling point, surface tension, viscosity).

## Checks
Automatic tests: `python -m pip install pytest`, then `python -m pytest` in the repository root (about a minute).
They check that all system files load, the Taylor-cone threshold, that a jet reaches the collector with
reproducible results, and the RSM fits.

- RSM: for the Krhlanko 2025 set the same equation is obtained as in Design-Expert.
- The Python model in the mode `nacin="jetspin"` (uniform field, constant a0, no drag) on JETSPIN
  example 3 (PVP): arrival at the collector after ~12 ms (JETSPIN ~11 ms), deflection 2.4 cm (JETSPIN 3.9 cm),
  77 beads (JETSPIN 112). The agreement is approximate, not identical (different bead insertion).
- Critical voltage for PCL: about 6 kV; in the experiments at 8 kV fibers form only partially.

## Known limitations
- **The size of the mat on the collector is not quantitatively reliable.** Comparison with 20 PCL experiments
  (`python kalibracija.py --skup pcl`): the model gives a mat diameter of 2.5–11 cm, the experiments 8–24 cm
  (mean model/experiment ratio about 0.35), and the correlation with the measured values is practically zero.
  The model correctly gives an increase of the width with distance, but at a higher voltage its mat narrows
  (the jet flies faster), whereas in the experiments it widens. A small calibration grid (`k_naboj` 0.3–0.6,
  `k_otpor` 0.05–0.15) does not fix this (ratio at most 0.46). To predict the mat width use the RSM model; the
  physical model serves for understanding trends (viscosity, evaporation, humidity, solvent) and for visualization.
  The original JETSPIN without air drag gives ~24 cm, but with unrealistic speeds (hundreds of m/s).
- The fiber diameter (300–1100 nm) and the arrival speed (2–25 m/s) are in a realistic range, but have not been
  checked against SEM measurements.
- The shape of the Taylor cone in the display is schematic (it depends on U/U_crit); it is not solved from the balance of forces.
- Humidity in the model only slows the evaporation of water; moisture uptake and pore formation are not modelled
  (only a "water condensation index" is given).
- Some combinations (very strong charge, very slow drying) are computed noticeably more slowly.

## Results folder
The scripts write everything (figures, tables, videos) to `rezultati/`, which is created when needed and is not
part of the repository.

## How to cite
The program is archived on Zenodo. Cite it by the DOI of the version you used; version 1.0.0 is
https://doi.org/10.5281/zenodo.25426976, and https://doi.org/10.5281/zenodo.25426975 always points to the latest
version. Citation data are in `CITATION.cff` (GitHub shows them under "Cite this repository"). Please also cite JETSPIN
(Lauricella et al., Comput. Phys. Commun. 197 (2015) 227–238), whose equations the jet model follows. The supplied PCL experiments (`data/pcl.csv`) are published in
Dragun et al., Polymers 18 (2026) 1547, https://doi.org/10.3390/polym18121547; cite that paper when you use them.

## Authors and license
Authors: **Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović**.
Copyright (c) 2026 the authors.

Affiliations: University of Zagreb Faculty of Chemical Engineering and Technology (E. Meštrović, D. D. Dragun,
K. Krhlanko, M. Jović) and University of Zagreb Faculty of Textile Technology (I. Rezić Meštrović).

The contents of this repository are released under the MIT license; the full text is in the `LICENSE` file
(`Licence.txt` is an identical copy). The
code may be freely used, modified and shared provided the notice about the authors and the license is kept,
without any warranty.

The original JETSPIN (OSL-3.0) is a separate program by other authors and is not included; see `NOTICE.md`.

## Use of AI tools
The code and the documentation were developed with the assistance of Claude, an AI assistant made by Anthropic.
The authors specified the model, checked the code and the results, and are responsible for the content.
