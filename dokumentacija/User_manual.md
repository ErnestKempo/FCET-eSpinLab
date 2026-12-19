---
title: "FCET-eSpinLab: Electrospinning Simulation"
subtitle: "User Manual"
author: "Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović"
date: "Document version 1.0, 19 December 2026"
lang: en
---

# Document information

| | |
|---|---|
| Product | FCET-eSpinLab (the repository folder) |
| Document | User Manual |
| Document version | 1.0 |
| Date of issue | 19 December 2026 |
| Applies to | the program as distributed on 19 December 2026 |
| Authors of the program | Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović |
| License | MIT. The original JETSPIN v1.22 (OSL-3.0) is not included |
| Related documents | `README.md` (short overview); `dokumentacija/Electrospinning_model_description` (mathematics and physics of the model); `LITERATURA.md` (literature and choice of parameters) |

**Revision history**

| Version | Date | Change |
|---|---|---|
| 1.0 | 19 December 2026 | First issue. |

# 1. About this manual

## 1.1 Purpose and scope

This manual explains how to install and operate the FCET-eSpinLab program: how to run the interactive simulation, record it, describe a new polymer/solvent system, fit statistical models to experimental data, and compare the physical model with experiments. It describes what the user does and what the program shows in response.

The equations of the model, their derivation and their origin are outside the scope of this manual. They are given in the document *Electrospinning model description* in the folder `dokumentacija/`.

## 1.2 Intended readers

The manual is written for researchers and students who work with electrospinning in the laboratory. No programming knowledge is required to use the interactive simulation or to add a new system. Readers are expected to know how to open a command window or the Spyder development environment and how to edit a text file. Sections 9 to 11 assume familiarity with design of experiments and regression.

## 1.3 Conventions used in this manual

| Convention | Meaning |
|---|---|
| `monospace` | text typed by the user or printed by the program; names of files, folders and options |
| **Bold** | a label that appears in the program window (a button, a slider, a title) |
| `<name>` | a placeholder that the user replaces with an actual value |
| **Note** | additional information that helps to understand a step |
| **Caution** | information that prevents a wrong result or the loss of data |

Commands are written as they are typed in a command window opened in the program folder (the root of the repository). In Spyder the same command is entered as `%run` followed by the script name and its options (section 4.3).

Decimal numbers are written with a decimal point in all files and options of the program, regardless of the regional settings of the computer.

## 1.4 Language of the program

The user interface, the messages and the comments in the code are in English. The program was developed in Croatian, so the names of the files, folders, command-line options and keys in the system files are Croatian. They must be typed exactly as shown. Section 16 lists them with their English meaning.

# 2. Overview of the program

## 2.1 What the program does

FCET-eSpinLab combines two models of the electrospinning process.

1. **The physical jet model** computes the motion of the charged jet from the needle to the collector. The jet is represented as a chain of beads connected by viscoelastic elements and acted on by the electric field, the repulsion of charges, surface tension, gravity and air drag, while the solvent evaporates and the fiber solidifies. The model follows the equations of Reneker and Yarin as used in the JETSPIN code, with extensions for flow rate, jet current, solvent evaporation, the Taylor cone and the collector.
2. **The statistical model** fits quadratic response surfaces (DoE/RSM) to measured dimensions of the fiber mat. It is an open replacement for the corresponding function of Design-Expert.

## 2.2 Components

| Component | Script | Use |
|---|---|---|
| Interactive simulation | `interaktivno.py` | Watching the jet, the Taylor cone and the fiber mat while changing the process conditions with sliders; recording video |
| Video without a window | `animacija.py` | Saving a video or a still image for given conditions from the command line |
| Check of the system files | `provjeri_sustave.py` | Listing and checking the polymer/solvent systems |
| Statistical models | `run_rsm.py` | ANOVA, regression equation, contour plots and optimum for each set of experiments |
| Calibration | `kalibracija.py` | Comparing the physical model with experiments and adjusting its calibration factors |
| Reference computation | `jetspin_ref.py` | Running the original JETSPIN for the same system, as a check of the Python model |

## 2.3 Intended use and validity of the results

The program is intended for understanding and teaching the process, for exploring trends (the influence of voltage, distance, flow rate, needle, viscosity, conductivity, solvent, temperature and humidity) and for preparing illustrations and videos.

**Caution.** The size of the fiber mat computed by the physical model is not quantitatively reliable. Use the statistical model (section 9) to predict the mat width within the range of the experiments. The limitations are listed in section 15 and should be read before the results are used in a report or a publication.

**Caution.** The program is a computational tool. It does not control any equipment. Work with a real electrospinning device involves high voltage and volatile solvents and is subject to the safety rules of the laboratory, not to this manual.

# 3. System requirements

| Item | Requirement |
|---|---|
| Operating system | Windows 10 or 11 (64-bit) or Linux (x86-64). The Python part is expected to run on macOS as well; JETSPIN, needed only for the optional reference computation (section 11), is not included and has to be built separately. |
| Python | version 3.10 or newer |
| Python packages | numpy, scipy, pandas, matplotlib, numba, rdkit, pillow, imageio-ffmpeg (listed in `requirements.txt`; installed in section 4) |
| Display | 1280 × 800 pixels or more is recommended; the window scales to smaller screens |
| Disk space | about 1 GB for Python packages; the program itself occupies less than 20 MB |
| Internet access | needed only during installation |

**Note.** The program works without the RDKit package, but then the molecular descriptors are not computed and the vapor diffusion of the solvents is estimated more coarsely. Without ffmpeg (supplied by the package imageio-ffmpeg) videos are saved as GIF instead of MP4.

# 4. Installation

## 4.1 Obtaining the program

1. Download or clone the repository to a location for which you have write permission, for example `D:\Work\electrospinning`.
2. Do not rename or move the subfolders. The scripts find the folders `model`, `sustavi`, `data` and `rezultati` relative to their own location.

## 4.2 Installing the packages from a command window

1. Open a command window (on Windows: Command Prompt or Anaconda Prompt).
2. Change to the program folder:

   ```
   cd D:\Work\electrospinning
   ```
3. Install the packages:

   ```
   python -m pip install -r requirements.txt
   ```
4. Wait until the installation ends without an error message.

## 4.3 Installing and running from Spyder

1. Start Spyder.
2. In the Spyder console type the following line, with the actual path to the folder, and press Enter:

   ```
   %pip install -r D:/Work/electrospinning/requirements.txt
   ```
3. Restart the console with **Consoles > Restart kernel**.
4. Open a script (for example `interaktivno.py`) with **File > Open** and press **Run (F5)**.

To pass options to a script in Spyder, either type the command in the console, for example

```
%run animacija.py --napon 18 --udaljenost 15
```

or enter the options in **Run > Configuration per file > Command line options**.

**Note.** A standalone installation of Spyder (not Anaconda) uses its own internal Python, to which packages cannot be added. In that case install the packages together with `spyder-kernels` in your own Python or conda environment and select that environment in **Tools > Preferences > Python interpreter**.

## 4.4 Verifying the installation

1. In the program folder run:

   ```
   python provjeri_sustave.py
   ```
2. Check that the program prints the table of the five supplied systems with their critical voltages, similar to this:

   ```
   file                    system                          U_crit/kV  warnings
   pcl_12_mravlja_octena   PCL 12 %, formic:acetic acid 1:1      6.1  4
   pcl_10_dmso_aceton      PCL 10 %, DMSO:acetone 2:1            6.4  4
   ...
   ```

If the table is printed, the installation is complete. If an error of the type `ModuleNotFoundError` appears instead, see section 14.

# 5. Quick start

1. Run `python interaktivno.py` (in Spyder: open `interaktivno.py` and press **F5**).
2. Wait for the window to open. The first start takes 20 to 40 seconds because the model is compiled; later starts are fast.
3. Watch the jet leave the needle, start to whip and deposit fibers on the collector.
4. Move the **Voltage / kV** slider to 10 and then to 25 and observe how the Taylor cone, the jet and the mat change.
5. Move the **Voltage / kV** slider below the critical voltage shown in the upper right (line `U / U_crit`). The jet disappears and the needle drips.
6. Choose another system in the list **Polymer / solvent system**.
7. Press **Record video**, wait a few seconds and press **Stop recording**. The video is saved in `rezultati/video/`.
8. Close the window to end the program.

# 6. The interactive simulation

## 6.1 Starting

| Purpose | Command |
|---|---|
| Start with the first system in the list | `python interaktivno.py` |
| Start with a chosen system | `python interaktivno.py <system>` |

`<system>` is the name of a system file in the folder `sustavi/` without the extension (for example `pcl_10_dmso_aceton`) or the full name of the system in quotes.

When the program starts, it prints in the console the warnings for the chosen system (section 8.6) and reports every system file that could not be loaded.

## 6.2 The window

![The window of the interactive simulation. The numbers are explained in the table below.](slike/interface_annotated.png)

| No. | Area | Content |
|---|---|---|
| 1 | Jet | Three-dimensional view of the needle (top), the jet and the collector (bottom plane). The title shows the simulated time `t` in milliseconds and the number of beads in the jet. The jet is blue where it is wet and red where it has dried. |
| 2 | Taylor cone | Enlarged schematic view of the needle tip, in micrometres. The title states the regime (section 6.7) and the jet diameter at the outlet of the cone. |
| 3 | Computed quantities | Quantities that the model derives from the current settings, and the statistics of the fibers on the collector (section 6.6). |
| 4 | Collector | Top view of the collector with the deposited fiber. The dashed circle contains 95 % of the fibers; the red dot marks the point of the most recent deposition. |
| 5 | Polymer / solvent system | List of the available systems (section 6.4). |
| 6 | Buttons | Control of the simulation and of the recording (section 6.5). The state of the recording is shown above the buttons. |
| 7 | Sliders | Process conditions, solution properties, environment and calibration factors (section 6.3). |

Time in the simulation is slowed down strongly: one frame on the screen corresponds to a fraction of a millisecond of the real process.

The window can be resized. The content, including the text, scales with the window.

## 6.3 Sliders

To change a quantity, drag its slider or click on the slider bar. The value is shown to the right of the slider. After every change the jet continues under the new conditions and the collector is cleared, so that the new pattern can be seen.

| Slider | Range | Meaning and effect |
|---|---|---|
| **Voltage / kV** | 5 to 30 | Voltage between the needle and the collector. Sets the electric field and, through the ratio to the critical voltage, the regime of the cone and the jet current. Below the critical voltage there is no jet. |
| **Distance / cm** | 5 to 25 | Distance from the needle tip to the collector. Changes the field (voltage divided by distance) and the time available for the jet to stretch and dry. |
| **Flow rate / µL min⁻¹** | 1 to 60 | Volume of solution fed per minute (1 µL/min = 10⁻³ mL/min). Sets the inflow of solution and of charge into the jet. |
| **Needle / G** | G8 to G30 | Needle gauge; the inner diameter is shown next to the gauge. A thicker needle (smaller G) needs a higher critical voltage (Appendix A). |
| **Polymer mass fraction** | 0.01 to 0.40 | Mass of polymer divided by the mass of solution (12 % = 0.120). Sets how much solid remains after drying. |
| **Viscosity / Pa·s** | 0.03 to 10 | Viscosity of the solution at the reference temperature. Higher viscosity resists the stretching of the jet. Logarithmic scale. |
| **Relaxation time / ms** | 0.2 to 20 | Viscoelastic relaxation time of the solution. Together with the viscosity it sets the elastic response of the jet. Logarithmic scale. |
| **Conductivity / S m⁻¹** | 10⁻⁵ to 1 | Electrical conductivity of the solution (1 mS/cm = 0.1 S/m). Higher conductivity gives a larger jet current and therefore more charge in the jet. Logarithmic scale. |
| **Solvent 1 fraction (vol.)** | 0 to 1 | Volume fraction of the first solvent in a mixture of two solvents. Changes the surface tension, permittivity and vapor pressure of the mixture. It has no effect in a system with one solvent. |
| **Temperature / °C** | 5 to 45 | Air temperature. Affects the evaporation rate, the viscosity and the properties of the air. |
| **Relative humidity** | 0 to 0.95 | Relative humidity of the air as a fraction (45 % = 0.45). Slows the evaporation of water from the solution. |
| **Charge factor (calibr.)** | 0.001 to 1 | Calibration factor that multiplies the jet current (`k_naboj`). Logarithmic scale. |
| **Evaporation factor (cal.)** | 0.01 to 2 | Calibration factor that multiplies the evaporation rate (`k_isparavanje`). Logarithmic scale. |
| **Air disturbance** | 0 to 600 | Strength of the random lateral disturbance of the jet caused by air movement. The value 0 switches it off. |

**Note.** The sliders are independent. Changing the polymer mass fraction does not change the viscosity or the conductivity; in a real solution these change together. Set them to values that belong together, or define them in a system file (section 8).

**Note.** The two calibration factors are normally set by the calibration (section 10). Changing them by hand is useful for exploring the sensitivity of the model.

## 6.4 Choosing the polymer/solvent system

1. Click the circle in front of the name of a system in the list **Polymer / solvent system**.
2. The simulation restarts with the solution properties of that system and the sliders move to its values.

The process conditions and the environment set with the sliders (voltage, distance, flow rate, needle, temperature, humidity, calibration factors, air disturbance) are kept when the system is changed, unless the file of the new system gives its own values for them.

The systems in the list are read from the folder `sustavi/` when the program starts. To add a system, see section 8.2.

## 6.5 Buttons

| Button | Action |
|---|---|
| **Pause / resume** | Stops the simulation; pressing it again continues from the same state. |
| **Restart** | Starts the jet again from the needle with the current settings and clears the collector. |
| **Clear collector** | Removes the deposited fibers from the display; the jet continues. |
| **Record video** / **Stop recording** | Starts and ends the recording of the window (section 7.1). |

## 6.6 Computed quantities

| Line | Meaning |
|---|---|
| `needle` | gauge, inner / outer diameter of the needle in millimetres |
| `U / U_crit` | set voltage and critical voltage for the formation of the Taylor cone |
| `field` | mean electric field, voltage divided by distance |
| `current` | electric current carried by the jet |
| `viscosity` | viscosity of the solution at the set temperature |
| `surf. tension` | surface tension of the solution |
| `permittivity`, `dipole` | relative permittivity and dipole moment of the solvent mixture |
| `boiling point`, `vapor press.` | boiling point and vapor pressure of the solvent mixture at the set temperature |
| `mat diameter` | diameter of the circle on the collector that contains 95 % of the fibers |
| `fiber diam.`, `range` | median diameter of the deposited fibers and the range from the 10th to the 90th percentile |
| `arrival speed` | speed of the fiber when it reaches the collector |
| `wet fibers` | share of the fibers that reach the collector before they have dried |

The lines under `ON COLLECTOR` appear when the first fibers have reached the collector. Until then the text `no fibers yet` is shown.

A high share of wet fibers indicates conditions under which fibers would fuse on the collector: the distance is too short, the solvent evaporates too slowly, or the humidity is too high for a solution that contains water.

## 6.7 Regimes of the Taylor cone

The regime depends on the ratio of the set voltage to the critical voltage.

| Ratio U / U_crit | Text in the window | What is shown |
|---|---|---|
| below 1 | `dripping: voltage below critical` | A drop grows at the needle tip and detaches. There is no jet and no fibers. |
| 1 to 2.6 | `stable cone and jet` | A cone with a single jet. This is the normal working range. |
| above 2.6 | `cone recedes (voltage too high)` | The cone shortens and withdraws into the needle; in practice several jets may form. |

The shape of the cone in the display is schematic. It illustrates the regime and is not computed from the balance of forces.

## 6.8 Access from the console

When `interaktivno.py` is run from Spyder, the running application is available in the console under the name `APLIKACIJA`.

| Command | Result |
|---|---|
| `APLIKACIJA.sustav.sazetak()` | the computed properties of the current system |
| `APLIKACIJA.snimi("experiment1.mp4")` | starts a recording to the given file |
| `APLIKACIJA.zaustavi_snimanje()` | ends the recording and returns the path of the file |

# 7. Recording videos and images

## 7.1 Recording in the interactive program

1. Set the conditions that you want to show.
2. Press **Record video**. The label of the button changes to **Stop recording** and the text `● recording` with the elapsed time appears above the buttons.
3. Change the sliders or the system as needed; the changes are recorded.
4. Press **Stop recording**. The name of the saved file appears above the buttons and its full path is printed in the console.

The video is saved as `rezultati/video/simulation_<date>_<time>.mp4`. It shows the whole window, has the proportions that the window had when the recording started, and is at least 1500 pixels wide. It plays at 20 frames per second, so it may run faster than the simulation ran on the screen.

**Note.** Nothing is recorded while the simulation is paused. Closing the window ends the recording and saves the file.

## 7.2 Saving a video without a window

The script `animacija.py` computes the simulation for given conditions and saves it directly to a file.

1. Run the script with the required conditions, for example:

   ```
   python animacija.py --napon 16.8 --udaljenost 13 --protok 14 --igla 21 --trajanje-ms 60 --izlaz rezultati/experiment1.mp4
   ```
2. Wait for the line `Saved:` with the path of the file.

| Option | Meaning | Default value |
|---|---|---|
| `--sustav <system>` (also `--predlozak`) | system: file name or full name | the first system |
| `--napon <kV>` | voltage | 16.8 or the value in the system file |
| `--udaljenost <cm>` | distance to the collector | 13.0 or the value in the system file |
| `--protok <µL/min>` | flow rate | 14.0 or the value in the system file |
| `--igla <G>` | needle gauge, 8 to 30 | 21 or the value in the system file |
| `--temperatura <°C>` | air temperature | 22.0 or the value in the system file |
| `--vlaznost <0–1>` | relative humidity as a fraction | 0.45 or the value in the system file |
| `--trajanje-ms <ms>` | simulated time | 60 |
| `--ms-po-slici <ms>` | simulated time per frame | 0.5 |
| `--izlaz <file>` | output file, `.mp4` or `.gif` | `rezultati/animacija.mp4` |
| `--fps <n>` | frames per second of the video | 20 |
| `--slika` | save only the last frame as a PNG image | off |

A relative path in `--izlaz` is relative to the program folder.

## 7.3 Saving a still image

Add the option `--slika` to the command in section 7.2. The program saves the last frame as a PNG image with the name given in `--izlaz`:

```
python animacija.py --napon 20 --udaljenost 15 --trajanje-ms 40 --slika --izlaz rezultati/figure1.png
```

# 8. Polymer/solvent systems

## 8.1 Supplied systems

Every system is one text file (format TOML) in the folder `sustavi/`.

| File | System |
|---|---|
| `pcl_12_mravlja_octena.toml` | PCL 12 %, formic:acetic acid 1:1 |
| `pcl_10_dmso_aceton.toml` | PCL 10 %, DMSO:acetone 2:1 |
| `pcl_12_zelatina_8.toml` | PCL 12 % + gelatin 8 %, formic:acetic 1:1 |
| `zelatina_16_octena_voda.toml` | Gelatin 16 %, acetic acid:water 3:1 |
| `zelatina_15_mravlja_octena.toml` | Gelatin 15 %, formic:acetic acid 1:1 |

**Caution.** In the supplied systems the viscosity, the conductivity and the relaxation time of the solution are order-of-magnitude estimates, not measurements. Replace them with measured values before drawing quantitative conclusions.

## 8.2 Adding a new system

No change of the code is needed. The data that have to be collected are listed in the form `obrasci/New_material_form_chitosan.xlsx` (sheets *1 Solution*, *2 New solvents*, *3 Experiments*), which can be given to the person who prepares and measures the solution.

1. In the folder `sustavi/`, copy the file `_novi_sustav_primjer.toml` and give the copy a new name without the leading underscore, for example `kitozan_3_octena.toml`.
2. Open the copy in a text editor (Notepad, Spyder).
3. Replace the example values with your own. Every line of the file is explained by a comment. The required entries are listed in section 8.3.
4. Save the file.
5. Check the file:

   ```
   python provjeri_sustave.py kitozan_3_octena
   ```
6. Correct every reported mistake and repeat step 5 until the program prints the values computed by the model.
7. Check that the computed quantities are plausible; in particular the critical voltage should be close to the voltage at which a jet first appears in the laboratory.
8. Start `python interaktivno.py`. The new system is in the list.

**Rules for writing the file.** Text values are written in "quotes". Decimal numbers use a decimal point (`0.15`). Everything after the character `#` is a comment. A file whose name starts with `_` is not loaded.

## 8.3 Content of a system file

| Section | Key | Required | Content |
|---|---|---|---|
| (top of the file) | `naziv` | yes | name shown in the program |
| | `redoslijed` | no | position in the list (a smaller number is higher) |
| | `opis` | no | free note |
| `[polimer]` | `maseni_udio` | yes | mass of polymer / mass of solution, 0 to 1 |
| | `gustoca_g_cm3` | yes | density of the dry polymer, g/cm³ |
| | `naziv` | no | free description of the polymer |
| `[otapala]` | `"<solvent>" = <part>` | yes | each solvent with its volume part (a 7:3 mixture is written as 7 and 3) |
| `[otopina]` | `viskoznost_Pas` | yes | viscosity of the solution, Pa·s |
| | `vodljivost_S_m` | yes | conductivity of the solution, S/m |
| | `relaksacija_ms` | no | relaxation time, ms (2 ms if omitted) |
| | `napetost_mN_m` | no | surface tension of the solution, mN/m (computed from the solvents if omitted) |
| | `T_ref_C` | no | temperature at which the viscosity was measured, °C |
| `[izvor]` | name of a quantity | no | origin of the value: `"measured"`, `"estimated"` or `"literature"` |
| `[okolina]` | `temperatura_C`, `vlaznost` | no | starting values of the temperature and the humidity |
| `[proces]` | `napon_kV`, `udaljenost_cm`, `protok_uL_min`, `igla_G` | no | starting process conditions |
| `[pokusi]` | `datoteka` | no | CSV table of experiments for calibration (section 10.1) |
| `[model]` | name of a model parameter | no | starting value of any other parameter of the model, for advanced use (the names are listed in `model/sustav.py`) |
| `[kalibracija]` | `k_naboj`, `k_otpor`, `k_isparavanje` | no | calibration factors; written by `kalibracija.py` |

A blend of two polymers is entered as one effective polymer, with the total mass fraction and the mean density.

The solvents known to the program are: water, formic acid, acetic acid, DMF, DMSO, dichloromethane, chloroform, acetone, ethanol, methanol and THF. The names are written exactly as given here.

## 8.4 Describing a solvent that the program does not know

A solvent that is not in the list above is described in the same system file, in a section `[nova_otapala."<name>"]`, and is then used in `[otapala]` under that name.

| Key | Required | Content |
|---|---|---|
| `smiles` | yes | structure of the molecule as a SMILES string (for example from PubChem, field *Canonical SMILES*) |
| `gustoca` | yes | density, g/cm³ |
| `vreliste_C` | yes | boiling point at 1 atm, °C |
| `napetost` | yes | surface tension, mN/m |
| `viskoznost_mPas` | yes | viscosity, mPa·s |
| `dipol_D` | no | dipole moment, D |
| `permitivnost` | no | relative permittivity |
| `p25_kPa` | no | vapor pressure at 25 °C, kPa |

**Caution.** The three optional values are estimated from the molecular structure if they are omitted. The estimates are poor for acids, alcohols and water. Enter handbook values whenever they exist.

## 8.5 Checking the system files

| Command | Result |
|---|---|
| `python provjeri_sustave.py` | table of all systems with the critical voltage and the number of warnings |
| `python provjeri_sustave.py <system>` | the entered values of one system, the quantities computed by the model, and the warnings |

A mistake in a file is reported with the name of the file, the section and the key, for example `[polimer] maseni_udio is a fraction between 0 and 1 (12 % is 0.12)`. A file with a mistake is skipped; the other systems are still loaded.

## 8.6 Warnings

The program prints a warning, marked with `!`, when

- the viscosity, the conductivity or the relaxation time of the solution is not marked as `"measured"` in the section `[izvor]`;
- a new solvent has estimated properties;
- the system has no section `[kalibracija]`, which means that the default calibration factors are used and the results are qualitative.

A warning does not stop the program. It states how far the results for that system can be trusted.

# 9. Statistical models (DoE/RSM)

## 9.1 Running

| Purpose | Command |
|---|---|
| All sets of experiments, all responses | `python run_rsm.py` |
| One set | `python run_rsm.py --skup pcl` |
| Leave out the experiments in which no fibers formed (response 0) | `python run_rsm.py --bez-nula` |
| Remove non-significant terms (here p > 0.1) | `python run_rsm.py --alpha 0.1` |

The supplied sets are `pcl`, `pcl_zelatina`, `zelatina` and `krhlanko_2025`. Their data are in the folder `data/`. The experiments of the set `pcl` are published in D. D. Dragun et al., *Polymers* 18 (2026) 1547, https://doi.org/10.3390/polym18121547.

## 9.2 Results

The summary is printed in the console and saved in the folder `rezultati/<set>/`.

| File | Content |
|---|---|
| `sazetak.md` | for every response: number of experiments, R², adjusted and predicted R², F and p of the model, the equation in coded factors, the table of coefficients, and the smallest response larger than 1 cm within the studied range |
| `anova_<response>.csv` | terms of the model with coefficients, standard errors and p-values |
| `usporedba_<response>.png` | predicted values plotted against measured values |
| `konture_<response>.png` | contour plots of the response for pairs of factors, with the other factors at the centre of the studied range |

![Example of a contour plot produced by `run_rsm.py` (set `pcl`, response width). The white points are the experiments.](slike/rsm_contours_example.png)

## 9.3 Reading the results

The factors are coded to the interval from −1 to +1 according to the smallest and largest value in the table, as in Design-Expert, and are named A, B, C in the order printed at the top of the summary. A coefficient in the coded equation is therefore the change of the response when the factor moves from the centre to the upper limit of its range.

A model is useful for prediction when the predicted R² is positive and close to the adjusted R². A predicted R² near zero or negative means that the model describes the measured points but does not predict new ones reliably; this is the case for some of the supplied sets.

**Caution.** A response-surface model is valid only inside the range of the factors covered by the experiments.

**Note.** A new set of experiments is added to the statistical analysis by saving its table in `data/` and describing it in the file `rsm/datasets.py`, following the entries that are already there. This is the only task in this manual that requires editing the code.

# 10. Comparison with experiments and calibration

The script `kalibracija.py` simulates every experiment of a system, computes the diameter of the mat on the collector and compares it with the measured mat and with the statistical model. With a grid of values it also finds the calibration factors that agree best with the experiments.

## 10.1 Preparing the table of experiments

1. Save the experiments as a CSV table (comma-separated, decimal point) in the folder `data/`.
2. Use the following column names in the first row.

| Column | Required | Content |
|---|---|---|
| `run` | yes | number of the experiment |
| `napon_kV` | yes | voltage, kV |
| `udaljenost_cm` | yes | distance, cm |
| `protok_1e-3_mL_min` | yes | flow rate, 10⁻³ mL/min (equal to µL/min) |
| `sirina_cm`, `visina_cm` | yes | measured width and height of the mat, cm |
| `igla_G` | no | needle gauge in that experiment |
| `temperatura_C` | no | temperature, °C |
| `vlaznost_pct` | no | relative humidity, % |
| `maseni_udio_pct` | no | polymer mass fraction, % |

3. Name the table in the system file:

   ```
   [pokusi]
   datoteka = "data/kitozan.csv"
   ```

These are the column names of the sheet *3 Experiments* of the form in `obrasci/`.

## 10.2 Comparing the model with the experiments

1. Run:

   ```
   python kalibracija.py --sustav pcl_12_mravlja_octena
   ```
2. Wait for the computation to end. It simulates every experiment and takes from several minutes upward, depending on the number of experiments and the computer.
3. Read the statistics and the table printed at the end.

| Statistic | Meaning |
|---|---|
| `n` | number of experiments for which the simulation gave a result |
| `neuspjelih` | number of experiments without a result |
| `korelacija` | correlation between the computed and the measured mat diameter |
| `srednji_omjer_model_pokus` | mean ratio of the computed to the measured diameter (1 would be perfect agreement in size) |
| `RMSE_cm` | root-mean-square difference between model and experiment, cm |

The measured diameter is the mean of the measured width and height.

## 10.3 Calibrating

1. Choose the factors to calibrate and a few values for each. The available factors are `k_naboj` (charge), `k_otpor` (air drag), `k_isparavanje` (evaporation), `divergencija_polja` (field divergence) and `sum_brzine` (air disturbance).
2. Run the script with the option `--mreza`:

   ```
   python kalibracija.py --sustav kitozan_3_octena --mreza k_naboj=0.1,0.3,1 k_otpor=0.05,0.15
   ```

   The program computes all experiments for every combination of the values (here 3 × 2 = 6 combinations).
3. Read the line `Best parameters:`. The combination with the smallest `RMSE_cm` is written into the section `[kalibracija]` of the system file and is used in every later simulation of that system.

| Option | Meaning | Default value |
|---|---|---|
| `--sustav <system>` | system: file name or full name | (see `--skup`) |
| `--skup <set>` | older way of choosing: the name of the data set | `pcl` |
| `--mreza <factor>=<v1>,<v2>,…` | grid of values of the calibration factors | none (comparison only) |
| `--trajanje-ms <ms>` | simulated time per experiment | 60 |
| `--procesi <n>` | number of parallel processes | 4 |
| `--ne-zapisuj` | do not write the result into the system file | off |

**Caution.** With `--mreza` the program changes the system file. Use `--ne-zapisuj` to try a grid without changing the file.

## 10.4 Results

The results are saved in `rezultati/kalibracija/<set or system>/`.

| File | Content |
|---|---|
| `usporedba.csv` | for every experiment: conditions, measured values, computed mat diameter, fiber diameter and arrival speed, and the values predicted by the statistical model |
| `mreza.csv` | the statistics for every combination of the grid |
| `parametri.json` | the best combination and its statistics |

# 11. Reference computation with JETSPIN

The script `jetspin_ref.py` writes an input file for the original JETSPIN v1.22 for the same system, runs its executable and reports the number of beads on the collector, the time of first contact, the mat diameter and the jet diameter at the collector. It serves as an independent check of the Python model and is not needed for ordinary use. JETSPIN is not distributed with the program; `jetspin/README.md` describes how to obtain and build it.

```
python jetspin_ref.py --napon 16.8 --udaljenost 13 --protok 14 --vrijeme-ms 30
```

| Option | Meaning | Default value |
|---|---|---|
| `--sustav <system>` (also `--predlozak`) | system | the first system |
| `--napon <kV>`, `--udaljenost <cm>`, `--protok <µL/min>` | process conditions | 16.8, 13.0, 14.0 |
| `--vrijeme-ms <ms>` | simulated time | 30 |

The computation takes minutes. The input and output files of JETSPIN are in `rezultati/jetspin_ref/`. The program chooses the executable for the operating system by itself; another executable can be given in the environment variable `JETSPIN_EXE`. JETSPIN uses a uniform field and a constant initial jet radius and has no air drag, so its results differ from those of the Python model.

# 12. Summary of commands

| Command | Purpose | Section |
|---|---|---|
| `python interaktivno.py [<system>]` | interactive simulation | 6 |
| `python animacija.py [options]` | video or image without a window | 7.2, 7.3 |
| `python provjeri_sustave.py [<system>]` | list and check of the systems | 8.5 |
| `python run_rsm.py [--skup <set>] [--bez-nula] [--alpha <p>]` | statistical models | 9 |
| `python kalibracija.py --sustav <system> [--mreza …]` | comparison with experiments and calibration | 10 |
| `python jetspin_ref.py [options]` | reference computation with JETSPIN | 11 |

Every script except `interaktivno.py` and `provjeri_sustave.py` prints its description and options with `-h`, for example `python animacija.py -h`.

The scripts can be run from any working folder. Results are always saved in the folder `rezultati/` next to the scripts.

# 13. Files and folders

| Folder or file | Content | Edited by the user |
|---|---|---|
| `sustavi/` | polymer/solvent systems, one TOML file each | yes |
| `data/` | tables of experiments (CSV) | yes |
| `obrasci/` | forms for collecting the data of a new material (Excel) | yes |
| `rezultati/` | all results: `video/`, `<set>/`, `kalibracija/`, `jetspin_ref/` | no (written by the program) |
| `dokumentacija/` | this manual and the description of the model | no |
| `model/`, `rsm/`, `vizualizacija/` | program code | no |
| `jetspin/` | instructions for obtaining the original JETSPIN v1.22 (not included) | no |
| `requirements.txt` | list of the required Python packages | no |
| `README.md`, `LITERATURA.md`, `LICENSE` | overview, literature, license | no |

**Caution.** Running a script again overwrites its earlier results of the same name in `rezultati/`. Copy or rename the results that you want to keep. Videos recorded in the interactive program are an exception: each has the date and time in its name.

# 14. Troubleshooting

| Symptom | Probable cause | Remedy |
|---|---|---|
| `ModuleNotFoundError: No module named '…'` | The packages are not installed in the Python that runs the script. | Repeat section 4.2, or section 4.3 for Spyder, and restart the console. |
| In Spyder the figure appears inside the console and the sliders do not respond. | The graphics are drawn "inline". | Set **Tools > Preferences > IPython console > Graphics > Backend** to **Qt**, then **Consoles > Restart kernel**, and run the script again. |
| Nothing happens for up to a minute at the first start. | The model is being compiled. | Wait. Later starts are fast. |
| `System file not loaded: …` | A system file contains a mistake. | Run `python provjeri_sustave.py <system>` and correct the reported section and key (section 8.5). |
| `System "<name>" was not found.` | The name of the system is mistyped, or the file starts with `_`. | Use one of the names in the list printed with the message. |
| A new system is not in the list. | The program was started before the file was saved, or the file has a mistake. | Close the program, check the file (section 8.5) and start the program again. |
| `the file is not written correctly` | A text value without quotes or a decimal comma. | Write text in "quotes" and decimal numbers with a point. |
| There is no jet; the needle drips. | The voltage is below the critical voltage. | Increase the voltage above the value `U_crit`, or choose a thinner needle. |
| The simulation runs very slowly. | Very strong charge or very slow drying makes the computation demanding. | This is expected for such combinations. Reducing the conductivity or the charge factor speeds up the computation. |
| A GIF is saved instead of an MP4; the recording stops after 250 frames. | ffmpeg was not found. | Run `python -m pip install imageio-ffmpeg` and restart the program. |
| `Recording failed (see console)` | The file cannot be written. | Read the message in the console; check that the folder `rezultati/video/` can be written to and that the file is not open in another program. |
| `Parallel computation failed …; continuing with a single process.` | The console does not allow parallel processes. | No action is needed; the computation continues more slowly. To avoid the message use `--procesi 1`. |
| `The system "…" has no table of experiments.` | The system file has no section `[pokusi]`. | Add the section as shown in section 10.1. |
| `missing column(s) …` | The table of experiments lacks a required column. | Rename the columns as in section 10.1. |
| `No JETSPIN executable: …` | JETSPIN is not included with the program. | Build JETSPIN as described in `jetspin/README.md`, or set `JETSPIN_EXE` to an existing executable. |
| `Too few beads on the collector` (JETSPIN) | The simulated time is too short. | Increase `--vrijeme-ms`. |

When reporting a problem to the authors, include the full text of the message from the console, the command that was run and, if a new system is involved, its file.

# 15. Limitations

1. **Mat size.** The diameter of the mat computed by the physical model does not agree quantitatively with the experiments. For the 20 PCL experiments the model gives 2.5 to 11 cm where 8 to 24 cm was measured, and the correlation with the measured values is practically zero. The model reproduces the increase of the width with distance, but not its increase with voltage. Use the statistical model for predicting the mat size.
2. **Fiber diameter and speed.** The computed fiber diameters (about 300 to 1100 nm) and arrival speeds (2 to 25 m/s) are in a realistic range but have not been compared with SEM measurements.
3. **Solution properties.** The viscosity, conductivity and relaxation time of the supplied systems are estimates. The results depend on them directly.
4. **Taylor cone.** The shape of the cone in the display is schematic. For needles G8 to G12 the critical voltage is only indicative, because a solution can drip from such a wide opening without a field, which the model does not describe.
5. **Humidity.** Humidity only slows the evaporation of water. Uptake of moisture and the formation of pores are not modelled; only an index of water condensation is computed.
6. **Statistical models.** They are valid only within the range of the experiments, and their predictive quality differs between the sets (section 9.3).

# 16. Glossary

## 16.1 Terms

| Term | Meaning |
|---|---|
| Bead | a point of the discretized jet that carries mass and charge |
| Calibration | adjustment of model factors that cannot be measured directly so that the model agrees with experiments |
| Collector | the grounded plate on which the fibers are deposited |
| Critical voltage (U_crit) | the voltage at which the drop at the needle tip turns into a Taylor cone and emits a jet |
| DoE | design of experiments |
| Gauge (G) | designation of the needle size; a larger number is a thinner needle |
| Mat | the layer of fibers on the collector |
| Relaxation time | the time in which the elastic stress in the solution decays |
| RSM | response-surface methodology: a quadratic regression model of a response as a function of the factors |
| System | a polymer solution with its solvents and properties, described in one file in `sustavi/` |
| Taylor cone | the conical shape of the liquid at the needle tip in an electric field, from whose apex the jet leaves |
| TOML | a simple text file format with sections in square brackets and lines of the form `key = value` |

## 16.2 Croatian names used in the program

| Croatian | English | Croatian | English |
|---|---|---|---|
| `napon` | voltage | `mlaz` | jet |
| `udaljenost` | distance | `perla` | bead |
| `protok` | flow rate | `meta` | collector |
| `igla` | needle | `otapalo`, `otapala` | solvent, solvents |
| `vlaznost` | humidity | `smjesa` | mixture |
| `temperatura` | temperature | `sustav`, `sustavi` | system, systems |
| `viskoznost` | viscosity | `predlozak` | template (system) |
| `vodljivost` | conductivity | `isparavanje` | evaporation |
| `napetost` | surface tension | `kalibracija` | calibration |
| `relaksacija` | relaxation time | `rezultati` | results |
| `gustoca` | density | `pokusi` | experiments |
| `maseni_udio` | mass fraction | `skup` | data set |
| `vreliste` | boiling point | `mreza` | grid |
| `sirina`, `visina`, `povrsina` | width, height, area | `izlaz`, `slika` | output, image |
| `trajanje`, `vrijeme` | duration, time | `datoteka` | file |
| `naziv` | name | `izvor` | source |
| `redoslijed` | order | `okolina` | environment |
| `polimer` | polymer | `otopina` | solution |
| `obrasci` | forms | `usporedba`, `konture`, `sazetak` | comparison, contours, summary |

# 17. License, citation and contact

The Python code (the scripts and the packages `model/`, `rsm/` and `vizualizacija/`) is released under the MIT license; the full text is in the file `LICENSE`. It may be used, changed and shared provided that the notice of the authors and of the license is kept. It is provided without warranty.

The original JETSPIN v1.22 (M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi, *Comput. Phys. Commun.* 197 (2015) 227–238) is a separate program under the OSL-3.0 license and is not included; see `jetspin/README.md` and `NOTICE.md`.

When results obtained with the program are published, cite the program with its authors and the JETSPIN paper above. When the supplied PCL experiments are used, also cite the paper in which they are published: D. D. Dragun, K. Kuzman, M. Blažek, P. Popović, F. Radovanović-Perić, I. Rezić Meštrović, F. Faraguna, E. Meštrović, *Polymers* 18 (2026) 1547, https://doi.org/10.3390/polym18121547. The recommended wording for a paper is given in the document *Electrospinning model description*.

Authors: Ernest Meštrović, Donna Danijela Dragun, Iva Rezić Meštrović, Karlo Krhlanko, Martina Jović. Copyright © 2026.

# Appendix A. Needle gauges

Outer and inner diameters of standard (regular-wall) needles used by the program.

| Gauge | Outer / mm | Inner / mm | Gauge | Outer / mm | Inner / mm |
|---|---|---|---|---|---|
| G8 | 4.191 | 3.429 | G20 | 0.908 | 0.603 |
| G9 | 3.759 | 2.997 | G21 | 0.819 | 0.514 |
| G10 | 3.404 | 2.692 | G22 | 0.718 | 0.413 |
| G11 | 3.048 | 2.388 | G23 | 0.641 | 0.337 |
| G12 | 2.769 | 2.159 | G24 | 0.565 | 0.311 |
| G13 | 2.413 | 1.804 | G25 | 0.514 | 0.260 |
| G14 | 2.108 | 1.600 | G26 | 0.464 | 0.260 |
| G15 | 1.829 | 1.372 | G27 | 0.413 | 0.210 |
| G16 | 1.651 | 1.194 | G28 | 0.362 | 0.184 |
| G17 | 1.473 | 1.067 | G29 | 0.337 | 0.184 |
| G18 | 1.270 | 0.838 | G30 | 0.311 | 0.159 |
| G19 | 1.067 | 0.686 | | | |

For the system PCL 12 % in formic and acetic acid at a distance of 13 cm the critical voltage is about 11.8 kV for G8, 6.1 kV for G21 and 3.9 kV for G30.

A thin-wall or non-standard needle has a different inner diameter. Its actual opening can be given in the section `[proces]` of a system file with the key `unutarnji_promjer_igle_mm`.
