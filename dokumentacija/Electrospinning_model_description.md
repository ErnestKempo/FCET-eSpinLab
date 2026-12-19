---
title: "Python model of electrospinning: a detailed description of the mathematics and physics"
subtitle: "State of the code as of 8 December 2026 (English translation, 19 December 2026)"
lang: en
---

# 1. Purpose of the document and brief summary

This document describes everything that is built into the current Python code for the simulation of electrospinning (this repository). For each part it gives the equations as they are actually written in the code, the physical reasoning and the origin: whether the part is taken from the JETSPIN model (that is, from the papers of Reneker and Yarin on which JETSPIN rests), taken with modification, or new.

The code consists of three parts:

1. **Physical jet model** (`model/mlaz.py`): the jet is a chain of beads connected by viscoelastic (Maxwell) elements. This is the discrete Lagrangian model of Reneker, Yarin, Fong and Koombhongse (2000), in the form in which it is used by JETSPIN (Lauricella et al., 2015), rewritten in Python and compiled with Numba.
2. **Model of the system and of the solution properties** (`model/sustav.py`, `model/otapala.py`, `model/predlosci.py`): translates laboratory quantities (voltage, distance, flow rate, needle, solution composition, temperature, humidity) into the parameters of the jet model. JETSPIN does not have this part.
3. **Statistical model** (`rsm/`, `run_rsm.py`): quadratic response-surface models (DoE/RSM) for the measured dimensions of the fiber mat, as an open replacement for Design-Expert.

In addition there are scripts for comparison with experiments (`kalibracija.py`), for a reference calculation with the original JETSPIN (`jetspin_ref.py`) and for the display (`interaktivno.py`, `animacija.py`, `vizualizacija/prikaz.py`).

**Most important for citation.** The code is not a line-by-line translation of the Fortran source code of JETSPIN, but a new implementation of the same equations of motion with a number of extensions and with different numerics. The agreement with the original JETSPIN has been checked on one example and is approximate, not identical (Chapter 9). A recommended wording for a paper is given in Chapter 12.

**A note on names.** The code was developed in Croatian, so file names and identifiers are Croatian (for example `mlaz` = jet, `sustav` = system, `otapala` = solvents, `napon` = voltage, `udaljenost` = distance, `protok` = flow rate, `igla` = needle, `meta` = collector). They are quoted here exactly as they appear in the code; `README.md` contains a short glossary.

# 2. Structure of the code

| File | Contents |
|---|---|
| `model/mlaz.py` | core: forces, integration, evaporation, inflow through the nozzle, collector, refinement and coarsening of the beads |
| `model/sustav.py` | class `Sustav`: process, solution, environment; critical voltage, jet current, vector of 38 parameters for the model |
| `model/otapala.py` | table of 11 solvents, RDKit descriptors, vapor pressure, diffusivity, Onsager estimate of the permittivity, mixing rules |
| `sustavi/*.toml`, `model/predlosci.py` | polymer/solvent systems, one text file each (five from the report: PCL, PCL + gelatin, gelatin), and the code that reads them |
| `rsm/model.py`, `rsm/datasets.py`, `rsm/plots.py`, `run_rsm.py` | quadratic RSM, statistics, contours, optimum |
| `kalibracija.py` | comparison of the physical model with the experiments and with RSM, grid of calibration parameters |
| `jetspin_ref.py` | writes `input.dat` for the original JETSPIN v1.22, runs it and reads `bead.dat` |
| `interaktivno.py`, `animacija.py`, `vizualizacija/prikaz.py` | sliders, video/GIF, 3D view, schematic of the Taylor cone, mat on the collector |
| `jetspin/` | instructions for obtaining and building the original JETSPIN v1.22 (OSL-3.0 license), which is not included |

The jet model computes in the CGS system (cm, g, s, statC, statV) with dimensional quantities. JETSPIN solves the same equations in dimensionless form (units $t_0=\mu/G$ and $L_0=\sqrt{q_0^2/(\pi a_0^2 G)}$). This is a difference in notation, not in physics.

# 3. Physical jet model (`model/mlaz.py`)

## 3.1 Discretization and state variables

The $x$ axis runs from the nozzle ($x=0$) towards the collector ($x=h$). The jet consists of $n$ beads; bead $k$ has position $\mathbf r_k$, velocity $\mathbf v_k$ and charge $q_k$. Segment $k$ connects bead $k$ with bead $k+1$ (the one closer to the nozzle), and the last bead is connected to the nozzle. Segment $k$, and thereby bead $k$, is assigned:

- the solution volume $V_k$ and the polymer volume $V_{p,k}$ (polymer volume fraction $\varphi_k = V_{p,k}/V_k$),
- the longitudinal stress $\sigma_k$.

The length and the unit vector of the segment follow from the positions, and the jet radius from the volume:

$$
l_k = |\mathbf r_{k+1}-\mathbf r_k|,\qquad
\mathbf t_k = \frac{\mathbf r_{k+1}-\mathbf r_k}{l_k},\qquad
a_k = \sqrt{\frac{V_k}{\pi l_k}} .
$$

The mass of a bead is $m_k=\rho V_k$, where $\rho$ is the density of the solution (taken as constant).

*Origin.* The discretization is that of the Reneker–Yarin model and of JETSPIN. Difference: in the original Reneker–Yarin model every bead carries the same volume $\pi a_0^2 l_{step}$, whereas here the bead volume is a separate state variable that changes through inflow, evaporation, and the splitting and merging of beads. From version 1.21 JETSPIN also allows a variable volume (dynamic refinement), and from 1.22 evaporation as well.

## 3.2 Equations of motion

Newton's second law holds for every bead that is not yet on the collector:

$$
\frac{d\mathbf r_k}{dt}=\mathbf v_k,\qquad
m_k\frac{d\mathbf v_k}{dt}=
\mathbf F^{el}_k+\mathbf F^{C}_k+\mathbf F^{ve}_k+\mathbf F^{st}_k+\mathbf F^{g}_k+\mathbf F^{air,\parallel}_k+\mathbf F^{air,\perp}_k+\mathbf F^{noise}_k .
$$

In addition, the stress equation (Section 3.4) and the equation for the loss of volume by evaporation (Section 3.5) are solved for every segment.

## 3.3 Forces

### 3.3.1 External electric field

**Uniform field (JETSPIN, eq. 2.10 in the v1.22 manual).** $E=U/h$, force $q_k E\,\hat{\mathbf x}$.

**Needle–plate field (new).** The real field between the needle tip and the flat collector is not uniform: it is strong at the needle, weakens towards the collector and has a radial component that spreads the jet. The code describes it as a linear combination of the uniform field and the field of a point charge $Q_n$ at the needle tip with an image charge $-Q_n$ behind the collector (at $x=2h$), which puts the plate at zero potential:

$$
\mathbf E(\mathbf r)=(1-w)\,\frac{U}{h}\,\hat{\mathbf x}+w\,\mathbf E_{tp}(\mathbf r),
$$

$$
E_{tp,x}=Q_n\left[\frac{x}{(x^2+s^2+R_0^2)^{3/2}}+\frac{2h-x}{((2h-x)^2+s^2)^{3/2}}\right],\qquad
\mathbf E_{tp,\perp}=Q_n\left[\frac{1}{(x^2+s^2+R_0^2)^{3/2}}-\frac{1}{((2h-x)^2+s^2)^{3/2}}\right]\mathbf s ,
$$

where $\mathbf s=(y,z)$ is the radial position. The charge $Q_n$ is determined by the condition that the potential difference between a sphere of radius $R_0$ around the needle tip and the plate equals the voltage $U$:

$$
Q_n=\frac{U}{\dfrac{1}{R_0}-\dfrac{1}{2h}} .
$$

$R_0$ (`polumjer_elektrode_cm`, default 1 cm) is the effective radius of the needle tip with the holder and the drop; it also regularizes the field right at the needle. The weight $w$ (`divergencija_polja`, default 0.9) is a calibration parameter: $w=0$ gives JETSPIN's uniform field, $w=1$ a pure point–plate field. This is an approximation; the Laplace equation for the real geometry is not solved.

### 3.3.2 Coulomb repulsion of the charges in the jet

$$
\mathbf F^{C}_k=q_k\sum_{j\ne k}\frac{q_j\,(\mathbf r_k-\mathbf r_j)}{\left(R_{kj}^2+a_j^2\right)^{3/2}}
\;+\;q_k\,\bar q\,\frac{\mathbf r_k-\mathbf r_{n}}{\left(R_{kn}^2+a_{last}^2\right)^{3/2}} .
$$

The first term is the interaction between the beads. The charge of bead $j$ is considered to be distributed over a ring of radius $a_j$ (the surface of the fiber) rather than at a point on the axis, which removes the singularity when beads approach each other. The second term is the repulsion from the charge at the nozzle: the nozzle is a point at $\mathbf r_n$ with a charge $\bar q$ equal to the mean charge of the beads.

*Origin.* The Coulomb term is from the Reneker–Yarin model; the ring instead of a point charge and the nozzle charge equal to the mean bead charge are taken from JETSPIN (manual, eq. 2.11 and Section 2.2). This force drives the bending instability (whipping): by Earnshaw's theorem a chain of like charges on a straight line is not stable against a lateral displacement.

The numerical implementation differs from that of JETSPIN and is described in Section 3.9.

### 3.3.3 Viscoelastic force

The tension in a segment is $\pi a_k^2\sigma_k$. Bead $k$ is acted on by segment $k$ (which pulls it towards bead $k+1$) and by segment $k-1$ (which pulls it towards bead $k-1$):

$$
\mathbf F^{ve}_k=\pi a_k^2\sigma_k\,\mathbf t_k-\pi a_{k-1}^2\sigma_{k-1}\,\mathbf t_{k-1}.
$$

*Origin.* Taken without modification (Reneker et al. 2000; JETSPIN eq. 2.8).

### 3.3.4 Surface tension

The surface tension $\alpha$ tends to straighten the curved jet. In the code:

$$
\mathbf F^{st}_k=\alpha\,\pi\,\bar a^{\,2}\,\frac{\mathbf t_k-\mathbf t_{k-1}}{\bar l},\qquad
\bar a=\tfrac12(a_k+a_{k-1}),\quad \bar l=\tfrac12(l_k+l_{k-1}).
$$

Since $(\mathbf t_k-\mathbf t_{k-1})/\bar l\approx\kappa\,\mathbf c$ (the local curvature times the unit vector towards the centre of curvature), this is the discrete form of JETSPIN's eq. 2.9, $\mathbf F^{st}=\kappa\,\pi\bar a^2\alpha\,\mathbf c$. The physics is taken over, while the curvature is computed from the difference of the tangents instead of from the circle through three beads.

### 3.3.5 Gravity

$\mathbf F^{g}_k=m_k g\,\hat{\mathbf x}$, $g=981$ cm s$^{-2}$ (JETSPIN eq. 2.12). The needle is assumed to point downwards; the force is as a rule negligible compared with the electric force.

### 3.3.6 Longitudinal air drag

$$
\mathbf F^{air,\parallel}_k=-0.65\,\pi\,a_k\,l_k\,\rho_a\left(\frac{2a_k}{\nu_a}\right)^{-0.81}|v_t|^{1.19}\,\mathrm{sgn}(v_t)\,\mathbf t_k,\qquad v_t=\mathbf v_k\cdot\mathbf t_k ,
$$

where $\rho_a$ and $\nu_a$ are the density and the kinematic viscosity of air. This is an empirical correlation for the friction of air along a thin, fast-moving fiber (Ziabicki and Kawai), in the form used by JETSPIN (eq. 2.13). Taken without modification.

### 3.3.7 Transverse air drag (new)

JETSPIN describes the transverse aerodynamic force with a linear "lift" term proportional to the curvature (eq. 2.16, after Yarin). That term is **not** built into the Python code. Instead, form drag on a cylinder in cross-flow is introduced. The transverse component of the velocity is $\mathbf v_n=\mathbf v_k-v_t\mathbf t_k$, and the force per unit length is $\tfrac12\rho_a C_D(2a)v_n^2$, with the drag coefficient

$$
C_D=1+10\,Re_n^{-2/3},\qquad Re_n=\frac{2a_kv_n}{\nu_a}
$$

(White's correlation for a cylinder). Dividing by the mass per unit length $\rho\pi a^2$ gives the damping rate

$$
\gamma_k=k_{otp}\,\frac{\rho_a\,C_D\,v_n}{\pi\,\rho\,a_k},\qquad
\mathbf v_n\leftarrow\frac{\mathbf v_n}{1+\gamma_k\,\Delta t}.
$$

The term is solved implicitly because for fibers with a diameter below a micrometre $\gamma\Delta t\gg1$, so an explicit step would be unstable. The factor $k_{otp}$ (`k_otpor`, default 0.15) is a calibration factor: the air around the jet is not still but is partly entrained by the jet, so the real drag is smaller than the drag in still air. Without this term the model gives speeds of hundreds of m/s and too wide a mat; with it the arrival speeds are 2–25 m/s.

### 3.3.8 Random disturbance

In every step the following is added to the lateral components of the velocity:

$$
\Delta v_{y,z}=s\,\sqrt{\Delta t}\;\xi,\qquad \xi\sim N(0,1),
$$

with $s$ = `sum_brzine` (default 150 cm s$^{-3/2}$). This corresponds to a Langevin term with a diffusion coefficient in velocity space $D_v=s^2/2$ and represents disordered air flow. JETSPIN has a related term (eq. 2.18; Lauricella et al., Mol. Phys. 2015), but in all three components and with the Platen integrator; here the noise is lateral only and is integrated with an Euler–Maruyama step.

## 3.4 Rheology

### 3.4.1 Maxwell element

The stress in a segment follows the Maxwell model:

$$
\frac{d\sigma_k}{dt}=G_k\,\frac{1}{l_k}\frac{dl_k}{dt}-\frac{G_k}{\mu_k}\,\sigma_k ,
$$

where $G$ is the elastic modulus, $\mu$ the viscosity and $\theta=\mu/G$ the relaxation time. The first term is the elastic response to stretching, the second the viscous relaxation. This is the constitutive equation of the Reneker–Yarin model and of JETSPIN for the Maxwell case (eq. 2.6 with $n=1$, $\sigma_Y=0$). JETSPIN's Herschel–Bulkley and Kelvin–Voigt rheologies are not built in.

In the code the step is solved by operator splitting, with exact relaxation:

$$
\sigma_k^{n+1}=\left(\sigma_k^{n}+G_k\,\frac{l_k^{n+1}-l_k^{n}}{l_k^{n}}\right)\exp\!\left(-\frac{G_k}{\mu_k}\Delta t\right).
$$

The exponential factor makes the step unconditionally stable even when the relaxation time is shorter than the time step. This step is new (JETSPIN integrates the stress with the same explicit scheme as the motion).

### 3.4.2 Dependence on the polymer concentration (Yarin, Koombhongse, Reneker 2001)

As the solvent evaporates, the polymer fraction $\varphi$ rises and with it the viscosity and the relaxation time:

$$
\frac{\mu}{\mu_0}=10^{\,B(\varphi^{m}-\varphi_0^{m})},\qquad
\frac{\theta}{\theta_0}=\frac{\varphi}{\varphi_0},\qquad
G=\frac{\mu}{\theta},
$$

with $B=7$ and $m=0.1$ (the values from Yarin's paper). The same laws are in JETSPIN v1.22 (eqs. 2.45–2.47). Difference: Yarin and JETSPIN use the polymer mass fraction $c_p$, whereas the Python code uses the volume fraction $\varphi=V_p/V$; for solutions with a density close to that of the polymer the difference is small, but it should be stated.

### 3.4.3 Additions in the Python code (new)

1. **Upper limit of the modulus.** $G\le 10^3\,G_0$; if the limit is reached, $\mu=G\theta$. This prevents the modulus from growing so much during drying that the time step becomes uselessly small.
2. **Finite chain extensibility.** The fiber cannot thin indefinitely. A smallest dry-fiber radius $a_c$ (`min_promjer_niti_nm`/2, default 20 nm) and a hardening factor are introduced
$$
H=\min\!\left[1+\left(\frac{\pi a_c^2\,l}{V_p}\right)^{2},\;10^3\right]=\min\!\left[1+\left(\frac{a_c}{a_{dry}}\right)^{4},\;10^3\right],\qquad a_{dry}=\sqrt{\frac{V_p}{\pi l}},
$$
so that $G\to GH$, $\mu\to\mu H^2$. While the fiber is thick, $H\approx1$; when the dry radius approaches $a_c$, the modulus rises sharply and the relaxation is switched off (fully extended chains no longer relax). This is a phenomenological term, with no direct basis in JETSPIN.
3. **Solidification.** When $\varphi\ge0.98\,\varphi_{max}$, the segment is considered a dry fiber: $G=\max(G,\,G_{dry}H)$, $\mu=10^3G$ (relaxation time 1000 s, practically an elastic solid). $G_{dry}$ = `modul_suhog_MPa`, default 300 MPa. In Yarin's model and in JETSPIN the properties are simply frozen after evaporation stops; here the fiber becomes a solid body and stops stretching.

## 3.5 Solvent evaporation

The mass transfer from the fiber to the air is described by the correlation of Yarin, Koombhongse and Reneker (2001), as in JETSPIN v1.22 (eqs. 2.34 and 2.35):

$$
Sh=0.495\,Re^{1/3}Sc^{1/2},\qquad Re=\frac{2a|\mathbf v|}{\nu_a},\qquad Sc=\frac{\nu_a}{D_v},
$$

where $D_v$ is the diffusivity of the solvent vapor in air. The mass flux from the surface and the loss of volume of the segment are

$$
j=\frac{Sh\,D_v}{2a}\,\Delta c,\qquad
\frac{dV_k}{dt}=-\frac{2\pi a\,l\,j}{\rho_s}=-\frac{\pi\,l\,Sh\,D_v\,\Delta c}{\rho_s},
$$

with $\rho_s$ the density of the solvent and $\Delta c$ the difference between the vapor density at the surface and far from it (g cm$^{-3}$). The polymer volume $V_p$ stays constant, so $\varphi=V_p/V$ rises. Evaporation stops when $\varphi=\varphi_{max}$ (`udio_polimera_suho`, default 0.9), which is Yarin's criterion (solvent mass fraction 0.1).

The part that differs from JETSPIN is the driving force $\Delta c$. JETSPIN takes $\Delta c=c_{eq}(T)(1-RH)$ with the vapor pressure of water (Yarin's example is an aqueous PEO solution). The Python code computes:

$$
\Delta c=k_{isp}\left[a_s\sum_{i\ne water}x_i\,\rho^{sat}_i(T)+\max\!\left(a_s\,x_w\,\rho^{sat}_w(T)-RH\,\rho^{sat}_w(T),\;0\right)\right],\qquad
a_s=\frac{1-\varphi}{1-\varphi_0}.
$$

- $x_i$ are the mole fractions of the solvents in the mixture and $\rho^{sat}_i$ the saturated-vapor densities of the pure solvents: this is Raoult's law for a solvent mixture (Chapter 5).
- The humidity of the air opposes only the evaporation of water; organic solvents evaporate into air that contains none of their vapor.
- $a_s$ is the solvent activity, equal to 1 at the start and decreasing linearly as the fiber loses solvent. It is a simple substitute for the drop in vapor pressure above a concentrated polymer solution (it is not the Flory–Huggins expression).
- A lower limit $Sh\ge0.3$ is introduced so that evaporation does not stop when a bead is at rest.
- $k_{isp}$ (`k_isparavanje`) is a calibration factor.

Simplifications to be aware of: the composition of the solvent mixture is kept constant (in the model the more volatile component does not leave faster), the temperature of the fiber equals the ambient temperature (no evaporative cooling), and moisture uptake and pore formation are not modelled.

## 3.6 Nozzle: perturbation, inflow and insertion of beads

**Perturbation.** The nozzle moves on a circle of radius $A$ with angular velocity $\omega$: $y_n=A\cos\omega t$, $z_n=A\sin\omega t$ (default $A$ = 10 µm, frequency 1.6 kHz). This seeds the bending instability and is taken from JETSPIN (Section 2.2, after Coluzza et al. 2014).

**Initial condition.** One bead at $x=l_{step}$, with velocity $v_s=Q/(\pi a_0^2)$, volume $\pi a_0^2 l_{step}$ and charge $(I/Q)\,\pi a_0^2 l_{step}$.

**"jetspin" mode (as in the original code).** When the last bead has moved $2l_{step}$ away from the nozzle, a new one is inserted at the distance $l_{step}$, with volume $\pi a_0^2 l_{step}$, charge $(I/Q)V$ and velocity $v_s+\tfrac12(v_{last}-v_s)$ (JETSPIN eq. 2.23). The jet radius at the nozzle is prescribed ($a_0$).

**"protok" (flow) mode (new, default).** Volume and charge enter the segment at the nozzle continuously:

$$
\frac{dV_{last}}{dt}=Q,\qquad \frac{dV_{p,last}}{dt}=\varphi_0Q,\qquad \frac{dq_{last}}{dt}=I .
$$

When the segment has grown to $2l_{step}$, it is split: the new bead receives the fraction $f=l_{step}/l$ of the volume, polymer and charge, and the velocity $\tfrac12 v_{last}$. The jet radius at the nozzle is thus no longer an input but follows from the balance between the flow rate and the speed at which the field draws the jet away ($\pi a^2 v\approx Q$), and the charge per volume equals $I/Q$. Mass and charge are conserved exactly. This is the main conceptual difference from JETSPIN, because it links the model to two quantities that are actually set and measured in the laboratory: the flow rate and the current.

## 3.7 Collector (new)

JETSPIN removes a bead that reaches the collector from the calculation and writes it to a file. In the Python code a bead that crosses the plane $x=h$:

1. is written to the deposit record (time, position $y,z$, dry and wet radius, polymer fraction, segment length, arrival speed),
2. loses its charge (the collector is grounded),
3. stays pinned at $x=h$ with zero velocity, but remains part of the chain, so the fiber still in flight stays attached to the fiber already laid down.

It is removed from the chain only when it reaches its end. If more than 40 pinned beads accumulate behind the free end, the end is discarded (the parts closer to the collector than 2 cm are recorded as deposited).

From the deposit record the following are computed (`statistika_depozita`): the mat diameter as twice the 95th percentile of the radial distance $\sqrt{y^2+z^2}$, the dry fiber diameter $2\sqrt{V_p/(\pi l)}$ (median, 10th and 90th percentile), the median arrival speed, the median polymer fraction and the fraction of "wet" fibers ($\varphi<0.98\,\varphi_{max}$).

## 3.8 Refinement and coarsening of the chain

**Refinement.** Every 50 steps a segment longer than $l_{ref}$ (`profinjenje_cm`, default 0.5 cm) is split in two: the new bead is placed at the midpoint, with the average velocity; the volume, polymer and charge are halved, and the stress is copied. The idea comes from JETSPIN's dynamic refinement (Lauricella et al., J. Comput. Sci. 2016), but the implementation is different: JETSPIN rediscretizes the whole jet with a uniform step using Akima splines, whereas here a single segment is halved locally by linear interpolation.

**Coarsening (new).** Every 10 steps neighbouring beads are merged if they have almost collided ($l<0.3\,l_{step}$), if there are more beads than allowed (`max_perli`, default 220) and the segments are short, or if both segments are dry and short (stiff short segments otherwise determine the time step). Volume, polymer, charge and momentum are conserved in the merge, and the stress is set so that the tension in the fiber stays the same. JETSPIN has no such step.

## 3.9 Numerical integration

**Scheme.** Semi-implicit (symplectic) Euler scheme:

$$
\mathbf v^{n+1}=\mathbf v^{n}+\frac{\mathbf F^{n}}{m}\Delta t,\qquad \mathbf r^{n+1}=\mathbf r^{n}+\mathbf v^{n+1}\Delta t ,
$$

followed by the implicit transverse drag, the noise, the exact stress relaxation, evaporation, inflow, the collector and, where needed, refinement and coarsening. The scheme is first-order accurate in time.

**Adaptive time step.**

$$
\Delta t=\min\!\left(\Delta t_{max},\;\frac{0.2}{\omega_{max}},\;0.1\sqrt{\frac{l_{min}}{|\mathbf a|_{max}}}\right),\qquad
\omega_k^2=\frac{G_k}{\rho\,l_k^2},\qquad \Delta t_{max}=10^{-6}\ \mathrm s .
$$

The second condition is the stability condition for elastic waves along the fiber (wave speed $\sqrt{G/\rho}$, hence a Courant number of 0.2). The third limits the displacement of a bead due to acceleration to a fraction of the shortest segment.

**Coulomb forces with multiple time steps.** The sum over all pairs is $O(n^2)$ and is the most expensive part of the calculation. The forces from 8 neighbours on each side (by index in the chain) are computed in every step. The field of all more distant beads is stored and refreshed every 10 steps and after every change in the number of beads; between refreshes it is kept constant. The idea is the same as in JETSPIN v1.21 (Streett et al.), but the implementation is simpler: JETSPIN uses a Verlet neighbour list by distance and a linear extrapolation of the distant forces.

**Comparison with JETSPIN.** JETSPIN offers the Euler, Heun and fourth-order Runge–Kutta schemes with a constant step, and the Platen scheme for the stochastic case. The Python code has a single lower-order scheme, but with an adaptive step and an implicit treatment of the stiff terms (relaxation, transverse drag).

**Implementation.** The core is a single function compiled with Numba (`@njit`). The random-number generator has a fixed seed, so the results are reproducible.

# 4. From laboratory quantities to model parameters (`model/sustav.py`)

This whole chapter is new relative to JETSPIN, which requires the charge density, viscosity, modulus and radius $a_0$ directly as input.

## 4.1 Critical voltage and regimes

The voltage at which the meniscus turns into a Taylor cone and ejects a jet is computed after Smith (1986) for the needle–plate geometry:

$$
U_{crit}=0.707\,\sqrt{\frac{2\gamma\,r\cos\theta_T}{\varepsilon_0}}\;\ln\frac{4h}{r},\qquad \theta_T=49.3^\circ,
$$

where $\gamma$ is the surface tension, $r$ the needle radius (from the gauge G) and $h$ the distance. For $U<U_{crit}$ the model reports "dripping" and the jet is not simulated; for $1\le U/U_{crit}<2.6$ "stable cone and jet"; above 2.6 "cone recedes into the needle". The limit 2.6 is empirical. For PCL in a mixture of formic and acetic acid about 6.1 kV is obtained, which agrees with the experiments (at 8 kV fibers form only partially).

**Choice of needle (G8 to G30).** The needle is specified by its gauge on the Birmingham scale (`igla_G`, default G21; in the interactive program the "Needle / G" slider, in `animacija.py` the option `--igla`). The diameters are read from the table `IGLE_MM` in `model/sustav.py`, which contains the nominal diameters of regular-wall needles:

| Gauge | Outer diameter / mm | Inner diameter / mm |
|---|---|---|
| G8 | 4.191 | 3.429 |
| G9 | 3.759 | 2.997 |
| G10 | 3.404 | 2.692 |
| G11 | 3.048 | 2.388 |
| G12 | 2.769 | 2.159 |
| G13 | 2.413 | 1.804 |
| G14 | 2.108 | 1.600 |
| G15 | 1.829 | 1.372 |
| G16 | 1.651 | 1.194 |
| G17 | 1.473 | 1.067 |
| G18 | 1.270 | 0.838 |
| G19 | 1.067 | 0.686 |
| G20 | 0.908 | 0.603 |
| G21 | 0.819 | 0.514 |
| G22 | 0.718 | 0.413 |
| G23 | 0.641 | 0.337 |
| G24 | 0.565 | 0.311 |
| G25 | 0.514 | 0.260 |
| G26 | 0.464 | 0.260 |
| G27 | 0.413 | 0.210 |
| G28 | 0.362 | 0.184 |
| G29 | 0.337 | 0.184 |
| G30 | 0.311 | 0.159 |

Thin-wall needles and needles of individual manufacturers have a somewhat larger opening; the actual inner diameter is then entered directly (`unutarnji_promjer_igle_mm`). The inner radius enters the model, as $r$ in the expression above, so a thicker needle has a higher critical voltage: for PCL in a mixture of formic and acetic acid at $h=13$ cm one obtains 11.8 kV for G8, 7.2 kV for G18, 6.1 kV for G21 and 3.9 kV for G30. Through the ratio $U/U_{crit}$ the needle thus changes the cone regime and the jet current (Section 4.2): at the same voltage a thinner needle gives a larger current, a more strongly charged jet and somewhat thinner fibers (in a trial calculation at 16.8 kV the median was 690 nm for G8 and 540 nm for G30). The outer diameter is used only for drawing the needle. The initial jet radius $a_0$ does not depend on the needle, because the jet leaves from the tip of the cone and not from the full opening; it is only limited by the radius of the opening.

Smith's expression was derived for thin capillaries. For the thickest needles (G8 to G12, opening 2 to 3.4 mm) the opening is comparable to the capillary length of the solution (about 2 mm), so the solution can flow out and drip under its own weight, which the model does not describe; for these the critical voltage is only indicative.

## 4.2 Jet current

The charge carried by the jet is determined by the current $I$. If the current has not been measured, it is estimated with the scaling law of Fernández de la Mora and Loscertales (1994) for the cone-jet:

$$
I=k_{naboj}\;f(\varepsilon)\sqrt{\frac{\gamma KQ}{\varepsilon}}\;\frac{U}{U_{crit}},\qquad f(\varepsilon)\approx\min(18,\;0.45\,\varepsilon),
$$

with $K$ the conductivity and $\varepsilon$ the relative permittivity of the solution. Two additions are not part of the original law: the linear dependence on $U/U_{crit}$ (the original law does not depend on the voltage) and the calibration factor $k_{naboj}$ (default 0.15). Both are empirical and should be described as such. If the current has been measured (`struja_nA`), it is used directly and the estimate is not needed. The charge density is $I/Q$; for the PCL template at 16.8 kV and 14 µL/min about 200 nA is obtained, i.e. 0.85 C/L.

## 4.3 Other conversions

- Field: $E=U/h$.
- Solution density and polymer volume fraction from the mass fraction $w$: $\dfrac1\rho=\dfrac{w}{\rho_p}+\dfrac{1-w}{\rho_s}$, $\varphi_0=w\rho/\rho_p$ (ideal mixing of volumes).
- Temperature dependence of the viscosity (Arrhenius): $\mu(T)=\mu(T_{ref})\exp\!\left[\dfrac{E_a}{R}\left(\dfrac1T-\dfrac1{T_{ref}}\right)\right]$, default $E_a$ = 20 kJ/mol (estimate).
- Modulus: $G_0=\mu/\theta$.
- Air: $\rho_a=1.204\cdot10^{-3}\,(293.15/T)$ g cm$^{-3}$, $\nu_a=0.1516\,(T/293.15)^{1.75}$ cm$^2$ s$^{-1}$.
- Water condensation index: $RH\,p_w(T)/p_{solvent}(T)$, an indicator of the risk of pore formation (cf. Zhang et al. 2020). It is only printed and does not enter the dynamics.

The solution viscosity, conductivity and relaxation time in the templates are order-of-magnitude estimates and should be replaced with measured values (rheometer, conductivity meter, CaBER).

# 5. Solvent properties (`model/otapala.py`)

The table contains 11 solvents (water, formic and acetic acid, DMF, DMSO, dichloromethane, chloroform, acetone, ethanol, methanol, THF) with molar mass, density, boiling point, dipole moment, permittivity, surface tension, viscosity and vapor pressure at 25 °C. The values are rounded literature values and should be checked against the source before publication.

**Vapor pressure (Clausius–Clapeyron through two points).**

$$
p(T)=101.325\ \mathrm{kPa}\cdot\exp\!\left[-\frac{\Delta H}{R}\left(\frac1T-\frac1{T_v}\right)\right],\qquad
\Delta H=\frac{R\,\ln(101.325/p_{25})}{1/298.15-1/T_v},
$$

and if $p_{25}$ is not known, Trouton's rule $\Delta H\approx88\,T_v$ J/mol (the error can then be a factor of 2 to 3). Here $T_v$ is the boiling point. The density of the saturated vapor follows from the ideal-gas equation: $\rho^{sat}=pM/(RT)$.

**Vapor diffusivity in air (Fuller, Schettler, Giddings).**

$$
D_v=\frac{10^{-3}\,T^{1.75}\sqrt{1/M+1/28.97}}{p\left[(\Sigma v)^{1/3}+19.7^{1/3}\right]^2}\ \ \mathrm{cm^2\,s^{-1}},\quad p=1\ \mathrm{atm}.
$$

The diffusion volume of the molecule $\Sigma v$ is summed over the atoms (C 15.9; H 2.31; O 6.11; N 4.54; Cl 21.0; S 22.9; ring −18.3), and the atoms are counted by RDKit from the SMILES. A note for citation: these atomic contributions and the value 19.7 for air correspond to the revised table (Fuller, Ensley, Giddings, J. Phys. Chem. 73 (1969) 3679), not to the original 1966 paper that is cited in `LITERATURA.md`.

**RDKit.** The molar mass, TPSA, logP, molar refractivity and the number of hydrogen-bond donors and acceptors are computed from the structure. For a solvent that is not in the table the dipole moment is estimated from Gasteiger partial charges and a single 3D conformer (MMFF): $\mu=4.803\,\left|\sum_iq_i\mathbf r_i\right|$ D. This estimate is rough.

**Permittivity (Onsager).** For a solvent outside the table the following is solved:

$$
\frac{(\varepsilon-n^2)(2\varepsilon+n^2)}{\varepsilon\,(n^2+2)^2}=\frac{N\mu^2}{9\,\varepsilon_0k_BT},
$$

where $N$ is the number density of the molecules and $n^2$ follows from the molar refractivity (Lorentz–Lorenz). It is valid for non-associated liquids; it underestimates for water, alcohols and acids.

**Mixing rules (ideal mixture).** The composition is given by volume ratios. The density and the permittivity are computed as volume averages; the dipole moment, surface tension, boiling point, vapor pressure and diffusivity as mole averages; the viscosity as the mole average of the logarithms (Arrhenius rule). The saturated vapor of the mixture is $\sum_ix_i\rho^{sat}_i$ (Raoult), with water treated separately because of the humidity. Real mixtures (especially of acids and water) deviate from these rules, so measured values take precedence.

# 6. Statistical model: DoE/RSM (`rsm/`, `run_rsm.py`)

**Coding.** Every factor is mapped onto $[-1,1]$: $x_i=(X_i-X_{i,mid})/\Delta_i$, where the centre and the half-range are taken from the smallest and the largest value in the table of experiments.

**Model.** Full quadratic polynomial:

$$
y=b_0+\sum_ib_ix_i+\sum_{i<j}b_{ij}x_ix_j+\sum_ib_{ii}x_i^2+\epsilon .
$$

**Estimation.** Ordinary least squares, $\hat{\mathbf b}=(\mathbf X^T\mathbf X)^{-1}\mathbf X^T\mathbf y$. With $n$ experiments and $p$ terms:

$$
SSE=\sum(y_i-\hat y_i)^2,\quad SST=\sum(y_i-\bar y)^2,\quad MSE=\frac{SSE}{n-p},\quad
se(b_j)=\sqrt{MSE\,[(\mathbf X^T\mathbf X)^{-1}]_{jj}},
$$

$$
R^2=1-\frac{SSE}{SST},\qquad R^2_{adj}=1-\frac{SSE/(n-p)}{SST/(n-1)},\qquad
F=\frac{(SST-SSE)/(p-1)}{MSE}.
$$

The significance of an individual term is tested with a t-test, $t_j=b_j/se(b_j)$ with $n-p$ degrees of freedom, and the significance of the model with an F-test. The predicted $R^2$ is computed from PRESS through the diagonal of the projection matrix $\mathbf H=\mathbf X(\mathbf X^T\mathbf X)^{-1}\mathbf X^T$:

$$
PRESS=\sum_i\left(\frac{e_i}{1-h_{ii}}\right)^2,\qquad R^2_{pred}=1-\frac{PRESS}{SST}.
$$

Note: the files `anova_*.csv` contain the coefficients, standard errors and t-test p-values per term, with the F-test of the whole model in the summary. The partition of the sum of squares by term and the lack-of-fit test, which Design-Expert provides, are not built in.

**In addition.** Backward elimination of non-significant terms at a given $\alpha$, respecting the hierarchy (a linear term is not dropped while its square or an interaction is present). The optimum within the studied range is searched for with the SLSQP method from 50 random starting points, with an optional lower bound on the response (e.g. width > 1 cm, to avoid the region without fibers). A measured/predicted plot and contours for pairs of factors are drawn.

**Data sets and results.** PCL (CCD, 20 experiments), PCL + gelatin (CCD), gelatin (Box–Behnken, 4 factors), Krhlanko et al. 2025 (20 experiments). For PCL, with A = voltage, B = distance, C = flow rate:

$$
\text{width/cm}=18.21+5.13A+3.26B+1.03C+2.88AB-0.78AC-1.82BC-5.12A^2-4.42B^2+2.88C^2,
$$

with $R^2$ = 0.851, adjusted $R^2$ = 0.716 and predicted $R^2$ = 0.000 ($F$ = 6.32, $p$ = 0.004). The voltage, the distance and their squares are significant. A predicted $R^2$ around zero (and negative for the height and for the Krhlanko set) means that the full quadratic model describes the measured points well but predicts new ones poorly; this should be stated in a paper. According to the record in `README.md`, the same equation as in Design-Expert was obtained for the Krhlanko 2025 set.

**Published sources of the experiments.** The PCL set (12 % PCL in formic acid : acetic acid 1:1) is published in Dragun et al. [18]; the coded equation given there and its $R^2$ = 0.8505 and adjusted $R^2$ = 0.7160 agree, within rounding, with the equation above. That paper also compares the fibers from this solvent pair with fibers from dichloromethane : DMF (mean diameter 247 nm against 394 nm), which is the kind of SEM measurement against which the fiber diameter of the physical model should be checked. An earlier paper of the same group [19] applies the same approach (20 experiments, mat height and width as the responses) to 10 % PCL in dichloromethane : DMF 9:1, with the voltage from 6 to 17 kV, the distance from 7 to 13 cm and the flow rate from 10 to 17 × 10⁻³ mL/min, and reports a negative predicted $R^2$ (−0.51) for the height, in line with the remark above. Its table of experiments is not among the supplied data sets; it can be added in the way described in the user manual. Electrospun PCL as a carrier of antimicrobial nanoparticles, an application studied by the same group, is described in [20].

# 7. Comparison of the physical model with the experiments and calibration (`kalibracija.py`)

For each experiment in the table the jet is simulated for a given time (the first quarter of the deposit is discarded as a transient), the mat diameter (95 %) is computed and compared with the mean of the measured width and height and with the RSM prediction. The correlation, the mean model/experiment ratio and the RMSE are computed. The parameters that cannot be measured directly ($k_{naboj}$, $k_{otpor}$, $k_{isparavanje}$, field divergence, noise) are searched over a given grid, and the combination with the smallest RMSE is considered the best.

**Result for PCL (20 experiments)**, from `rezultati/kalibracija/pcl/`:

| $k_{naboj}$ | $k_{otpor}$ | correlation | mean model/experiment ratio | RMSE / cm |
|---|---|---|---|---|
| 0.3 | 0.15 | −0.18 | 0.42 | 11.2 |
| 0.3 | 0.05 | −0.02 | 0.32 | 11.6 |
| 0.6 | 0.15 | −0.16 | 0.46 | 10.6 |
| 0.6 | 0.05 | −0.21 | 0.36 | 11.2 |

The conclusion should be stated openly: the physical model currently **does not quantitatively predict** the size of the mat on the collector. Its mat is two to three times narrower than the measured one, and the correlation with the measurements is practically zero. The model correctly gives an increase of the width with distance, but at a higher voltage its mat narrows (the jet flies faster), whereas in the experiments it widens. RSM should be used to predict the mat dimensions; the physical model serves for understanding trends (viscosity, evaporation, humidity, solvent) and for visualization. The fiber diameter (300–1100 nm) and the arrival speed (2–25 m/s) are in a realistic range, but have not been checked against SEM measurements.

# 8. Visualization (`interaktivno.py`, `animacija.py`, `vizualizacija/prikaz.py`)

The display has a 3D view (needle, jet coloured by polymer fraction from wet to dry, collector), the enlarged cone, a view of the collector with a circle that encloses 95 % of the fibers, and a text summary. The sliders change 14 quantities (voltage, distance, flow rate, needle from G8 to G30, mass fraction, viscosity, relaxation time, conductivity, solvent ratio, temperature, humidity and three calibration factors); the jet continues with the new conditions.

The shape of the Taylor cone in the picture is **schematic**: it depends only on the ratio $U/U_{crit}$ (a pendant drop below 1, a cone with a half-angle of 49.3° that shortens with increasing voltage) and is not solved from the balance of forces. It is not a result of the model and must not be presented as such in a paper.

# 9. Verification against the original JETSPIN

The comparison uses the unmodified JETSPIN v1.22 (commit 9d013c1), which is obtained and built separately (`jetspin/README.md`); the build used here passed JETSPIN's own test on all 8 of its examples. The script `jetspin_ref.py` writes JETSPIN's `input.dat` from the same `Sustav` object (the same $a_0$, nozzle velocity $Q/\pi a_0^2$, charge density $I/Q$, viscosity, modulus, surface tension, voltage, distance and perturbation), runs JETSPIN and reads from `bead.dat` the beads that have landed on the collector. The script prints JETSPIN's results; the comparison with the Python model is done by hand.

The Python model in the mode `nacin="jetspin"` (uniform field, constant $a_0$, no air drag) was compared with JETSPIN on its example 3 (PVP). According to the record in `README.md`:

| Quantity | Python ("jetspin" mode) | JETSPIN v1.22 |
|---|---|---|
| arrival at the collector | about 12 ms | about 11 ms |
| lateral deflection | 2.4 cm | 3.9 cm |
| number of beads | 77 | 112 |

The agreement is approximate: the flight time matches within about ten percent, while the deflection and the number of beads differ because the bead insertion, the integrator and the time step differ. These numbers were not recomputed when this document was written; they are taken from the existing record. For a paper a more systematic check should be made: more examples, a comparison of the trajectory and of the radius along the jet, and a study of convergence with the bead step and the time step.

# 10. Overview: what is taken over and what is new

| Part of the model | Origin | Status in the Python code |
|---|---|---|
| Chain of beads, Maxwell elements | Reneker et al. 2000; JETSPIN | taken over |
| Viscoelastic force, gravity, uniform field | Reneker et al. 2000; JETSPIN | taken over |
| Surface tension | Reneker et al. 2000; JETSPIN | taken over, curvature from the difference of tangents |
| Coulomb with the charge on a ring, nozzle charge | JETSPIN | taken over |
| Circular nozzle perturbation, bead insertion at $2l_{step}$ | JETSPIN | taken over ("jetspin" mode) |
| Longitudinal air drag | JETSPIN (Mech. Res. Commun. 2015) | taken over |
| Sherwood correlation, $\mu(\varphi)$, $\theta(\varphi)$, drying threshold | Yarin et al. 2001; JETSPIN v1.22 | taken over, with the volume instead of the mass fraction |
| Coulomb with multiple time steps | idea from JETSPIN v1.21 | simplified own implementation |
| Splitting of long segments | idea from JETSPIN v1.21 | own implementation (halving, without splines) |
| Random disturbance | idea from JETSPIN | lateral only, simpler integrator |
| Inflow of volume and charge ($Q$, $I$), variable radius at the nozzle | — | new |
| Current from the solution properties, critical voltage, regimes | de la Mora and Loscertales 1994; Smith 1986 | new in this context, with empirical additions |
| Needle–plate field | — | new (approximation with a point charge and an image charge) |
| Transverse air drag, implicit | White (cylinder) | new; JETSPIN's "lift" term is not built in |
| Evaporation of a solvent mixture: Raoult, activity, humidity for water only | — | new |
| Vapor pressure, diffusivity, RDKit, Onsager, mixing rules | Clausius–Clapeyron, Fuller, Onsager | new in this context |
| Modulus limit, finite extensibility, solidification | — | new (phenomenological) |
| Exact stress relaxation, adaptive step | — | new |
| Collector with a pinned fiber and the deposit record | — | new |
| Merging of beads | — | new |
| RSM module, comparison with experiments, interactive display | — | new |
| Herschel–Bulkley, Kelvin–Voigt, time-dependent field, Lorentz force, nanoparticles, MPI | JETSPIN | not built in |

A note on versions: the paper in Comput. Phys. Commun. 197 (2015) describes the first version of JETSPIN. Air drag, the stochastic term, dynamic refinement, multiple time steps and evaporation were added in later versions (1.21 from 2016 and 1.22 from 2017) and are described in later papers of the same group and in the v1.22 manual. If you attribute one of these components to JETSPIN in a paper, cite the corresponding later paper or the manual in addition to the 2015 paper.

# 11. Limitations that should be stated in a paper

1. The size of the mat on the collector is not quantitatively reliable (Chapter 7).
2. The viscosity, conductivity and relaxation time of the solutions are estimates, and $k_{naboj}$, $k_{otpor}$, $k_{isparavanje}$, $w$, $R_0$, the noise, $a_c$ and $G_{dry}$ are calibration or phenomenological parameters without an independent measurement.
3. The electric field is not solved from the Laplace equation; the charge of the jet does not affect the field of the electrodes; the current depends on the voltage through an empirical rule.
4. Evaporation: constant composition of the solvent mixture, isothermal, linear activity; humidity only slows the evaporation of water.
5. There is no jet branching, no break-up into droplets (Rayleigh–Plateau), no chain-entanglement criterion and no multiple jets.
6. The integrator is first order; convergence with the bead step and the time step has not been studied systematically.
7. The agreement with JETSPIN has been checked on one example and is approximate.
8. The tabulated values of the solvent properties and the page numbers of the classic references should be checked before publication.

# 12. Suggested wording for a paper

It is correct to say that this is a new implementation of the equations of the JETSPIN model in Python, with extensions, and not a translation of the original code. Example:

> "The jet dynamics were simulated with in-house Python code (accelerated with the Numba compiler) that solves the equations of the discrete Lagrangian model of Reneker et al. [1] in the form used in the JETSPIN program [2]: the jet is represented by a series of charged beads connected by Maxwell viscoelastic elements and acted on by the external electric field, Coulomb repulsion, the viscoelastic force, surface tension, gravity and air drag. Solvent evaporation and the increase in viscosity are described after Yarin et al. [3]. Relative to JETSPIN the model is extended with an inflow of volume and charge through the nozzle determined by the flow rate and the jet current, an estimate of the current from the solution properties [4], the critical voltage for jet formation [5], a non-uniform needle–plate field, transverse air drag, and the evaporation of a solvent mixture based on the vapor pressures and diffusivities of the components. The implementation was checked by comparison with the original JETSPIN v1.22 on an example from its documentation."

JETSPIN's source code and executables are not distributed with this code; JETSPIN remains under its own license (OSL-3.0) and is cited as the source of the model.

When the supplied PCL experiments (`data/pcl.csv`) are used, for the statistical model or for the comparison with the physical model, the paper in which they are published [18] should be cited as well.

# 13. References

1. D. H. Reneker, A. L. Yarin, H. Fong, S. Koombhongse, Bending instability of electrically charged liquid jets of polymer solutions in electrospinning, J. Appl. Phys. 87 (2000) 4531–4547.
2. M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi, JETSPIN: A specific-purpose open-source software for simulations of nanofiber electrospinning, Comput. Phys. Commun. 197 (2015) 227–238.
3. A. L. Yarin, S. Koombhongse, D. H. Reneker, Bending instability in electrospinning of nanofibers, J. Appl. Phys. 89 (2001) 3018–3026.
4. J. Fernández de la Mora, I. G. Loscertales, The current emitted by highly conducting Taylor cones, J. Fluid Mech. 260 (1994) 155–184.
5. D. P. H. Smith, The electrohydrodynamic atomization of liquids, IEEE Trans. Ind. Appl. IA-22 (1986) 527–535.
6. G. I. Taylor, Disintegration of water drops in an electric field, Proc. R. Soc. Lond. A 280 (1964) 383–397.
7. M. Lauricella, G. Pontrelli, I. Coluzza, D. Pisignano, S. Succi, Different regimes of the uniaxial elongation of electrically charged viscoelastic jets due to dissipative air drag, Mech. Res. Commun. 69 (2015) 97–102.
8. M. Lauricella, G. Pontrelli, D. Pisignano, S. Succi, Nonlinear Langevin model for the early-stage dynamics of electrospinning jets, Mol. Phys. 113 (2015) 2435–2441.
9. M. Lauricella, G. Pontrelli, D. Pisignano, S. Succi, Dynamic mesh refinement for discrete models of jet electro-hydrodynamics, J. Comput. Sci. 17 (2016) 325–333.
10. I. Coluzza, D. Pisignano, D. Gentili, G. Pontrelli, S. Succi, Ultrathin fibers from electrospinning experiments under driven fast-oscillating perturbations, Phys. Rev. Applied 2 (2014) 054011.
11. A. Ziabicki, H. Kawai (eds.), High-Speed Fiber Spinning: Science and Engineering Aspects, Krieger, 1991.
12. W. B. Streett, D. J. Tildesley, G. Saville, Multiple time-step methods in molecular dynamics, Mol. Phys. 35 (1978) 639–648.
13. E. N. Fuller, P. D. Schettler, J. C. Giddings, A new method for prediction of binary gas-phase diffusion coefficients, Ind. Eng. Chem. 58 (5) (1966) 18–27; E. N. Fuller, K. Ensley, J. C. Giddings, J. Phys. Chem. 73 (1969) 3679–3685.
14. L. Onsager, Electric moments of molecules in liquids, J. Am. Chem. Soc. 58 (1936) 1486–1493.
15. F. M. White, Viscous Fluid Flow, McGraw-Hill (correlation for the drag coefficient of a cylinder).
16. B. Zhang et al., An empirical model to evaluate the effects of environmental humidity on the formation of wrinkled, creased and porous fibre morphology from electrospinning, Sci. Rep. 10 (2020).
17. JETSPIN User Manual, v1.22 (2017), distributed with JETSPIN (github.com/nanojets/jetspin).
18. D. D. Dragun, K. Kuzman, M. Blažek, P. Popović, F. Radovanović-Perić, I. Rezić Meštrović, F. Faraguna, E. Meštrović, Electrospinning of polycaprolactone membranes using green solvents for organ-on-a-chip applications, Polymers 18 (12) (2026) 1547. https://doi.org/10.3390/polym18121547
19. I. Rezić Meštrović, M. Somogyi Škoc, D. D. Dragun, P. Glagolić, E. Meštrović, Sustainable solutions for producing advanced biopolymer membranes—from net-zero technology to zero waste, Polymers 17 (11) (2025) 1432. https://doi.org/10.3390/polym17111432
20. M. Somogyi Škoc, E. Meštrović, P.-A. Mouthuy, I. Rezić, Synthesis, characterization and application of advanced antimicrobial electrospun polymers, Polymers 16 (17) (2024) 2443. https://doi.org/10.3390/polym16172443

References 1 to 3 and 7 to 11 are taken from the reference list of the JETSPIN manual. The page numbers of references 4 to 6, 9 and 12 to 16 were given from memory and should be checked before publication. References 18 to 20 are papers of the authors' group; their bibliographic data and DOIs were checked against the publisher's pages and PubMed Central on 19 December 2026.
