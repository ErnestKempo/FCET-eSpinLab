# Literature and the choice of model parameters

## What the literature says about the importance of the parameters
| Parameter | Effect | In the model |
|---|---|---|
| Polymer concentration / viscosity | strongest influence on the fiber diameter; too low gives droplets and beads | yes: viscosity, mass fraction, relaxation time |
| Voltage | threshold for jet formation; a higher voltage stretches more, too high disrupts the cone | yes: critical voltage, field, current |
| Flow rate | a higher flow rate gives thicker fibers and wet fibers | yes: inflow of volume |
| Needle–collector distance | too small: the fibers arrive wet | yes: flight time, drying |
| Conductivity | higher conductivity gives thinner fibers | yes: jet current |
| Surface tension | voltage threshold; jet stability | yes |
| Permittivity / dipole moment of the solvent | higher permittivity gives thinner fibers (PCL: Luo et al.) | yes: through the current |
| Volatility (boiling point, vapor pressure) | fast drying gives thicker fibers and clogging; slow drying gives wet, fused fibers | yes: evaporation |
| Temperature | changes viscosity and evaporation | yes |
| Relative humidity | pores and roughness with hydrophobic polymers; slower drying in aqueous systems | partly (drying of water + index) |
| Polymer molecular mass, chain entanglement | boundary between droplets, beads and fibers | no (suggested as the next step) |
| Needle diameter | affects the voltage threshold | yes (critical voltage) |

## Recommended parameters for the model (assessment)
1. **Must be measured**: the solution viscosity (and its dependence on concentration), the conductivity, the surface tension.
   These are the three quantities that determine the outcome in all reviews and models, and they are currently estimated.
2. **From tables/RDKit**: boiling point, vapor pressure, permittivity, dipole moment, vapor diffusivity.
3. **Environment**: it is worth recording the temperature and humidity with every experiment; without that their
   influence cannot be calibrated.
4. **To add later**: the molecular mass and an entanglement criterion (Shenoy et al. 2005) for the
   droplet/bead/fiber boundary; a measurement of the jet current (it determines the charge directly and removes k_naboj).
5. **Outputs for comparison**: besides the mat dimensions, measure the fiber diameter from SEM; it is a much more
   sensitive check of the model than the mat size.

## Sources
Model and equations:
- Lauricella, Pontrelli, Coluzza, Pisignano, Succi. JETSPIN: A specific-purpose open-source software for
  simulations of nanofiber electrospinning. Comput. Phys. Commun. 197 (2015) 227–238. Code: github.com/nanojets/jetspin
- Reneker, Yarin, Fong, Koombhongse. Bending instability of electrically charged liquid jets of polymer
  solutions in electrospinning. J. Appl. Phys. 87 (2000) 4531.
- Yarin, Koombhongse, Reneker. Bending instability in electrospinning of nanofibers. J. Appl. Phys. 89 (2001) 3018.
- Fernández de la Mora, Loscertales. The current emitted by highly conducting Taylor cones. J. Fluid Mech. 260 (1994) 155.
- Smith. The electrohydrodynamic atomization of liquids. IEEE Trans. Ind. Appl. IA-22 (1986) 527.
- Taylor. Disintegration of water drops in an electric field. Proc. R. Soc. A 280 (1964) 383.
- Fuller, Schettler, Giddings. Ind. Eng. Chem. 58 (1966) 18 (vapor diffusivity).

Recent papers reviewed for the choice of parameters:
- Roldán et al. FibreCastML: An Open Web Platform for Predicting Electrospun Nanofibre Diameter
  Distributions. arXiv:2601.04873 (2026). 68 538 measurements from 1 778 papers; the solution concentration is
  the dominant factor; the inputs are process parameters only.
- Roldán, Reeves, Cooper, Andrews. Machine learning to predict morphology, topography and mechanical
  properties of sustainable gelatin-based electrospun scaffolds. Sci. Rep. 14 (2024) 21017.
  Gelatin in acetic acid/water/DMSO: the acetic acid fraction has the largest influence on morphology.
- Zhao et al. Electrospun nanofibers and their application as sensors for healthcare.
  Front. Bioeng. Biotechnol. 13 (2025) 1533367 (review of the influence of the parameters).
- Zhang, Davoodi, Li, Liu, Wang, Huang. An empirical model to evaluate the effects of environmental humidity
  on the formation of wrinkled, creased and porous fibre morphology from electrospinning. Sci. Rep. 10 (2020).
  The ratio of the tendency of water to condense to the solvent vapor pressure (Antoine) determines pore formation.
- Luo, Stride, Edirisinghe. Mapping the influence of solubility and dielectric constant on electrospinning
  polycaprolactone solutions. Macromolecules 45 (2012) 4669.

Papers of the authors' group (experimental basis of the program):
- Dragun, Kuzman, Blažek, Popović, Radovanović-Perić, Rezić Meštrović, Faraguna, Meštrović. Electrospinning of
  Polycaprolactone Membranes Using Green Solvents for Organ-on-a-Chip Applications. Polymers 18 (12) (2026) 1547.
  https://doi.org/10.3390/polym18121547. Source of the supplied PCL experiments (`data/pcl.csv`, system
  `pcl_12_mravlja_octena`): 12 % PCL in formic : acetic acid 1:1, central composite design with 20 experiments;
  the equation and R² in the paper agree with those computed by `run_rsm.py`. Fibers from this solvent pair are
  thinner than those from dichloromethane : DMF (mean 247 nm against 394 nm), a value for checking the fiber
  diameter of the physical model.
- Rezić Meštrović, Somogyi Škoc, Dragun, Glagolić, Meštrović. Sustainable Solutions for Producing Advanced
  Biopolymer Membranes—From Net-Zero Technology to Zero Waste. Polymers 17 (11) (2025) 1432.
  https://doi.org/10.3390/polym17111432. The same approach (20 experiments, mat height and width) for 10 % PCL
  in dichloromethane : DMF 9:1; an independent data set that is not yet among the supplied ones.
- Somogyi Škoc, Meštrović, Mouthuy, Rezić. Synthesis, Characterization and Application of Advanced Antimicrobial
  Electrospun Polymers. Polymers 16 (17) (2024) 2443. https://doi.org/10.3390/polym16172443. Application:
  electrospun PCL as a carrier of antimicrobial nanoparticles; it does not analyze the process parameters.

Note: the classic references (Reneker, Yarin, Taylor, Smith, de la Mora, Fuller, Luo) are given
as they are usually cited; check the page numbers before publication.
