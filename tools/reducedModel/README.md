# Reduced drying model (milestone M6)

A fast 1D model of a drying suspension drop that predicts the **most likely grain morphology** (dense,
hollow, buckled, blown) and its probability. Its free parameters are **calibrated by the 3D demInterFoam
CFD-DEM runs** (plan decision D1: the 3D solver tunes a fast 1D model, and the 1D model makes the predictions
by Monte Carlo). One drop takes ~0.07 s, so a 2000-sample Monte Carlo takes about 1 min on 4 cores.

Structure follows Handscomb, Kraft and Bayly (2009), *Chem. Eng. Sci.* 64:628 (shell forms at a critical
solids fraction; [paper page](https://como.ceb.cam.ac.uk/publications/CES-64-628-637/)), and the reduced
single-drop model of Tran, Jaskulski and Tsotsas (2017), *Drying Technol.*
([pdf](https://tvt.ovgu.de/tvt_media/Downloads/Publikationen/Selected+Papers/B439_Tran_Jaskulski_Tsotsas_DT_2017.pdf)).
The buckling-onset ratio is from Tsapis et al. (2005), *Phys. Rev. Lett.* 94:018302
([pdf](https://www.eng.yale.edu/softmatter/papers/tsapis.dufresne.2005.pdf)).

```
python3 run_drop.py F=50 brownian=0 --profiles results/profiles_test2.png   # one drop (3D test-2 conditions)
python3 calibrate.py                         # refit to data/targets_test2_3d.json -> data/calibration.json
python3 monte_carlo.py examples/spray_drying_silica.json   # morphology probabilities -> results/
python3 plot_calibration.py                  # results/calibration_fit.png
python3 -m pytest -q tests                   # 12 verification tests
```
Needs numpy, scipy, matplotlib (pytest for the tests).

## Model

| Stage | What happens | How it is modelled |
|---|---|---|
| 1. shrinkage | free drop at the wet-bulb temperature, particles pushed by the receding surface | film model (Abramzon-Sirignano, Ranz-Marshall Sh/Nu) gives kappa = -dR^2/dt; radial advection-diffusion of the solids fraction in xi = r/R (conservative finite volumes, explicit drift with CFL substeps, implicit collective diffusion) |
| lock | the skin jams | the solids fraction averaged over the outer particle diameter reaches **phi_c** (1D counterpart of the coverage criterion of `particleCrust`); outer radius fixed at R_lock |
| 2a. filtration | rigid shell, menisci pinned in the outer pores | evaporation continues at R_lock (wet bulb); core solids are filtered onto the inner face of the shell, a cavity opens in the centre |
| 2b. receding front | dry crust grows inward to r_in | vapour diffusion D eps^n (n = 1.5, as `diffusionExponent`) and heat conduction (Maxwell-Eucken) through the crust in series with the gas film; front temperature from the heat balance; boiling flagged |

- Collective diffusivity: D(phi) = D0 (1 - phi)^5.1 / (1 - phi/phi_max)^2 plus a jammed-skin compliance near
  phi_max, so a packed skin forms and moves with the surface at any Peclet number.
  **D0 = D_Brownian + kappa/(8 Pe_mix)**: Pe_mix stands for all mixing the 1D model does not resolve (internal
  flow, collisions, capillary rearrangement), and is fitted to the 3D runs. It is dimensionless, so it transfers
  between the F-scaled 3D runs and real drops (both times scale with kappa).
- Final shell: all solids packed between r_in and R_lock at phi_shell (1 - c_edge dp/h). The edge-gap term
  reproduces the thickness bias of the 3D crust measure (docs/M2/shell-packing.md). No room for a cavity -> dense.
- Morphology (first that applies): **blown** (front boils), **buckled** (hollow and skin at lock thinner than
  chi_buckle R_lock, default 0.28 from Tsapis et al. for 1 um particles), **hollow** (hollow volume fraction >= 5%),
  **dense**.
- `F` divides the liquid density as in `cases/dryingDrop/mkcase.py`, so the model runs at the exact conditions of
  the 3D runs (F = 50) or at real conditions (F = 1).

## Verification (tests/test_model.py, all pass)

- Wet bulb of dry air at 150 C: 37.1 C (psychrometric ~36.5-37.5 C; demInterFoam's check used 36.56 C).
- d^2 law in still gas: kappa independent of R to 1e-6.
- Solids conserved to 1e-8 for Pe_mix 0.1 to 1e4.
- Low-Pe limit: lock radius = R0 (phi0/phi_c)^(1/3) within 0.5%. High-Pe limit: analytic sweep solution
  (`shell.sweep_limit_lock`) within 0.3%. Lock radius increases monotonically with Pe.
- Grid: 240 vs 480 cells (and half the step) change the lock radius by < 0.5%.
- F = 1 vs F = 50: same shell, times x50.

## Calibration against 3D demInterFoam (data/targets_test2_3d.json -> data/calibration.json)

3D runs: test 2 (50 um water drop, 3 um silica, 150 C still air, octant, explicit DEM, crust module on, liquid
density / 50) at solids fraction 0.10, 0.20 and 0.25 (`docs/M2/shell_packing.json`, `test2_crust_m2.json`).
Fitted: Pe_mix, phi_c, phi_shell, c_edge to the outer and inner shell radii and the crust and mid-shell packings.

| Parameter | Fitted | 1-sigma (linearised) |
|---|---|---|
| Pe_mix | 28 | +-0.04 decades |
| phi_c | 0.613 | +-0.001 |
| phi_shell | 0.603 | +-0.017 |
| c_edge | 0.64 | +-0.09 |

| 3D run | outer R/R0 3D / 1D | inner R/R0 3D / 1D | crust packing 3D / 1D |
|---|---|---|---|
| phi0 0.10 | 0.680 / 0.661 | 0.416 / 0.387 | 0.413 / 0.435 |
| phi0 0.20 | 0.795 / 0.801 | 0.434 / 0.449 | 0.477 / 0.472 |
| phi0 0.25 | 0.831 / 0.846 | 0.437 / 0.451 | 0.511 / 0.487 |

**Not fitted, and still matches:** lock time 2.645 ms (1D) vs 2.652 ms (3D), drying time 3.58 ms vs 3.69 ms.

![calibration](results/calibration_fit.png)

The 3D runs lock between the two limits of the 1D model, close to the sweep limit: at these conditions the
receding surface collects the particles faster than they mix (Pe_mix 28).

## Monte Carlo: spray drying of silica suspensions (examples/spray_drying_silica.json)

2000 drops, real liquid density, Brownian diffusion on: drop radius lognormal (median 25 um, GSD 1.4), solids
fraction 0.03-0.25, particles 1-5 um (log-uniform), air 100-200 C, 0-5% RH, slip 0-1 m/s; calibrated parameters
drawn around the fit (Pe_mix +-0.3 decades and phi_c +-0.02, widened because the fit is from one F-scaled
condition), buckling onset h/R 0.14-0.42 (Tsapis' spread).

| Outcome | Probability (95% interval) |
|---|---|
| **buckled shell (most likely)** | **0.65** (0.63-0.67) |
| dense grain | 0.24 (0.22-0.25) |
| hollow rigid shell | 0.11 (0.10-0.13) |
| blown (boiling) | 0.00 (0-0.002) |

Medians (10-90%): grain radius 0.74 R0 (0.53-0.87), skin at lock 0.19 R_lock (0.07-0.40), hollow volume 22%
(0-50%), drying time 0.15 s (0.06-0.39). What decides hollow vs dense (rank correlation with hollow volume):
particle diameter -0.63, lock fraction phi_c -0.51, drop radius +0.43, i.e. the number of particle diameters
across the drop, not the gas temperature (0.00). No sample boils: a crust of um particles at porosity ~0.4 lets
vapour out easily, so the front stays below ~70 C even in 300 C air. Blowing needs a tighter skin (dissolved
solids, plan item D4b).

![monte carlo](results/spray_drying_silica.png)

## Limitations (to fix as 3D data arrive)

- Calibrated on one condition (still air, 150 C, 3 um particles, F = 50) at three loadings. M3 runs at real
  properties and a Pe sweep should be added to the targets file (any model output can be a target).
- Lock and buckling are criteria, not mechanics. The 3D crust module fixes locked particles, so the 3D runs
  cannot buckle: the buckling branch rests on Tsapis et al. only.
- phi_c is fitted close to phi_max (0.613 vs 0.64); the dense probability is sensitive to it.
- Quasi-steady heat transfer (no drop heating-up stage, no particle heat capacity); single drop, no
  drop-drop collisions.
- 1D: no shear-driven asymmetry of the shell (stream / Marangoni results of Paper 3).
