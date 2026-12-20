# Changelog

## 2026-12-19, first drafts
- Paper 1: full structure, all existing verification results (fixed-sphere drag, parallel tests, water entry, bubble
  column, hindered settling and bed formation with four methods). New figure: hindered settling vs Richardson-Zaki band.
- Paper 2: all module benchmarks (heat, evaporation, Marangoni, particle heat, particle forces, parallel).
- Paper 3: four-method drying drop, crust structure and shell packing, hot stream with and without Marangoni.
- 48 gaps listed in GAPS.md.
- 2026-12-19 07:24 UTC: Paper 3: new section 'From 3D simulations to a morphology prediction' (M6 reduced 1D model v1: calibration to 3D test 2, verification, Monte Carlo of 2000 silica drops: buckled 65%, dense 24%, hollow 11%). Figures calibration_fit.png, spray_drying_silica.png. 4 new gaps.
- 2026-12-19 09:02 UTC: Paper 1: hindered settling and bed sections rewritten with front B results (CG kernel-width finding, l=4, MP-PIC both stress laws, Srivastava-Sundaresan closes over-packing 0.57). New 4-method settling figure. Gaps closed: MP-PIC/continuum on fig, SS stress, CG scaling check. New gap: CG scaling of capillary/Brownian/liquid forces.
- 2026-12-19 10:02 UTC: Paper 2: front D results. Lubrication 15% gap was an added-mass bug (fixed, now within 2%); liquid-bridge verification vs exact Young-Laplace (Rabinovich off by 10-85%, new toroidal model within 3.3%); Sherwood convergence (extrapolated 3.37); wet bulb cycles at 5 cells/R (8 cells/R result pending); parallel lubrication cost resolved. New figures: sherwood_convergence, wet_bulb_steady, liquid_bridge, lubrication_wall (updated).
- 2026-12-19 12:33 UTC: Paper 1: final front B numbers (release v0.5.2). DEM bed 0.61 at 69 ms (keeps compacting; old 0.57 was early), settling 42 ms, 5.2 h. Dropped the claim that MP-PIC over-packs vs DEM: methods agree within 0.05 at equal time. Error bars over 3 seeds; new bed_formation figure.
- 2026-12-19 12:56 UTC: Paper 1: front C verification results (PR 13). Floating-sphere contact angle (within 6% at d/h 10, 2% at 20), static drop both force forms, unresolved settling vs ODE, restart fixed, serial vs 4 procs, 2 m/s cavity explained (no-slip contact line; slip cuts it 3x), ten Cate E4 with virtual mass (-4.1% at d/h 9), strong scaling to 4 cores. Restyled figures in figures/verification/.
- 2026-12-19 13:12 UTC: Paper 2: wet bulb at 8 cells/R: 36.16 C between heating episodes (-0.2 K); episodes from the sharp evaporating-face switch remain (gap: smooth switch).
- 2026-12-19 13:58 UTC: Paper 1: ten Cate E4 at d/h 12 (-5.0%): mesh-converged 4-5% below experiment (new gap: cause). Code availability cites v0.6.0 (89baf37).
- 2026-12-19 19:40 UTC: Paper 3: Nesic-Vodnik 101 C comparison (front E): crust locks at gel point, 62 s vs ~63 s measured after first-stage rate rescaling (0.68); second stage not reproduced. Scaling table (real vs scaled dimensionless groups) replaces the scaling gap. M3 needs ~1000 CPU-h.
- 2026-12-19 20:52 UTC: Paper 3: Nesic-Vodnik 178 C first stage (rate 0.56x, drop 37 C vs 44-49 C) and cold-drop budget at 101 C (mesh 1.7 K, radiation, thermocouple, humid air close the gap).
- 2026-12-20 03:22 UTC: Paper 3: Nesic-Vodnik second stage with new crust options (Knudsen, crust-limited meniscus flux, radiation; v0.6.5): drop now heats after crust forms but 5-10x too slowly. Cold-drop analysis rewritten: Nu deficit + radiation; thermocouple likely 4-8 K high at 178 C. Figure 178C replaced by crust figures.
