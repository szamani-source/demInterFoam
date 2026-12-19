# Paper 1 verification (v0.6.0, December 2026)

Cases and scripts: `cases/paper1Verification` (README there). Solver: v0.5.1 defaults plus the two additions of
v0.6.0 (restart state, `virtualMassCoeff`), both switched by dictionary. Figures: PDF and 300 dpi PNG made with
`tools/paper/pubstyle.py`.

## 1. Contact angle: floating sphere without gravity

5 mm sphere, sigma 0.07 N/m, nu 5e-5 m^2/s, 10 mm box, t = 0.3 s. Released from above and from below its
equilibrium height (a pinned contact line would stop the sphere at two different heights). Measured: sphere centre
minus the far-field liquid level. Theory: -R cos(theta) = -1.25 mm (60 deg) and +1.25 mm (120 deg).

| d/h | theta | from above (mm) | error | from below (mm) | error |
|---|---|---|---|---|---|
| 10 | 60 | -1.225 | -2.0 % | -1.191 | -4.7 % |
| 10 | 120 | 1.198 | -4.2 % | 1.177 | -5.8 % |
| 20 | 60 | -1.262 | +1.0 % | -1.273 | +1.8 % |
| 20 | 120 | 1.269 | +1.6 % | 1.246 | -0.3 % |

At d/h 20 the error is within 2 % and the above/below gap (hysteresis) is 0.01-0.02 mm. Figure: `fig_floating_sphere`.

## 2. Static drop: Laplace pressure and parasitic currents

Water drop R 2.5 mm in air, octant with symmetry planes, t = 0.05 s, dt below half the capillary limit.
Pressure jump error vs sigma/R, and max |U| over the run.

| D/h | CSF dp error | CSF max U (m/s) | potential dp error | potential max U (m/s) |
|---|---|---|---|---|
| 5 | +14.7 % | 0.27 | +15.4 % | 3.2e-3 |
| 10 | +2.9 % | 0.27 | +3.4 % | 2.2e-3 |
| 20 | -2.4 % | 0.53 | +0.8 % | 1.5e-3 |
| 40 | -4.5 % | 0.51 | +0.9 % | 6.0e-2 |

The potential force converges to 1 % and keeps currents 100-300 times lower up to D/h 20. At D/h 40 its currents
grow slowly after 0.03 s, also at half the time step (so not a time-step limit). This supports the current rule:
potential force for coarse and unresolved cases, CSF with paraboloid curvature next to resolved particles.
Figure: `fig_static_drop`.

## 3. Unresolved settling vs the Di Felice / Clift-Gauvin ODE

5 mm glass sphere in water, point-particle kernel. Terminal speed and largest speed difference along the path
(stopped at 1.5 d above the bottom).

| d/h | terminal (m/s) | ODE (m/s) | error | max difference |
|---|---|---|---|---|
| 0.5 | 0.5006 | 0.5008 | 0.04 % | 0.69 % |
| 1 | 0.4988 | 0.5008 | 0.38 % | 0.38 % |

Figure: `fig_settling_ode`.

## 4. Restart

The coupling state is now written to `<time>/uniform/resolvedCouplingState` (switch `writeRestartState`, default
true): momentum integrals, reference liquid volume, previous forces and velocities, particle volume fraction and its
old time, virtual-mass history, and the forcing field with `forcingMemory`.

| Case | run vs restart, before | after |
|---|---|---|
| resolved floating sphere, particle velocity | 1.3e-4 m/s | 2.2e-9 m/s |
| resolved, fields | 5.9e-3 m/s, 4.7e-3 alpha | 4e-9 |
| unresolved settling, particle velocity | 1.8e-3 m/s | 2.3e-4 m/s |

The unresolved remainder also appears in a run without particles (first-step alpha difference 3.5e-8), so it
comes from the stock isoAdvector/interFoam restart.

## 5. Serial vs parallel

Free-surface case with a resolved sphere at the surface, fixed dt 1e-4, 10 steps, 1 vs 4 processors:
max difference 3.3e-6 m/s (U), 2.9e-7 (alpha), 4.8e-4 Pa (p_rgh). With adaptive time steps the two runs take
different dt sequences, and the comparison is not meaningful. Figure: `fig_serial_parallel`.

## 6. Air cavity at 2 m/s entry

5 mm glass sphere, hydrophilic (20 deg), 2 m/s, d/h 10. Experiments (Duez et al. 2007) show no cavity below about
7 m/s for a hydrophilic sphere. Air below the free surface within 3 d of the axis, per sphere volume, at 20 ms:

| Contact-line model | cavity volume / Vp |
|---|---|
| default (no slip) | 15.3 |
| dynamic contact angle (Cox-Voinov) | 16.7 |
| contactLineSlip | 5.8 (cavity pinches off at ~12 ms, a bubble stays behind the sphere) |
| slip + dynamic angle | 7.0 |

The contact line never climbs over the top of the sphere with no slip: the liquid cannot follow the sphere surface,
so the wake opens a cavity. With slip the liquid wraps the sphere and the cavity seals. The cause is the
under-resolved, no-slip contact line, not the contact angle. At d/h 20 with slip (16 x 16 x 32 mm domain, 64 x 64 x 128 cells) the cavity seals earlier, at about 9.3 ms
(d/h 10: about 12 ms), at 4.0 sphere volumes at 9.1 ms (d/h 10 at the same time: 4.5). The air rushing out of the closing neck
reaches 30 m/s, which drives the time step to 3e-6 s; the run was stopped at 9.6 ms. Finer resolution therefore
moves the result further towards the experiments. Figure: `fig_entry_cavity_dh20`. Figure: `fig_entry_cavity`.

## 7. Ten Cate E4

ten Cate et al. (2002) E4: 15 mm nylon sphere (1120 kg/m3) in silicone oil (960 kg/m3, 0.058 Pa s), 100 x 100 x
160 mm box, released 120 mm above the bottom, Re 32. Case `cases/tenCate`, 4 processors. The density ratio 1.17 needs
`virtualMassCoeff 1`: with the defaults alone the run blows up near t = 0.12 s (velocity spike in a cut cell; not
cured by nForcingIter 1, forceMethod sum or residual inertia).

| d/h | cells | u_max (m/s) | vs experiment 0.1222 m/s |
|---|---|---|---|
| 6 | 40 x 40 x 64 | 0.1089 | -10.9 % |
| 9 | 60 x 60 x 96 | 0.1172 | -4.1 % |
| 12 | 80 x 80 x 128 | 0.1161 | -5.0 % (run stopped at 1.12 s, after the peak) |

d/h 9 and 12 agree within 1 %, so the result is mesh-converged about 4-5 % below the measured u_max. The old v0.1
result (0.121 at d/h 6 and 9) used volume-fraction forcing, which under-predicts drag (fixed-sphere test 0.67-0.77
at low Re) and happened to compensate. The present Fadlun reconstruction over-predicts drag at coarse d/h (1.10 at
d/h 5, low Re), which explains the d/h 6 value. The remaining 4-5 % is not explained yet; candidates are the
sum/probe force blending at Re 32 (blend weight 0.5) and the probe distance in cells. Figure: `fig_tencate`.

## 8. Strong scaling

Container with 4 cores (no larger machine available here), fixed dt, 25 steps, wall time per step over steps 4-25
(`tools/scaling_stats.py`, `plots/strong_scaling.py`).

| Case | cores | s/step | speed-up | peak memory (GB, all processes) |
|---|---|---|---|---|
| resolved 2 m/s entry, 432k cells, 1 sphere (plicRDF) | 1 | 3.73 | 1.00 | 1.46 |
| | 2 | 2.00 | 1.86 | 1.56 |
| | 4 | 1.23 | 3.04 | 1.94 |
| same, plicRDFperiodic | 4 | 1.18 | - | 2.11 |
| unresolved hindered settling, 10k cells, 30 558 particles | 1 | 38.2 | 1.00 | 0.68 |
| | 2 | 14.9 | 2.57 | 0.88 |
| | 4 | 8.7 | 4.39 | 1.18 |

Resolved: 8.6 us per cell-step in serial, 76 % parallel efficiency on 4 cores. Unresolved: 1.25 ms per particle-step
in serial; superlinear on 2 and 4 cores (smaller particle lists per process fit in cache). Memory grows by at most
4 MB per step per process over 25 steps with both PLIC variants, within sampling noise; the earlier observation of
memory doubling over a long resolved run needs a longer test. Scaling beyond 4 cores needs a larger machine.
Figure: `fig_strong_scaling`.

## 9. 0.3 m/s entry, current solver

Speed relative to the body-fitted reference at 2-11 mm depth: no contact-line force -5.7 % to -0.1 %; with the
contact-line force +3.0 % to +11.4 % (the body-fitted run has no contact-line force); unresolved (d/h 2) +3.9 % to
+6.4 %. Unchanged from the earlier figure. Figure: `fig_fall_speed`.
