# Particle water-entry verification: baseline with MPPICInterFoam (ESI OpenFOAM v2606)

13 Dec 2026. Baseline for the CFD-DEM-VOF project: one 5 mm sphere starts in still air and falls into a water pool at several initial downward velocities.

## Setup (defaults I picked; tell me if any should change)

| Item | Value |
|---|---|
| OpenFOAM | ESI v2606, official container `opencfd/openfoam-run:2606`; v2606 source tarball for tutorials and headers |
| Solver | `MPPICInterFoam` (VOF with MULES + Lagrangian MPPIC cloud), laminar |
| Particle | 1 sphere, d = 5 mm, glass, rho_p = 2500 kg/m3 (hydrophilic) |
| Forces | `sphereDrag` (Cd = 24/Re(1+Re^(2/3)/6), 0.424 for Re>1000), `gravity` (with buoyancy from local mixture density), `virtualMass` Cvm = 0.5 |
| Fluids | water 998.2 kg/m3, nu 1.004e-6; air 1.205 kg/m3, nu 1.516e-5; sigma 0.0728 N/m; g = 9.81 |
| Domain | 10 x 10 cm tank, 25 cm water + 5 cm air, walls on the sides and bottom, open top |
| Release | 2 cm above the free surface (centre), U0 = 0.5, 1, 2, 4, 8 m/s downward |
| Mesh | 16 x 16 x 48 (6.25 mm cells, particle/cell volume theta = 0.27); mesh study 10 / 6.25 / 5 / 3.125 mm at 2 m/s |
| Coupling | two-way (main) and one-way (`coupled false`) |
| Run time | about 5 to 10 min per case on 1 core |

## What we can check against

1. **Code verification.** The same point-particle equation that OpenFOAM solves, integrated as an ODE with water/air properties switching at the surface (`scripts/analyze.py`, "ODE-A"). The CFD should reproduce it.
2. **Physics reference ("ODE-B").** Clift–Gauvin standard drag curve, buoyancy and added mass growing with the immersed spherical-cap volume, and the momentum transfer d(m_a v)/dt to the water during entry (von Kármán type). Valid when no air cavity forms.
3. **Terminal velocity.** Clift–Gauvin gives U_t = 0.501 m/s (Re = 2490). OpenFOAM's sphereDrag gives 0.482 m/s (Cd 0.424 versus about 0.39), a 4% model difference.
4. **Cavity regime.** Duez et al. (2007): for hydrophilic spheres, air entrainment starts at U* ≈ 0.1 sigma/mu ≈ 7 m/s, independent of diameter. Aristoff & Bush (2009) give the We–Bo regime map for hydrophobic spheres (surface seal above We ≈ 320). Bond number here is Bo = 0.84.

| U0 [m/s] | U at entry | We | Fr | Re | Expected for a hydrophilic glass sphere |
|---|---|---|---|---|---|
| 0.5 | 0.80 | 22 | 26 | 3992 | no cavity (below ~7 m/s threshold) |
| 1 | 1.18 | 48 | 57 | 5876 | no cavity (below ~7 m/s threshold) |
| 2 | 2.10 | 151 | 179 | 10437 | no cavity (below ~7 m/s threshold) |
| 4 | 4.05 | 562 | 668 | 20163 | no cavity (below ~7 m/s threshold) |
| 8 | 8.02 | 2207 | 2626 | 39963 | cavity expected (above threshold) |

## Results

| U0 [m/s] | speed just after full immersion: CFD / ODE-A / ODE-B | speed at 5 cm depth | time to reach the bottom [s] |
|---|---|---|---|
| 0.5 | 0.78 / 0.77 / 0.64 | 0.63 / 0.53 / 0.53 | 0.433 / 0.516 / 0.509 |
| 1 | 1.13 / 1.13 / 0.94 | 0.72 / 0.61 / 0.60 | 0.400 / 0.479 / 0.472 |
| 2 | 1.95 / 1.99 / 1.66 | 1.01 / 0.86 / 0.80 | 0.352 / 0.427 / 0.421 |
| 4 | 3.78 / 3.84 / 3.20 | 1.64 / 1.48 / 1.28 | 0.303 / 0.367 / 0.365 |
| 8 | 7.57 / 7.61 / 6.33 | 3.20 / 2.82 / 2.22 | 0.243 / 0.303 / 0.309 |

![velocity vs depth](plots/fig1_velocity_vs_depth.png)
![depth vs time](plots/fig2_depth_vs_time.png)
![verification error](plots/fig3_code_verification_error.png)
![mesh study](plots/fig4_mesh_study.png)
![interface at 8 m/s](plots/fig5_interface_8ms.png)

### Findings

1. **Air leg and the moment of entry match the code ODE within about 2%.** Drag, buoyancy and added mass switch as intended at the interface.
2. **In water the CFD particle is too fast, by 20 to 27% at the 6.25 mm mesh.** It settles at about 0.59 m/s instead of 0.48 and reaches the bottom about 20% early. The cause is the **self-induced velocity** in the particle's own cell: drag is computed from the fluid velocity interpolated at the particle, but that velocity includes the disturbance the particle itself creates. At t = 0.3 s (one-way case) the water in the particle's cell moves down at 0.114 m/s, which almost exactly accounts for the excess. One-way coupling does not remove it (still 19 to 23%), because MPPICInterFoam's continuity equation still includes the particle volume fraction, so the moving "hole" drives flow.
3. **The error depends strongly on the mesh, and finer is worse.** Terminal speed is 0.51 m/s at 10 mm cells (+5%), 0.59 at 6.25 mm (+23%), and about 1.8 m/s at 5 mm (meaningless). At 3.125 mm (particle larger than a cell) the run **diverged** 1.5 ms after entry. This is the basic point-particle constraint: the cell must be several particle diameters across, which conflicts with resolving the interface around a 5 mm particle.
4. **Missing physics at entry.** ODE-B predicts a 16 to 17% speed loss while the sphere goes under, from momentum handed to the water's added mass (rho_p/(rho_p + 0.5 rho_w) = 0.83 for glass). The point-particle model has no such impulse: its added mass simply switches on. There is also no slamming force peak.
5. **No splash and no cavity.** The free surface stays flat even at 8 m/s (fig 5), where an air cavity is expected for a hydrophilic sphere (above the ~7 m/s threshold). The interface "force" available in the library (`interface`, C·m·grad(alpha(1−alpha))) is an empirical tuning term, not surface tension or a contact line, so I left it off.
6. **VOF boundedness.** alpha.water reaches up to 1.3 in the particle's wake on the 6.25 mm mesh (2.2 on 5 mm, 1.06 on 10 mm). This comes from how the particle volume fraction enters the MULES transport.

### What this means for the project
MPPICInterFoam works as a run-able baseline for small particles (d well below the cell size). It cannot represent a 5 mm sphere crossing an interface: no interface deformation, cavity, wetting or impulse, and the results depend on the mesh. The resolved or semi-resolved DEM-VOF solver we are building is needed for exactly this case. These numbers and plots become its regression target: ODE-B in the no-cavity range, and the Duez threshold and cavity behaviour at 8 m/s.

## Files
- `case/`: template case (`Allrun.sh`: blockMesh, setFields, MPPICInterFoam). Placeholders VEL, COUPLED, RHOP, NX/NZ, ENDTIME and DTMAX are filled by `scripts/mkcase.sh`.
- `scripts/`: `foam.sh` (runs a command in the v2606 container), `runall.sh`, `parse.py` (particle velocity from the cloud momentum in the log), `analyze.py` (ODEs and figures 1 to 4), `snap.py` (figure 5).
- `logs/`: solver logs for all 13 runs. `plots/summary.json`: all numbers.

Sources: Duez et al., Nature Physics 3, 180 (2007), https://arxiv.org/abs/cond-mat/0701093 ; Aristoff & Bush, JFM 619 (2009), https://thales.mit.edu/bush/wp-content/uploads/2012/09/aristoff-splash.pdf ; Truscott, Epps & Techet, JFM 704 (2012), https://dspace.mit.edu/handle/1721.1/80816 ; Clift, Grace & Weber, Bubbles, Drops and Particles (1978).
