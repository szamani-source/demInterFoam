# Gaps found while drafting

Generated from the `\gap{}` marks in the drafts (2026-12-19). Each line is a missing result, number or check.

## Paper 1: framework (23)

- [ ] **Front matter**: author names
- [ ] **Front matter**: affiliation, address, e-mail, co-authors
- [ ] **Front matter**: affiliation
- [ ] **Introduction**: decide whether Part 2/3 forward references are allowed by the journal
- [ ] **Two-phase flow**: full equation set with fluid fraction $\varepsilon$ for the unresolved branch; continuity-based source $S_u$
- [ ] **Interface treatment**: static-drop and Laplace-pressure figure vs resolution for both force forms; state which form is used in which test
- [ ] **Particle dynamics**: contact law equations and parameters; sub-step criterion
- [ ] **Resolved coupling**: contact-angle accuracy: floating-sphere immersion depth vs theory at d/h 10 and 20 (DESIGN.md reports only 30\% of the capillary effect at d/h 10 in the first implementation; current state not documented)
- [ ] **Unresolved coupling**: equations of the sub-cell capillary force and its check (receding-surface capture test: particle rides at 1.298 um vs R cos 30 = 1.299 um)
- [ ] **Switch between regimes**: does a particle ever change regime during a run (refinement, shrinking)? If yes, show conservation across the switch; compare the sharp switch with the three-tier scheme of Lai et al. (resolved above 8, semi-resolved 1/3-8)
- [ ] **Parallel and periodic consistency**: also cite the 3-processor and 4-slab checks; one figure of field differences S vs P
- [ ] **Settling sphere**: update with current solver version; the design note gave 0.121--0.122 m/s at d/h 6 and 9 vs 0.128 unbounded, wall effect not separated
- [ ] **Settling sphere**: figure for unresolved settling vs ODE
- [ ] **Water entry: body-fitted vs resolved vs unresolved**: cavity regime: at 2 m/s the resolved hydrophilic sphere forms a cavity, which experiments \cite{Duez2007} do not show below about 7 m/s; needs dynamic contact angle or finer contact-line resolution, or must be stated as a limitation
- [ ] **Bubbling column**: no reference data for this case: it is a demonstration, not a validation; consider an experimental particle-laden column instead
- [ ] **Hindered settling**: MP-PIC and continuum points on this figure; error bars / run-to-run spread
- [ ] **Bed formation**: DEM settling time
- [ ] **Bed formation**: MP-PIC over-packs as in Verma and Padding \cite{VermaPadding2020}; test a Srivastava-Sundaresan frictional stress; check CG scaling vs Sakai-Koshizuka \cite{deMunck2023}
- [ ] **Bed formation**: why 1000 g and 150 um: justify the acceleration and show it does not change packing
- [ ] **Performance**: strong scaling 1--32 cores for one resolved and one unresolved case; cost per particle and per cell; memory leak of plicRDF in parallel (about 100 MB per step) and the workaround
- [ ] **Limitations**: fix restart state or document
- [ ] **Conclusions**: write after results are final
- [ ] **Code availability**: repository URL, licence (GPLv3 as an OpenFOAM derivative), archived version DOI, release tag

## Paper 2: physics modules (11)

- [ ] **Front matter**: author names
- [ ] **Front matter**: affiliation
- [ ] **Introduction**: tighten the novelty claim: which of these modules is new vs re-implemented? Likely new: heat history term for point particles in two-way coupled VOF; particle forces inside DEM sub-steps with drag (contactDrag); sigma(T) with paraboloid + potential force
- [ ] **Module architecture**: module table as a figure
- [ ] **Interface evaporation**: run the wet-bulb case to steady state; mesh convergence of the convective Sh
- [ ] **Variable surface tension and Marangoni stress**: surface-temperature noise: cell-scale 0.2-0.3 K rms at 5 cells/R, 4x lower at 10; state the resolution needed for Marangoni-driven results; fine-drop result is a single resolution
- [ ] **Particle temperature**: confirm which d/h hp20/hp40 correspond to
- [ ] **Liquid-phase particle forces**: liquid-bridge verification (Rabinovich force vs separation, rupture distance) is missing
- [ ] **Liquid-phase particle forces**: the 15\% lubrication discrepancy needs explaining
- [ ] **Parallel consistency**: cost: parallel lubrication was about 40x slower (global ghost exchange); needs a neighbour-only exchange before production
- [ ] **Conclusions**: write after results are final

## Paper 3: drying drop (18)

- [ ] **Front matter**: author names
- [ ] **Front matter**: affiliation
- [ ] **Front matter**: update with real-property, 10 cells/R and experimental results
- [ ] **Crust and locking**: justify coverage 0.8 and zLock 3 from literature or show sensitivity (a stricter lock raised mid-shell packing to 0.66)
- [ ] **Case**: state Peclet and capillary numbers before and after scaling, and show they are preserved (Tatsumi et al. and Xia and Kamlah use similar accelerations); or rerun at real properties (milestone M3)
- [ ] **Case**: octant symmetry: rerun with symmetryImages on (30\% of particles overlapped their mirror images in earlier runs)
- [ ] **Four methods on the same drop**: coarse-grained DEM and MP-PIC need many more parcels (l close to 1) for a fair test; cost per method on this case
- [ ] **Structure of the crust**: shell thickness ratio T/R 0.35 vs Tsapis 0.28 $\pm$ 0.14: need the matching Peclet number and a proper comparison
- [ ] **Structure of the crust**: sweep contact angle and adhesion to test the cohesion/capillary-force ratio of Breinlinger et al.
- [ ] **Drop in a hot stream**: 10 cells/R shell runs with Marangoni on/off (running 19 Dec) replace the 5 cells/R stream result; report shell thickness vs polar angle and mid-shell packing
- [ ] **Drop in a hot stream**: last ~1 ms of the held-drop run unreliable (holding acceleration 3e5 m/s2): moving-frame alternative?
- [ ] **Comparison with experiments**: Nesic and Vodnik silica droplets (101 and 178 C): drying curve and temperature; Archer et al.\ levitated colloidal droplets: particle density vs Peclet. No experimental comparison yet; this is the main missing piece
- [ ] **From 3D simulations to a morphology prediction**: calibrated at one condition only (still air, 150 C, F = 50): add M3 real-property and Peclet-sweep runs to the targets
- [ ] **From 3D simulations to a morphology prediction**: 3D crust lock forbids buckling, so the buckled branch rests on Tsapis et al.\ only; a 3D shell-mechanics check or experiment is needed
- [ ] **From 3D simulations to a morphology prediction**: dense probability is sensitive to $\phi_c$, fitted close to $\phi_\mathrm{max}=0.64$: show sensitivity
- [ ] **From 3D simulations to a morphology prediction**: decide: keep this section in Part 3 or move it to a Part 4 (Drying Technology)
- [ ] **Which method where**: accuracy vs cost map over Peclet number and particle count, combining Part 1 settling results with this drop
- [ ] **Conclusions**: write after results are final

