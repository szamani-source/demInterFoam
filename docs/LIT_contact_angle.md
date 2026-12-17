# Contact angle and capillary forces on resolved particles: literature notes (13 Dec 2026)

Why: our floating-sphere test (g = 0, d = 5 mm, d/h = 10) gives about 30% of the analytic shift z_c = −R cos θ.
Below is how published resolved methods handle wetting on moving immersed particles, and what we take from each.

| Source | Interface / solid | Contact angle on the particle | Capillary force on the particle | Validation |
|---|---|---|---|---|
| Fujita et al. 2013, 2015 (level set, floating particles) | LS + fictitious domain | "Virtual interface" inside the solid. PDE extrapolation with the angle as a source: ∂α/∂τ + ε_s n_s·∇α = ε_s abs(∇α) cos θ | Force on the virtual interface inside the solid; they show it equals the contact-line force | Floating particles |
| Xia & Kamlah 2023, cfdemSolverVoFIB ([arXiv 2307.09313](https://arxiv.org/abs/2307.09313)) | Algebraic VOF + fictitious domain (CFDEM) | Model A: ∂α/∂τ + t_e·∇α = 0 with n_e = n_s cos θ + t_s sin θ (≈ our current scheme). Model B = Fujita. Advection direction face-averaged (smoothed); alpha clipped, then volume corrected | **Filtered** CSF force integrated over the particle region (ε_f < 0.5). Unfiltered gives spurious velocities inside the particle | Settling and drag only, no quantitative floating test |
| Sun & Sakai 2016, PRE 94 063301; Sun PhD 2015 (U Tokyo) | VOF + IBM, level set rebuilt from VOF for curvature | Contact-angle BC on the reconstructed level set (thesis §4.4.4) | Evaluated from the resolved surface tension (thesis §4.4.5) | **Floating-sphere equilibrium (subtending angle)**, liquid-bridge force vs theory, rupture distance, mesh-convergence of the capillary force |
| Tavares, Popinet et al. 2024 ([arXiv 2402.10185](https://arxiv.org/abs/2402.10185)) | Geometric VOF (PLIC) + embedded boundary, height-function curvature | In triple-point cells the PLIC normal is rotated to n_θ = n_s cos θ + t_s sin θ. **Ghost solid cells** (≥ 2-cell band) get F by extrapolating that plane, weighted toward cells with C, F ≈ 0.5 | From the resolved flow | Drops on planes, cylinders, spheres. Weaker for hydrophilic (30°) angles (numerical pinning). Needs Navier slip with λ ≥ 4Δ for converged spreading |
| Patel et al. 2017 (TU/e), coupled VOF–IBM | VOF + IBM | Apparent (static/dynamic) angle at the contact line | – | Drop on flat and spherical surfaces, spreading |
| O'Brien & Bussmann 2020 JCP (U Toronto), moving IBM at fluid–fluid interfaces | VOF + moving IBM | – | – | Particle interactions at interfaces |

## What we take from this
1. **Sharp interface + good curvature.** MULES smears the interface over ~3 cells (1.5 mm at d/h = 10), the same size as the expected equilibrium shift.
   Switch alpha transport to **isoAdvector (plicRDF)**, available in v2606, and use a smoothed or RDF curvature.
2. **Contact angle through the virtual interface, PDE form.** Replace our first-order upwind sweep along e with Fujita's Model B
   (Hamilton–Jacobi extrapolation with the cos θ source), solved in pseudo-time over a ghost band of ≥ 2 cells inside the particle, with
   the advection direction smoothed (Xia). Or, once PLIC is in, use the Tavares plane extrapolation.
3. **One consistent capillary force.** Keep CSF acting on the virtual interface inside the particle (Fujita's equivalence) and integrate
   the **filtered** CSF over the particle region (Xia). Drop our separate contact-line sum, which double-counted against the pressure.
4. **Dynamic wetting needs slip.** No-slip pins the contact line numerically. Apply a Navier slip on the immersed surface, with slip length ≥ 4Δ (Tavares).
   This matters for the hydrophilic cavity threshold in water entry (Duez 2007 is a contact-line effect).
5. **Resolution and tests.** Plan for d/h ≥ 16–20 near the particle (local refinement). Test ladder: floating sphere (subtending angle,
   Sun & Sakai), drop on a sphere (Patel, Tavares), liquid bridge between two spheres vs theory (Sun & Sakai 2016), then water entry.
