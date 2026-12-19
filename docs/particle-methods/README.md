# Crowded particles: four methods on hindered settling (1a) and bed formation (1b)

Explicit DEM, coarse-grained DEM (CG, ratio l), MP-PIC (packing stress, no contacts) and the continuum suspension model,
all in demInterFoam with the same fluid solver and unresolved coupling. Cases: `cases/hinderedSettling`
(`mkcase.py`, `mkcont.py`, `analyse.py`, `analyse_bed.py`, `analyse_cont.py`, `plot_methods.py`). 3 um silica
(2200 kg/m3) in water, box 20 x 20 x 100 d (1a, 1 g) or 20 x 20 x 50 d (1b, 1000 g, phi0 0.2), cells 2 d, cyclic in x
and y. Reference: Brzinski & Durian 2018 (Richardson-Zaki n 4.48-5.6); random loose packing 0.55-0.60.

## New option: Srivastava-Sundaresan frictional stress for MP-PIC

`constant/resolvedCouplingProperties`:

```
packingStress true;
packModel     srivastavaSundaresan;   // default harrisCrighton (unchanged)
packFr 0.05; packN 2; packP 5; packThetaMin 0.5; packThetaMax 0.63;   // defaults: literature values
packEps 0.1;  // floors thetaMax - theta at packEps (1 - theta)
```

tau = Fr (theta - thetaMin)^n / max(thetaMax - theta, eps (1 - theta))^p above thetaMin, 0 below
(Srivastava & Sundaresan 2003, used in MP-PIC by Verma & Padding 2020). The particle feels -Vp grad(tau)/theta, as
with Harris-Crighton. The default (`harrisCrighton`) code path is unchanged. With `packEps 0.01` the first impact on
the floor drove tau to GPa and the time step collapsed (explicit stress); 0.1 keeps the law exact below theta 0.593.
No calibration: the coefficients are the literature ones, not fitted to this bed (Harris-Crighton's Ps is fitted to the
bed weight in `mkcase.py`). Case option: `mkcase.py ... mppic2 1 bed=1 gScale=1000 Hd=50 pack=ss`.

Parallel: serial vs 2 processors split in z (the decomposition the cases use), stress active everywhere
(thetaMin 0.1, phi 0.3, 2 ms): particle positions agree to 0.5 % of their displacement, velocities to 0.3 %.

## Results

1a, u/u0 at phi 0.01 / 0.1 / 0.2 / 0.3 (`hindered_settling.png`):

| Method | 0.01 | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|
| Experiment (n 4.48 / 5.6) | 0.96 / 0.95 | 0.62 / 0.55 | 0.37 / 0.29 | 0.20 / 0.14 |
| Explicit DEM (v0.3.0 runs) | 0.97 | 0.61 | 0.35 | 0.19 |
| CG-DEM l=2, kernel 3 d_p (default; 3 seeds) | 1.16 +- 0.01 | 0.69 +- 0.03 | 0.37 +- 0.01 | 0.20 +- 0.01 |
| CG-DEM l=2, kernel 6 d_p (3 seeds) | 0.97 +- 0.003 | 0.61 +- 0.003 | 0.35 +- 0.004 | 0.18 +- 0.001 |
| CG-DEM l=4, kernel 3 d_p | 1.01 | | 0.35 | |
| MP-PIC Harris-Crighton, kernel 3 | 1.17 | 0.68 | 0.38 | 0.20 |
| MP-PIC Srivastava-Sundaresan, kernel 3 | 1.17 | 0.68 | 0.38 | 0.20 |
| MP-PIC Srivastava-Sundaresan, kernel 6 | 0.97 | 0.61 | 0.35 | 0.18 |
| Continuum | RZ n 4.48 is its input (1b top speed 0.366 u0 vs 0.368) | | | |

MP-PIC equals CG-DEM in 1a: below theta 0.5 neither stress acts and parcels rarely touch. +- = half the range over
seeds 1-3 (run-to-run spread).

1b, bed from phi0 0.2 at 1000 g (`bed_formation.png`; kernel 3 d_p, the same physical width, 18 um, as explicit DEM).
All runs end at 69 ms:

| Method | bed packing at 69 ms (slabs) | solids / bed height at 45 ms, 69 ms | max smoothed solids fraction | top speed / u0 | settling time | CPU (4 jobs sharing 4 cores) |
|---|---|---|---|---|---|---|
| Explicit DEM | 0.61 | 0.56, 0.60 | 0.66 | 0.43 | 42 ms | 5.2 h |
| CG-DEM l=2 | 0.60 | 0.51, 0.55 | 0.61 | 0.44 | 45 ms | 12 min |
| MP-PIC Harris-Crighton | 0.62 | 0.52, 0.58 | 0.61 | 0.43 | 43 ms | 18 min |
| MP-PIC Srivastava-Sundaresan | 0.57 | 0.51, 0.55 | 0.58 | 0.43 | 43 ms | 47 min |
| Continuum | 0.60 | 0.56 (top 54 um) | 0.60 (cMax) | 0.37 | 43 ms | 14 s |

Slab packing = mean of slabs (one parcel diameter thick) from 2 d_p above the floor to 2 d_p below the bed top
(`analyse_bed.py`). Solids / bed height = 30 um of solids over the top height (99.5th percentile of centres + radius).
Settling time = first time the top is within one particle diameter of its final height. Continuum needs D0 about
0.01 u0 d (1.8e-10 m2/s at 1000 g); the `mkcont.py` default 1e-7 left a graded 0.42 bed.

**Explicit DEM keeps compacting after the top arrives**: solids / height 0.56 at 45 ms, 0.585 at 50, 0.60 at 60,
0.61 at 69 ms, still creeping. Contacts carry no overlap (max 0.2 % of d), so this is rearrangement (mu 0.3, no
rolling resistance or cohesion), not spring softness. The earlier table value (0.57, v0.3.0) was this bed at an earlier
stage. At equal times the methods differ by less than the spread between the two packing measures (about 0.05),
because the bed is only 17 particle (8 parcel) diameters tall.

## Findings

1. **Srivastava-Sundaresan gives a looser MP-PIC bed** with literature coefficients and no fitting: slab packing 0.57
   against 0.62 for Harris-Crighton (whose Ps is fitted to the bed weight) and the smoothed solids fraction stays
   below 0.58 instead of being held at the 0.6 cap. It is closer to the measured random loose packing of silica
   (0.55-0.60) and to explicit DEM when the top arrives (0.56). It is not closer to explicit DEM at 69 ms (0.61), which keeps compacting. The
   premise that MP-PIC over-packs relative to DEM does not hold at equal times in this bed: a decisive test needs a
   taller bed (30+ parcel diameters) and a DEM contact model with rolling resistance. Cost: the stress is stiffer near
   packing (dtau/dtheta about 4x Harris-Crighton at the bed state), so the explicit stress makes the parcels jitter (rms
   speed 2.7 u0 in the packed bed vs 0.66 for Harris-Crighton and 0.15 for CG-DEM) and the time step drops; 2.6x the
   run time of Harris-Crighton. An implicit or damped stress (O'Rourke & Snider 2012) would be the next step.
2. **Coarse-grain scaling (Sakai & Koshizuka 2009, as de Munck et al. 2023 recommend) holds**: drag l^3 x single-
   particle drag at d_p/l (`unresolvedCoupling.C`), volume, mass, buoyancy, added mass and heat exchange as l^3
   particles, contacts on the parcel. l=4 gives 0.35 at phi 0.2, the explicit-DEM value.
3. **The dilute CG error is the kernel width, not the scaling**: with a kernel of 3 parcel diameters the l^3 point force
   drags the nearby liquid and lone parcels settle 17 % fast (l=2, phi 0.01). 6 parcel diameters gives DEM to within
   0.01 at every phi (`mkcase.py kernelD=6`). The kernel should scale with the parcel, as de Munck et al. found for
   grid independence. But the bed must then span several kernels: in this 50 um bed a 36 um kernel gave CG-DEM a
   denser bed (top 48 um) and made MP-PIC parcels collapse into two overlapping sheets. So 1b keeps kernel 3.
4. **Not scaled for CG parcels (open)**: the sub-cell capillary force uses the parcel radius (l x one particle; a parcel
   on the surface stands for about l^2 particles, so l^2 would be consistent), Brownian force (parcel diffusivity drops
   as 1/l^3) and the M2 liquid-phase forces (lubrication, vdW, DLVO, bridges: parcel size). Cohesive CG models scale
   these by l^2 (bond-number preserving). Matters for the drying drop (test 2, Paper 3), not for test 1.
5. **Parallel (existing, not from this change)**: with the processor boundary normal to a periodic direction
   (x split of this x-periodic box), particle velocities differ from serial by 1-2 % on average, up to about 25 % near
   the processor boundary, with or without packing stress. Fields agree to 1e-7 after one step; after two steps
   alpha.water (1 - 5e-6 in this liquid-only box, from the unresolved alpha source) differs by 1e-7 and that moves
   the um/s flow. A z split (cyclic planes whole on each processor) agrees to 0.006 %. Production cases use z splits.
