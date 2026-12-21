# Capillary suction through the crust and bulk boiling (v0.7.1)

Two options for the second drying stage of a crusted drop, both off by default (absent or off: bit-identical
to v0.6.5, checked field by field in both solvers). They target what the v0.6.5 Nesic-Vodnik runs could not do
(docs/nesicVodnik): after the crust forms, the crust holds liquid that cannot move (16 nm Darcy drag, no capillary
pressure), so the wet core cannot drain to the surface or open a central void; and at 178 C the core cannot boil
(the evaporation model caps the surface vapour pressure below ambient, and a liquid cell inside the drop has no
interface).

## Capillary suction (`suspensionProperties`, continuum crust)

```
capillarySuction    true;    // needs crust true and the evaporation module
suctionSigma        0.0705;  // N/m, surface tension in the pores
suctionContactAngle 0;       // deg
suctionScale        100;     // = F of a drying-accelerated run (see below)
suctionCoverage     0.9;     // crust share of the interface that closes the crust
suctionMinSolids    0.1;     // crust cell: sCrust > this x cLock cMax
suctionSolids       carry;   // or stay
voidCentre          auto;    // or (x y z)
```

Physics. Liquid in the crust pores is pulled to the evaporating outer surface by capillary pressure, and the core
liquid behind the crust feeds it. The crust stays wet, the drop keeps drying at the free-surface rate, and since
the crust is rigid the core liquid that leaves is replaced by gas: a void opens inside. For 16 nm silica the pore
capillary pressure is ~12 MPa, enough to drive the evaporation flux through ~1 mm of crust, so in the real drop the
core drains before the crust dries out.

Sub-grid model (src/demModules/suspension, `capillarySuction`, called once per step after the suspension transport):

1. **Crust cells, open and closed crust.** A crust cell for the suction holds sCrust > suctionMinSolids cLock cMax
   (the thin deposits left by cells that dried out are not a porous matrix: counting them made the mean crust
   solids fraction 0.005 and the permeability meaningless). Coverage = crust share of the interface faces (alpha
   crosses 0.5; a face is covered when a crust cell is on either side, since the meniscus can recede into the crust).
   *Open crust* (coverage below `suctionCoverage`): the crust is fed from the liquid cells of the free (crust-less)
   part of the surface, which recede (a crust patch sheared to the rear of a drop in a stream is fed by the wet
   front). *Closed crust* (coverage reached once; latched): the core feeds the crust and a void opens. The state
   (closed, void centre, drained volume) is written to `<time>/uniform/capillarySuction`, so restarts continue.
2. **Demand.** Each crust cell gets back the liquid volume that the evaporation module took out of it in this step
   (its liquid sink: sharp `alphaSink`, or the smeared Hardt-Wondra `psiL/rho1`), at most up to its saturated level
   alphaSat = sCrust/(cLock cMax), the suspension fraction it had when it locked. Only evaporated liquid is
   replaced: liquid that leaves a crust cell by advection is not (an earlier version refilled every deficit and
   pumped liquid out through the crust surface into the gas stream).
3. **Capacity.** The transfer is capped by the Darcy flow that the capillary pressure can drive through the crust:
   Q_max = scale k P_c A^2/(mu V_crust), with Kozeny-Carman k = d^2 (1-s)^3/(180 s^2) at the mean crust solids
   fraction s, P_c = 4 sigma cos(theta)/d_pore (d_pore = (2/3)(1-s)/s d, or dPore), A the meniscus area of the crust
   and V_crust/A its thickness. A drying-accelerated run (liquid density / F) needs F times the volume flow for the
   same evaporation mass flux, while Darcy flow is not sped up by the density change: set `suctionScale` = F
   (mknv.py does). When the cap (or an empty core) limits the supply, the meniscus recedes into the crust as before.
4. **Supply (closed crust).** The same volume is drained from the core (non-crust liquid cells), nearest to the void centre first
   (bisection on the radius, exact volume). A sol cell (c below the gel/lock level cLock cMax) drains as a
   suspension: its solids go with the liquid and are filtered at the inner face of the crust (liquid core cells next
   to the crust take them up to cMax and later lock), so a clean void opens (`suctionSolids carry`). A gel cell
   (c >= cLock cMax, or `suctionSolids stay`) drains its liquid only, down to packing. The void centre is the centroid
   of the core liquid when the suction starts, projected onto the symmetry planes that cut the core (quarter and
   octant domains).
   The liquid in the pores of the crust/gel interior (crust cells that have no evaporation of their own) also feeds
   the surface and drains to dry pores, by the same distance rule. Without it a drop that gels as a whole (the
   101 C run: the circulating drop is uniformly mixed and locks at once at the gel point) has no core to drain and
   the suction does nothing.
5. **Conservation.** Liquid volume is moved, not created: the drained cells lose exactly what the crust cells gain.
   Gas of the same volume replaces the drained liquid, so the step is divergence-free and the pressure equation is
   untouched. The liquid carries its enthalpy to the cell it refills. Solids are conserved (carried solids that find
   no room at the crust face are deposited where they were).

Parallel: the interface-face, crust-wall and wet tests use coupled patch values (`patchNeighbourField`); totals and
the bisection use global sums; results are independent of the decomposition (serial vs 3 processors below). The
void-centre distance is Euclidean: a drop must not straddle a cyclic boundary.

## Bulk boiling (`evaporationProperties`, both solvers)

```
boiling
{
    active      true;
    pressure    101325;   // Pa, default pAmbient
    superheat   0;        // K
    alphaMin    0.5;      // only cells that are mostly liquid boil
}
```

In every liquid cell (alpha >= alphaMin) with T > T_b = T_sat(p) + superheat, the excess sensible heat becomes
latent heat: m = rhoCp V (T - T_b)/(L(T_b) + (rhoCp1 - rhoCp2)(T - T_b)/rho1), at most the boilable liquid (a
suspension cell keeps its solids packing alpha c/cMax). The cell returns to T_b exactly; the liquid's enthalpy and
latent heat leave it. Gas of the same volume replaces the boiled liquid (a void opens in a boiling core). The vapour
is vented: the evaporation module adds the boiled mass rate to its gas-side vapour source of the next step, as pure
vapour at T_b with the shape of the evaporation source, so it humidifies and pushes the gas near the drop. The log
line `Boiling: mDot = ... kg/s` is added to the evaporation rate for the mass loss (analyse_nv.py does).
T_sat inverts the evaporation module's pSat model (IAPWS: 373.124 K at 101325 Pa). Applied once per step after
the PIMPLE loop; cell-local. Gas-side fringe cells (alpha < 0.5) sit at the hot gas temperature in a one-temperature
VoF cell and are left to the evaporation model (with alphaMin 1e-3 they boiled from the first step of the 178 C run).
Not with point (unresolved) particles (FatalError).

Limitations. Suction runs in demInterFoam only (the suspension module is not in the compressible solver). Dissolved
solute (soluteModel, v0.7.0) is not moved with the transferred liquid (a warning is printed when both are on). The
crust permeability uses crustSolids() (crust plus any solute precipitate).

## Verification

- Options off: bit-identical to v0.6.5, field by field, in both solvers (crust shell test case and a compressible
  drop), also after merging v0.7.0 (solute module).
- Serial vs 3 processors (178 C shell-crust test, 4 cells/R, suction + boiling, closed crust, 1 s real): liquid
  volume 1.4e-6 relative, crust solids 1e-10, boiled mass 6e-8; local maxima alpha 0.007, T 1.4 K, the same size
  as the solver's own serial/parallel noise without these options (0.003, 1.0 K).
- Boiling: boiled cells return to T_b exactly; first-step boiled mass of a superheated core within 6% of the
  closed form (the gap is flow in the first step), compressible solver within 0.2%.
- Liquid conservation (178 C run, 35-85 s): liquid volume follows the integrated evaporation to 1% (the same
  drift as v0.6.5 without suction): the suction moves liquid, it does not create it.

## Nesic-Vodnik runs (F = 100, quarter domain)

Scripts: cases/crustSuctionBoiling (nvmass.py mass from the logs, centreT.py centre temperature from saved fields,
budget.py liquid budget, liqsplit.py liquid in crust/core, compare_nv.py figures).

**178 C, 8 cells/R** (restart of the v0.6.5 run at 35 s, knudsen + crustLimitedEvaporation + radiation as v0.6.5,
plus suction and boiling), `nv178_suction_boiling.png`. The crust covers only 9-54% of the surface at first (open
crust: the wet front feeds the sheared rear crust), closes at 44 s; the fluid core then drains into the crust by
52 s and a hollow shell remains (centre region alpha 0.5, all liquid in the crust layer). Up to 60 s the mass rate
is that of v0.6.5 within 5% and the centre temperature the same: the drop is still in its constant-rate stage at
this point, because the model's first-stage rate is 0.56 x the experiment (gas-side Nusselt number 19% low at
8 cells/R, docs/nesicVodnik). From 60 s the pores of the crust interior feed the surface (this segment ran before the interior drain was limited to the pore liquid; transfers were demand-limited, so the rate is unaffected): the rate stays at
3.1e-8 kg/s (v0.6.5 trend 2.6e-8). The water is used up at 72 s (liquid volume = solids volume), against ~40 s in
the experiment. No cell boiled: the liquid that is left sits in the evaporating crust and stays at 55-66 C;
liquid reaches the boiling point only once the drop is hotter than the wet bulb, which this model reaches after
the water is gone.

**101 C, 6 cells/R** (fresh run, gel-point lock at cMax 0.42 from 30 s, crust physics from 90 s; both branches
from the same 90 s state), `nv101_suction.png`. The circulating drop is uniformly mixed and gels at once, so the
liquid comes from the pores of the gel interior (without that path the suction did nothing). With suction the
rate stays at 1.56-1.72e-8 kg/s to 132 s; without it falls to 1.25e-8 (20% lower at 132 s); the centre stays 4 K cooler
(33 vs 37 C at 135 s), as the evaporating surface stays wet. The suction gives the constant-rate behaviour of the
experiment after crust formation; the mass gap to the experiment is the first-stage rate (as at 178 C).

**Solids-volume evaporation (found here, fixed by `waterLimit`, v0.7.2).** The VoF liquid fraction of a suspension or crust cell holds
the solids volume too. Once a cell has lost its water the evaporation module goes on evaporating that solids volume
as water: drop mass below the solids mass in the figures (178 C after 72 s), and no dry-crust temperature rise.
Before the suction this happened only in the last surface cells; with suction the whole drop dries, so it shows.
The suction itself drains crust pores only down to the solids volume. Next step: stop the evaporation of a cell at
its solids volume (pore liquid exhausted -> dry crust conducts heat, the temperature jump of the experiment).

## Water limit (`suspensionProperties waterLimit true`, v0.7.2, needs crust)

```
waterLimit  true;    // evaporation of a cell stops at the solids volume it holds
waterRamp   0.02;    // water share of the cell's liquid fraction over which the flux ramps to zero
```

The water of a cell is alpha - (crustSolids + alpha c). The suspension module writes a water factor
wf = clamp(water/(waterRamp alpha), 0, 1) before the evaporation step (src/demModules/suspension,
`updateWaterFactor`); the evaporation module (interfaceEvaporation `waterFactorPtr`) multiplies the coupling
coefficient of each interface face by wf of its liquid-side cell (flux and latent heat), the gas-side cell's share
of the sharp liquid sink by wf of that cell, residual (fragment) evaporation and the Hardt-Wondra liquid sink by
the cell's own wf. A suspension cell whose water is used up locks its solids into sCrust (c = 0): the dry cake keeps
its solids volume in the VoF fraction, with gas-filled pores, and no longer evaporates. Boiling and the suction's
interior drain also stop at the solids volume. The drop then dries to its solids mass.

Checks: off = bit-identical to v0.6.5 (all fields of the shell-crust case); serial vs 3 processors (shell crust
with 10% water, suction + boiling + water limit) liquid volume 8e-8, crust solids 5e-7 relative, local alpha 0.003,
T 0.8 K. Remaining (pre-existing): the VoF transport itself does not know the immobile crust solids, so flow
through a crust cell can carry part of its solids volume out (seen in the 10%-water test; Darcy drag keeps it small
in the Nesic-Vodnik crust); such a cell then simply stops evaporating.

Nesic-Vodnik with the water limit (restarts of the v0.7.1 suction + boiling runs; `nv178_waterlimit.png`,
`nv101_waterlimit.png`):
- 178 C (8 cells/R, from 60 s): the drop dries at ~82 s, evaporation falls to zero and the centre jumps from 60 C
  to 165 C within ~10 s (experiment: 57 to 170 C in ~8 s, at 37-45 s). The mass levels off.
- 101 C (6 cells/R, from 135 s): dry at ~185 s, centre from 33 C to 99 C by 198 s (experiment: jump at 63-79 s).
- The model now shows the measured shape (constant-rate drying through the crust, then a sharp temperature jump
  when the water is gone), but 2.2-2.7x later than measured, because the first-stage drying rate is low
  (gas-side Nusselt number 19% low at 6-8 cells/R; the 12/16 cells/R cluster runs test this).
- The plateau mass is 0.16-0.23 mg below the solids mass: cells that had already lost part of their solids volume
  before the restart with the water limit (v0.6.5-v0.7.1 physics from crust formation on). Runs with the water
  limit from the start (the cluster kit) do not have this.
- No cell boiled: the liquid is used up at the crust before any of it is above 100 C.
