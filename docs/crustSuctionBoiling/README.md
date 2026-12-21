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
