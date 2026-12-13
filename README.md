# demInterFoam

A resolved CFD-DEM solver for solid particles in two-phase (gas–liquid) flows that captures how particles interact with the interface.
Built on **ESI OpenFOAM v2606** (pinned): interFoam (VOF) + fictitious-domain immersed boundary + OpenFOAM's
Lagrangian colliding cloud for the DEM.

Status: v0.1, under development. See `docs/DESIGN.md` (design, plus a status section at the end).

| Path | Content |
|---|---|
| `applications/demInterFoam` | Solver: `resolvedCoupling` (IBM forcing, force/torque, contact-angle extrapolation), `sphereContact` (mesh-independent DEM contact) |
| `cases/` | `tenCate` (settling sphere), `floating` (capillary equilibrium, g = 0), `waterEntry` (5 mm sphere entering water) |
| `baseline/MPPICInterFoam` | Point-particle baseline (stock MPPICInterFoam) for the water-entry case, with its report |
| `tools/` | Dev-container helper and plotting scripts |
| `docs/` | Design, dev environment, verification plots |

## Build
```
wmake applications/demInterFoam      # inside an OpenFOAM v2606 environment
```
See `docs/DEV_ENVIRONMENT.md` for the container route used in the cloud.

## Cases
Template placeholders (NX, NZ, ENDTIME, VEL, THETA, NU, RHOF) are replaced with sed before running `Allrun`.
