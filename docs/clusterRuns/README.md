# Cluster runs, December 2026 (solver v0.7.2, 25 cases)

All 25 cases finished. The reduced tables came back as `analysis_20261228.tar.gz` (project folder
`cluster/results/`). Times are real times (F x simulated time), masses are for the whole drop.

## Nesic-Vodnik drops against the experiment

![Mass and centre temperature](cluster_vs_experiment.png)

| | 101 C | 178 C |
|---|---|---|
| first-stage rate, experiment [ug/s] (95 % bootstrap range) | 43.7 (34 to 50), 0-49 s | 88.7 (71 to 104), 0-29 s |
| same window, earlier 8 cells/R run | 29.5 | 59.2 |
| same window, cluster 12 / 16 cells/R (`sb`) | 31.5 / 32.0 | 63.8 / 64.5 |
| time to lose half the mass: experiment (line fit) | 56 s | 23.5 s |
| cluster 16 cells/R | 87 s | 38 s |
| trace drag removed, 6 cells/R (below) | 76 s | 30 s |
| water gone (mass within 2 % of m0 above the solids): cluster 16 cells/R | 135 s | 57 s |
| same, trace drag removed, 6 cells/R | 124 s | 48 s |
| centre passes 60 C in the experiment | ~70 s | ~33 s |

- **Mesh.** 12 to 16 cells/R changes the 5-25 s rate by +1.8 % (101 C) and +0.9 % (178 C). The rise from the 8 cells/R
  runs is 8-9 %, and part of it is radiation, which those runs lacked in the first stage. Mesh is not the gap.
- **Cause found.** The evaporation, as Sherwood number over the Ranz-Marshall value for the current drop size, falls from
  ~0.85 at 10 s to 0.57 at 80 s (101 C), the same at 12 and 16 cells/R. The receding surface leaves traces of solids
  (volume fraction 1e-4 to 4e-4) in the gas cells it has swept. The Kozeny-Carman drag of the crust applied to any
  sCrust > 0, and with dCrust = 16 nm the permeability length sqrt(k) there is 3 to 9 um, against a layer of tens to
  hundreds of um: the air in that layer stands still.

![Cause](trace_drag_cause.png)

## `crustMinSolids` (suspensionProperties, default 0)

Drag and pore factors act only where the crust solids are at least `crustMinSolids` x cLock cMax. 0 is the old
behaviour: bit-identical in every field to the solver before the change over 423 steps of a 178 C drop with crust.
0.1 is the crust-cell threshold that the suction model already uses. `mknv.py ... crustMinSolids=0.1`.

Same-mesh pairs at 6 cells/R (serial or 2 cores), crust locking off until 30 s in the runs without trace drag:

| | mass lost by 29 s, trace drag on / off [mg] | Sherwood ratio off |
|---|---|---|
| 101 C | 0.947 / 1.075 (+14 %) | 0.83-0.91 to 25 s, ~0.80 at 35-65 s |
| 178 C | 1.748 / 2.137 (+22 %) | 0.85-0.92 to 27 s |

With the normal lock (cMax 0.64, cLock 0.95) and only the drag corrected, 13 % (101 C) and 26 % (178 C) of the solids locked at the
wind side within 30 s. The cause and its fix are in the next section; with it the lock can stay on from the start.

**What is left.** A one-drop balance with full Ranz-Marshall transfer and radiation loses half the mass in 59 s and 25 s, close to
the experiment. So the rest of the first-stage gap is transfer still 10 to 20 % below the correlation (which itself is
uncertain by about that much) and, at 6 cells/R, the coarse mesh. The corrected case has not been run at 12-16 cells/R.
After the crust closes, the 101 C rate falls to 17-18 ug/s with or without the correction; the measured mass shows no such fall.

## `resuspendTraces` and `holdCrustVolume` (suspensionProperties, default false)

- **Early locking.** Any cell with sCrust > 0 counted as crust, so it let liquid in but no solids. When the surface moved back over a cell
  with traces, the solids stayed behind in the cell next to it: at 0.05 s simulated the surface cell on the axis held 96 % liquid with c = 0, and the one
  behind it c = 0.48 (start value 0.16). With `resuspendTraces` only cells above the `crustMinSolids` level (which it needs) are crust. Traces go back into suspension
  once the cell's liquid fraction is at least 10 times theirs, and dried films below the level stay mobile.
- **Mass below the solids mass.** alpha of a crust cell includes the volume of its solids, but the VoF advection could carry it away, and it then evaporated
  as water: 9 % of the solids volume was gone 5 s after the crust formed, 15 % at 60 s (178 C, 6 cells/R). `holdCrustVolume` holds back the outflow of a crust cell so that
  alpha >= sCrust. Donor, receiver, mass flux and solids flux all see the same corrected flux, so liquid is conserved.

Runs at 6 cells/R with both options and `crustMinSolids 0.1`, normal lock from the start (cMax 0.64, gel point 0.42 from 30 s):

| | 101 C | 178 C |
|---|---|---|
| solids locked before 30 s | none (13 % with only the drag corrected) | none (26 %) |
| time to lose half the mass (experiment 56 / 23.5 s) | 76 s | 30 s |
| mass within 2 % of m0 above the solids | 122 s | 50 s |
| solids mass | 1.408 mg | 1.317 mg |
| final mass, integrated evaporation, steady at the end | 1.397 mg (-0.010) | 1.287 mg (-0.030) |
| final mass, from the liquid volume that is left | 1.399 mg | 1.309 mg |
| same mesh without the two options, last time of the run | not yet dry (1.467 mg at 127 s) | 1.188 mg at 62 s (-0.129), still falling |

![Corrected drops](corrected_drops.png)

- Checks: with both options off every field is bit-identical to the solver before the change (423 steps with crust). Serial against 3 processes with both on, 141 steps:
  alpha differs by at most 1e-5, cS 8e-7, sCrust 3e-8, T 0.3 K in one cell (mean 6e-5 K).
- The mass from integrated evaporation ends lower than the mass from the liquid that is left, because the evaporation that the log reports is 1 to 2 % more than
  what the VoF removes (178 C: 0.02 mg already at 30 s). This is not corrected.
- The two drops at 12 cells/R are ready as cluster update kit v0.7.3 (`cluster/prepare_cases.sh <out> v073`).

## Suction, boiling, water limit

- No effect before the crust closes (about 84 s at 101 C, 35 s at 178 C).
- After it, at 90-125 s and 101 C, the rate is 17.5 ug/s with them and 12.0-12.6 without. Boiling removes at most 0.002 mg.
- With the water limit alone the drops end 0.04 to 0.22 mg below their own solids mass, so late-time masses and the time of the temperature
  jump of the cluster runs are not reliable. `holdCrustVolume` corrects this.

## 50 um drops (DEM and the other methods)

![Small drops](cluster_small_drops.png)

- **Speed-up F.** F = 50 shortens the time to lose half the liquid by 9 % (90 to 82 ms at 10 cells/R, 91 to 83 ms at 5). The final crust
  radius shows no regular trend. There is one particle seed per case, so scatter and effect of F cannot be separated.
- **Methods, F = 1, 10 cells/R.** Final outer crust radius 0.64 R0 (DEM), 0.60 (coarse-grained), 0.63 (MP-PIC), 0.61 (continuum). At F = 20
  the continuum gives 0.76 against 0.65. The coarse-grained and MP-PIC octants hold 7 parcels, too few for a crust thickness.
- Six of the 17 cases evaporate 9 to 15 % more water than the drop holds: the three continuum cases (no water limit), `t2m_cpr10_F1_cg2`,
  `t2m_cpr10_F20_mppic2` and `t2_cpr5_F1`. Do not use their final stage.
- The trace drag does not matter here: dCrust is 3 um, so the drag is 35,000 times weaker.
