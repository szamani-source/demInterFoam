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

**Locking off is needed before 30 s.** With the normal lock (cMax 0.64, cLock 0.95) the runs without trace drag locked 13 %
(101 C) and 26 % (178 C) of the solids at the wind side within 30 s, and 49 % with `darcy false`. The runs with trace drag lock
none. The cause of this early packing is open; it raises the rate by itself, so those runs are not used here.

**What is left.** A one-drop balance with full Ranz-Marshall transfer and radiation loses half the mass in 59 s and 25 s, close to
the experiment. So the rest of the first-stage gap is transfer still 10 to 20 % below the correlation (which itself is
uncertain by about that much) and, at 6 cells/R, the coarse mesh. The corrected case has not been run at 12-16 cells/R.
After the crust closes, the 101 C rate falls to 17-18 ug/s with or without the correction; the measured mass shows no such fall.

## Suction, boiling, water limit

- No effect before the crust closes (about 84 s at 101 C, 35 s at 178 C).
- After it, at 90-125 s and 101 C, the rate is 17.5 ug/s with them and 12.0-12.6 without. Boiling removes at most 0.002 mg.
- **Open defect:** with the water limit the drops still end 0.04 to 0.22 mg below their own solids mass, so late-time masses
  and the time of the temperature jump are not reliable.

## 50 um drops (DEM and the other methods)

![Small drops](cluster_small_drops.png)

- **Speed-up F.** F = 50 shortens the time to lose half the liquid by 9 % (90 to 82 ms at 10 cells/R, 91 to 83 ms at 5). The final crust
  radius shows no regular trend. There is one particle seed per case, so scatter and effect of F cannot be separated.
- **Methods, F = 1, 10 cells/R.** Final outer crust radius 0.64 R0 (DEM), 0.60 (coarse-grained), 0.63 (MP-PIC), 0.61 (continuum). At F = 20
  the continuum gives 0.76 against 0.65. The coarse-grained and MP-PIC octants hold 7 parcels, too few for a crust thickness.
- Six of the 17 cases evaporate 9 to 15 % more water than the drop holds: the three continuum cases (no water limit), `t2m_cpr10_F1_cg2`,
  `t2m_cpr10_F20_mppic2` and `t2_cpr5_F1`. Do not use their final stage.
- The trace drag does not matter here: dCrust is 3 um, so the drag is 35,000 times weaker.
