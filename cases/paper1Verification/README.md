# Paper 1 verification cases

Cases and scripts that close the verification gaps of Paper 1 (method paper). All cases are built from the
validated resolved setup (`cases/waterEntryComparison/anim_res`: paraboloid curvature, contact-angle ghost points,
PLIC with geometric face fraction, CSF on fine meshes or the potential force on coarse ones) by `mkcase.py`.
Nothing here changes a solver default. Results: `docs/verification/paper1_verification.md`.

| Script | What it does |
|---|---|
| `mkcase.py floating <dir> dh=10 theta=60 start=above` | floating sphere without gravity (contact angle) |
| `mkcase.py drop <dir> dh=20 force=csf` | static drop in an octant (Laplace pressure, parasitic currents) |
| `mkcase.py entry <dir> ...` | sphere entering water at a prescribed speed |
| `tools/floating_level.py <case>` | sphere centre minus the far-field level, over time |
| `tools/drop_stats.py <case>` | pressure jump and max/rms velocity over time |
| `tools/restart_compare.py <a> <b>` | particle and field differences between a run and its restart |
| `tools/entry_cavity.py <case>` | air volume below the free surface near the sphere, per sphere volume |
| `plots/*.py` | journal figures (style in `tools/paper/pubstyle.py`: Elsevier widths, STIX, PDF + 300 dpi PNG) |

Ten Cate E4 uses `cases/tenCate` (now with `virtualMassCoeff 1`, needed for density ratio 1.17).
