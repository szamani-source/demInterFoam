# Paper drafts: demInterFoam series

Live drafts of the three-part journal series. Each paper is a LaTeX source (Elsevier `elsarticle`) with a compiled PDF.
Red **[GAP: ...]** marks in the PDFs are missing results, numbers or checks; all of them are listed in `GAPS.md`.

| Paper | Target journal | Source | PDF |
|---|---|---|---|
| 1. Framework: resolved + unresolved CFD-DEM-VOF, parallel consistency, verification, four particle methods | Computer Physics Communications | `paper1-framework/main.tex` | `paper1-framework.pdf` |
| 2. Heat, evaporation, Marangoni, particle-scale physics | Int. J. Heat Mass Transfer | `paper2-physics/main.tex` | `paper2-physics.pdf` |
| 3. Shell formation in a drying suspension droplet, four methods | Chemical Engineering Science | `paper3-drying-drop/main.tex` | `paper3-drying-drop.pdf` |

- `common/refs.bib`: shared bibliography; entries with `note = {verify}` were not read in full yet.
- `common/macros.tex`: shared macros. `\gap{...}` marks a gap; set `\showgapsfalse` to hide the marks.
- `GAPS.md`: every gap, by paper and section (regenerated on each build).
- `CHANGELOG.md`: what changed in each update.
- `tools_build.sh`: rebuilds the PDFs and `GAPS.md` (needs `latexmk` and TeX Live with `elsarticle`;
  on Ubuntu: `sudo apt install texlive-latex-extra texlive-publishers texlive-science latexmk`).

Planning documents: [storyboard](https://claude.ai/artifact/H1oZ7uDxmr7VBgo9pAK5cw),
[literature review and target journals](https://claude.ai/artifact/PcFwX6dAbLQ9TCsJWH36iL),
[project map](https://claude.ai/artifact/FMQbfKVyAYkffXU8VFuqaZ).

Version history: every update is also committed to the GitHub repository under `papers/` on the drafting branch.
