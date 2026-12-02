# Release v1.1

v1.1 adds a reading edition of one paper to release v1.0 (`papers/RELEASE-NOTES-v1.0.md`). Nothing in v1.0 changes:
every paper, its `paper.pdf`, the code, the run logs and the claims are as they were, and the papers still cite v1.0.

## Added

- **`papers/pr-box-cost/paper-macmillan.pdf`**: "The relative-entropy cost of a Popescu–Rohrlich box in pilot-wave
  theory", set as a reading edition after Macmillan's mathematical books of the 1870s. Its title page says so in one
  line and names the APS version as the paper of record.
  - The same text, numbers, date (2 December 2026) and references as `papers/pr-box-cost/paper.pdf`. The reference
    list is that paper's `paper.bbl`, input unchanged.
  - Its source `paper-macmillan.tex`, the style `clifford.sty`, and the paper images `paper-ground.jpg` and
    `paper-grain.png` are beside it. Build: `tectonic -X compile paper-macmillan.tex`.
  - Its figures, `fig1-macmillan.pdf` and `fig2-macmillan.pdf`, are `fig1.py` and `fig2.py` run unchanged
    (matplotlib 3.11.1, the version that made `fig1.pdf` and `fig2.pdf`) with a transparent ground, so that they sit
    on the edition's paper. Rendered on white at 150 dpi, each is identical, pixel for pixel, to the figure of
    record.
- `papers/README.md`, `papers/LICENSE.md` (the style file and images are MIT), `README.md` and `CITATION.cff`
  (version 1.1) say so.
