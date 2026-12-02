# Papers

One folder per paper: its LaTeX source `paper.tex`, the built `paper.pdf`, its references `refs.bib`, and each
figure's script `fig*.py` with the data it plots. Each paper names the test in `compute/` and the run log in `runs/`
behind each number.

`papers/pr-box-cost/` also holds a reading edition, `paper-macmillan.pdf`, built from `paper-macmillan.tex` with
`tectonic -X compile paper-macmillan.tex`. It is the same paper -- text, numbers, date, references -- set after
Macmillan's mathematical books of the 1870s, on a crown octavo page in Old Standard, with the style `clifford.sty` and
the paper images `paper-ground.jpg` and `paper-grain.png` beside it. Its figures `fig1-macmillan.pdf` and
`fig2-macmillan.pdf` are `fig1.py` and `fig2.py` run unchanged with a transparent ground. Its reference list is the
APS version's `paper.bbl`, input as it stands. `paper.pdf`, the APS version, is the paper of record.
