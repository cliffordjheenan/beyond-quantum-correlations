# The cost of beyond-quantum correlations in pilot-wave theory

In pilot-wave (de Broglie-Bohm) theory, quantum correlations are bounded only while the hidden configurations follow
the Born distribution. How far must a distribution depart from Born, measured as its relative entropy, to produce
correlations beyond the quantum bound, up to the algebraic maximum of a Bell expression -- and what does that price
say about non-locality and non-signalling?

Clifford James Heenan, ORCID [0009-0002-6449-3302](https://orcid.org/0009-0002-6449-3302).

## Papers

| Folder | Title |
|---|---|
| `papers/pr-box-cost/` | The relative-entropy cost of a Popescu-Rohrlich box in pilot-wave theory |
| `papers/guidance-order-structure/` | The order structure of the two-particle guidance flow |
| `papers/cost-across-dimension/` | The cost of a Popescu-Rohrlich box across dimension in pilot-wave theory |
| `papers/flow-structure-above-two/` | Total positivity decides whether a two-particle guidance flow is monotone |
| `papers/no-signalling-cost-away-from-maximal-entanglement/` | The relative-entropy cost of staying non-signalling at the algebraic maximum away from maximal entanglement in pilot-wave theory |

Each folder holds the LaTeX source, the built PDF, the references, and each figure's script with the data it plots;
`paper.json` (title, author, abstract); `literature.md`, the draft-time literature pass; `references-checked.md`, each
reference resolved against its record; and `zenodo-record.md`, the text of the paper's archive record. This is release
v1.2.2: v1.2, whose notes are `papers/RELEASE-NOTES-v1.2.md`, with the DOI of `pr-box-cost` added here and in `CITATION.cff` and the count of
claims corrected; the papers are those of v1.2. The notes of v1.1 are `papers/RELEASE-NOTES-v1.1.md`, and those of v1.0,
which the papers cite, `papers/RELEASE-NOTES-v1.0.md`.
On Zenodo: `pr-box-cost`, https://doi.org/10.5281/zenodo.25555142 (all versions). The other four papers' DOIs are pending.

## Claims

`claims.md` lists every claim the papers make -- 37 in all -- with its status: `proved` (a Lean theorem, 6), `computed`
(a test and the log of its run, 13), `derived` (a derivation written out, 17) or `stated` (as its paper states it, not
re-examined, 1). Each entry names its evidence. `review/` holds the referee checks of the papers and the attack on each
before release.

## Reproducing

- **Computations** (Rust, `compute/`): `cargo test --release -p <crate> --test <name> -- --nocapture` from
  `compute/`, for the test a claim or paper names. Each test states in its docstring what it checks, the criterion
  declared before its run and the control that must fail. The outputs the papers cite are in `runs/`; data the
  figures read are beside each figure, and outcome tables in `data/derived/`.
- **Proofs** (Lean 4 with Mathlib, `compute/lean/`): `lake exe cache get`, then `lake build`. The theorems are in
  `compute/lean/Study/`.
- **Figures**: `python3 fig1.py` (and so on) in a paper's folder, with matplotlib.

## Use of AI

The work was done with Claude, Anthropic's AI model, under the author's direction: see `AI-DISCLOSURE.md`.

## Licence

The code (`compute/`) is under the MIT licence (`LICENSE`). The papers, their figures and data, `claims.md` and
`review/` are under Creative Commons Attribution 4.0 International (`papers/LICENSE.md`). How to cite:
`CITATION.cff`.
