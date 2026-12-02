# Release v1.0

The first release of the repository of "The cost of beyond-quantum correlations in pilot-wave theory": five papers,
with the code, the run logs and the claims register behind them. Each paper cites this release. Each paper is dated
2 December 2026; each paper's DOI is pending.

## Papers

- **`papers/pr-box-cost/`**: "The relative-entropy cost of a Popescu–Rohrlich box in pilot-wave theory".
  - For a singlet measured by Stern–Gerlach magnets, the cost of reaching `|S| = 4` with both marginals at one half
    is `-ln q`, with `q` the Born measure of the extremal class. The cost is `(1/2) ln 2` at the settings that maximise
    the quantum CHSH value.
  - Its minimum over all setting arrangements is `ln(3√3/4) ≈ 0.2616` nats, at an arrangement whose equilibrium value
    is `14√3/9`.
  - Lean proofs: `CheapestSettings.lean`, `Parity.lean`.
- **`papers/guidance-order-structure/`**: "The order structure of the two-particle guidance flow".
  - The settings enter the singlet's guidance field Möbius-linearly through `tan²(θ/2)`.
  - The Jacobian's off-diagonal entries carry the sign of `−cos θ` everywhere, so the flow is monotone.
  - The flow decouples exactly at `θ = π/2`.
  - Lean proofs: `GuidanceAlgebra.lean`.
- **`papers/cost-across-dimension/`**: "The cost of a Popescu–Rohrlich box across dimension in pilot-wave theory".
  - A pilot-wave model of the CGLMP measurement reproduces the quantum values at `d = 2, 3, 4`.
  - With outcomes sent to the packets in order, the cost of `I_d = 4` rises: 0.346, 0.429, 0.466 nats (± 0.002). At
    `d = 4` the cost depends on the placement of outcomes on packets.
  - Over the symmetric Schmidt family, the minimum is displaced from maximal entanglement. The cost there is not a
    function of the influence measure.
- **`papers/flow-structure-above-two/`**: "Total positivity decides whether a two-particle guidance flow is monotone".
  - The coupling is a positive factor times a local covariance of branch momenta.
  - Total positivity of order two of the squared-amplitude matrix makes the flow monotone. CGLMP's circulant cannot
    meet it above two outcomes, and its coupling takes both signs.
- **`papers/no-signalling-cost-away-from-maximal-entanglement/`**: "The relative-entropy cost of staying
  non-signalling at the algebraic maximum away from maximal entanglement in pilot-wave theory".
  - Away from the singlet, staying non-signalling at `|S| = 4` costs a positive amount for spin measured in a plane.
  - It costs nothing for CGLMP's measurement at two outcomes. At three outcomes the cost is present even at maximal
    entanglement.

Each paper's folder also holds:
- `paper.json`;
- its figures' scripts and data;
- `literature.md`, the draft-time literature pass;
- `references-checked.md`, every reference resolved against its DOI or arXiv record, with the read scope at the place
  cited;
- `zenodo-record.md`, the text of its archive record.

## What the papers rest on

- **`claims.md`**: 36 claims.
  - 6 proved (Lean 4 v4.36.0 with Mathlib v4.36.0, commit `fc4f59e`).
  - 13 computed (a Rust test and its run log).
  - 16 derived (the derivation written out).
  - 1 stated.
  - Every proved or computed statement has been accepted.
- **`review/`**: the referee checks of the papers, and an attack on each paper before release
  (`review/2026-12-02-attack-of-the-five-papers.md`).
- **`compute/`**: five Rust crates. Each test states its criterion before its run and the control that must fail.
  `compute/lean/` holds the Lean proofs.
- **`runs/`**: the full output of every run the papers, claims and checks cite, 2026-11-27 to 2026-12-02.

## Checks made for this release

- The apparatus placement at `d = 4` (claim C36).
- The separator's scale (C15, restated: exact in packet width; measured in impulse and duration, and failing at
  `Kσ = 3`).
- The cost minimum over the Schmidt family by Born sampling (C16, C17).
- The finite magnet, cell for cell (C9).
- The coupling sign, in an independent implementation and across the apparatus scale (C30, C31).

## Not in this release

The study's working notes, journals, search records, source files and leads are not published.

- The code points only to published files.
- Some `literature.md` files and some entries in `claims.md` and `review/` still name working files. They record where
  a search or a question came from. The evidence each claim rests on is published:
  - its test and its run;
  - its derivation;
  - or its referee check.

## Licences

- The code (`compute/`) is under the MIT licence (`LICENSE`).
- Under CC BY 4.0 (`papers/LICENSE.md`): the papers, their figures and data, `claims.md`, `review/`, `runs/` and
  `data/`.
