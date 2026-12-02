# Referee check of the four earlier papers (2026-11-27)

A referee's check of the four earlier papers, over C1-C31 (`claims.md`). The agent that ran it also produced the
work and shares its blind spots, so every line below points at a run, a proof, a derivation or a passage. Runs are in
`runs/2026-11-27.log` unless named. The tests are in `compute/crates/stern-gerlach-guidance/tests/` and
`compute/crates/cglmp-guidance/tests/`; the Lean files are in `compute/lean/Study/`.

## 1. Targets, and the reason each would be true

- **`pr-box-cost`.** The minimum relative entropy (nats) of a configuration distribution from Born, subject to
  `|S| = 4`, is `-ln q`, with `q` the Born measure of the extremal class. It is `(ln 2)/2` at the settings maximising
  the quantum CHSH value, and `ln(3 sqrt 3 / 4)` at its minimum over settings. *Reason:* `S` is the average of an
  integer field `w` (so the optimum conditions Born on `{w = -4}`); the outcome level sets are nested in `|theta|`
  (so `q` is a gap of two marginals); the flow is odd under reflection (so the marginals stay at 1/2).
- **`cost-across-dimension`.** The cost of `I_d = 4` in the CGLMP guidance model rises with `d` (`0.3515, 0.4319,
  0.4732`), while the polytope floor falls. *Reason:* the extremal class is a basin structure of the flow, which
  shrinks relative to the Born measure as more branches compete.
- **`guidance-order-structure`.** The settings enter the flow only through one scalar, Möbius-linearly. The
  off-diagonal Jacobian has the sign of `-cos theta` (monotone flow); at `pi/2` the flow decouples; the level sets
  are nested. *Reason:* two amplitude classes, branch Gaussians that factorise.
- **`flow-structure-above-two`.** The off-diagonal Jacobian is a positive factor times a local covariance. TP2 of the
  squared-amplitude matrix is sufficient for monotonicity, and CGLMP's circulant can never meet it above `d = 2`.
  *Reason:* exponential-family derivative, then association of TP2 laws.

## 2. What must be true, how each fails, and what was checked

| # | Assumption | How it fails / what would show | Check | Result |
|---|---|---|---|---|
| A1 | The setting dependence is through `|a - b|` only (C1) | outcome maps differ at equal `|theta|` | derivation: the branch weights are `(1 + c s1 s2)/4`, `c = -cos theta` (two-spin Ising form, `single_crossing_in_the_coupling.rs`) | survived (derived) |
| A2 | Nesting of `{p_theta = +1}` (C2, C24) | a configuration with two crossings | proof by Kamke-Müller comparison + census with null (`single_crossing_in_the_coupling.rs`) | survived, equal magnets |
| A3 | Nesting with unequal magnets (pr-box-cost's 2.5 and 6.25 claim) | double crossings at `k_2 != k_1` | `reflection_oddness_unequal_magnets_and_readout_time.rs` (T4), `k_2 = 2.5 k`: the proof's mechanism is absent as predicted (a diagonal sign changes in 20,000 of 40,000 trajectories), yet 0 of 1,600 configurations cross twice | survived by measurement only; outside the proof |
| A4 | The outcomes are odd under `z -> -z` (C7's premise); the earlier map was built equivariant, so imposed | `v(-z) != -v(z)` | derivation (correlated and anticorrelated pairs carry equal weights at the singlet) + (T1): field odd to `5.3e-16`, null `0.41`; outcome pairs 0 of 400 not odd | survived: a property of the flow, not imposed |
| A5 | Conditioning on the extremal class leaves marginals at 1/2 (C7) | marginal off 1/2 | Lean `Parity.lean`, `conditional_marginal_half`, given A4 and C25 | survived (proved, given premises) |
| A6 | The minimum over settings is `ln(3 sqrt 3/4)` (C6); the paper reduces to "all three at a common magnitude" in one sentence | an arrangement below it | Lean `CheapestSettings.lean`, `gap_le`, `cost_ge`, `cost_attained`, over all real settings | survived (proved, given C4) |
| A7 | The outcome read-out time `T = 2` is not chosen to give the number | `q` drifts with `T` | (T5): `q = 0.70478` at `T = 0.5, 1, 2, 4` identically, `-1.0` SE from `1/sqrt 2`; at `T = 0.1` (packets unseparated) `q = 0.327`, as predicted | survived |
| A8 | The paper's six-digit costs are converged (C12, C13) | grid bias | Born-sampled recomputation (`cost_of_the_algebraic_maximum_across_dimension.rs`) | **failed as digits**: biased `3e-3` to `7e-3` nats high (d = 4: 3.9 SE); the ordering survived |
| A9 | The cost is a property of state and measurement, not of which outcome the apparatus sends to which position | `q` changes with the label placement | `apparatus_label_placement.rs` (d = 3) and `apparatus_label_placement_dimension_four.rs` (d = 4) | see section 4; closed 2026-12-02, section 7: **failed at d = 4** (placement dependence), held at d = 3 (derived) |
| A10 | No ordering of rows and columns makes CGLMP's matrix TP2 (C29 as worded in the abstract) | a TP2 ordering exists | `apparatus_label_placement.rs` (T3): 0 of 36 (d = 3) and 0 of 576 (d = 4), every setting pair | survived, stronger than the paper's natural-order argument |
| A11 | C29's "same argument at every d >= 3" | a counterexample at larger d | argument: the minors of adjacent rows and columns give `f(m)^2 >= f(m-1) f(m+1)` for every residue `m` (they cover all residues when `d >= 3`); the product over a cycle forces equality, so `f` is geometric with ratio `r`, `r^d = 1`, so constant | survived (argument written here, not in the paper) |
| A12 | The covariance identity (C26) | central differences disagree | derivation: `d<p_k>/dz_2 = Cov_pi(p_k, d ln B_l / dz_2) = (t/D) Cov_pi(p_k, p_l)`, the exponential-family derivative | survived (derived) |
| A13 | The relative entropy at `t = 0` is the cost at all times | cost depends on when it is evaluated | argument: `rho` and `|psi|^2` are transported by the same velocity field, so `int rho ln(rho/|psi|^2)` is constant (fine-grained H) | survived (argument) |
| A14 | The extremal-class ensemble does not depend on the settings (measurement independence) | `rho` conditioned on a setting-dependent set | argument: `E` is defined through the outcomes at all four setting pairs of each configuration, fixed before any setting is chosen | survived (argument) |
| A15 | The axis-crossing direction (C23) | wrong sign on an axis | derivation from the Ising form: at `z_1 = 0`, `<s_1> = tanh J tanh h_2`, sign `sign(c) sign(z_2)` | survived (derived) |
| A16 | The closed-form arithmetic | mis-evaluated constants | scratch arithmetic (2026-11-27): `14 sqrt 3/9 = 2.694301`, displacement `9.7356` deg, floors `0.158347`, `0.148465`, ratio `11.31`, `ln 16 = 2.772589` | survived |
| A17 | Kullback-Leibler is the right measure of the departure | another divergence gives another number | not checkable: a choice. KL is Valentini's H-function, the papers say so, and any f-divergence gives a different function of `q` | untestable (a definition) |
| A18 | The impulse magnet stands for a real one (C9) | finite-duration magnet changes the map | the earlier `finite_magnet.rs` only | untested here; checked 2026-12-02, section 7: survived |
| A19 | `q` is independent of separator scale (C15) | `q` moves with `K`, `sigma`, `t_end` | the earlier runs only | untested here; checked 2026-12-02, section 7: survived for `K sigma >= 5`, fails at `K sigma = 3` |
| A20 | The minimum of the cost is displaced from maximal entanglement; the influence is monotone (C16, C17) | no displacement, or a non-monotone influence | September only; the influence measure is Mousavi's | untested here; checked 2026-12-02, section 7: survived at d = 3 and for the influence; d = 4's factor untested |
| A21 | The coupling takes both signs at d = 3, 4 for CGLMP; one sign for the TP kernel (C30, C31) | one sign | the earlier runs only | untested here; checked 2026-12-02, section 7: survived |

## 3. Effect removed

- Nesting census: coupling made non-monotone in `c`; double crossings at Born measure `0.906` (it fires).
- Ising identity: `J` reversed; `1.97` against `8.5e-13`.
- Oddness: unequal `(++)`, `(--)` weights; `0.41` against `5.3e-16`.
- Cost: product state, `P_kl = 1/9`; 0 extremal configurations in 30,000, maximum `I_3 = 2` (CGLMP's local bound).
- Möbius: `sin^4`/`cos^4` weights; `196` against `6.2e-12` (redesigned test; the first design is a `fail` on its own
  sample count and is kept).
- Decoupling: `pi/2 + 0.05`; `0.997` against `5.7e-14`.

## 4. Conditions changed

- Read-out time (A7): prediction written first, held.
- Unequal magnets (A3): the proof's mechanism predicted lost diagonal invariance, and it was lost; single crossing
  held anyway. The nesting result is therefore wider than its proof.
- Apparatus placement (A9). d = 3: every placement of three labels is a rotation or reflection of the cyclic structure
  `(k - l) mod 3`. `q` took exactly two values: `0.6559` (rotations) and `0.6578` (reflections), each `+/- 0.0027`, so
  0.7 SE apart, and `<I_3>` stayed at its quantum value. A weak test by construction. d = 4
  (`runs/2026-11-27-apparatus-label-placement-dimension-four-full.log`, M = 30,000, same configurations for every
  placement): identity `[0,1,2,3]` `q = 0.6409`; `[0,2,1,3]` `0.6354` (-2.0 SE); `[1,0,2,3]` `0.6504` (+3.4 SE);
  `[0,1,3,2]` `0.6513` (+3.7 SE); SE `0.0028` each, unpaired. `-ln q` spans `0.4287` to `0.4535`. `<I_4>` stayed at
  its quantum value at every placement (the known-data check passed). By the declared criterion (4 unpaired SE)
  placement dependence is **not established**. But the spread, `0.025` nats in `-ln q`, is about two thirds of
  the whole d = 3 to d = 4 rise in the cost, and the unpaired SE overstates the noise of a difference taken on the same
  configurations. **Open; next check:** a paired test, the outcome tables of two placements on one sample, counting
  the configurations whose extremal membership differs.

## 5. The construction

- A threshold chosen after the result: the `T = 2` read-out and the `K`, `sigma` values are the earlier papers', fixed
  before 2026-11-27; A7 shows `q` does not depend on `T` once the packets separate. The Möbius criterion was corrected
  once and recorded (`mobius_metzler_decoupling.rs`).
- Precision beyond the method: the paper's six digits (A8).
- Something else producing the same result: an independent-sign control (C8) costs `ln 16`, which is arithmetic
  (`(1/2)^4`); the dynamics' extremal set is `11.3` times larger (A16).

## 6. Verdict

**Survived:** A1, A2 (equal magnets), A4, A5, A6, A7, A10, A11, A12, A13, A14, A15, A16; A3 by measurement only.

**Failed:** A8: the papers' six-digit costs and extremal measures, biased by the grid (`3e-3` to `7e-3` nats); the
qualitative claims stand.

**Untested:** A17 (a definition, not checkable); A18, A19, A20, A21 (the earlier runs only; not repeated here).

**Void:** none. Every removed-effect run fired.

**Open:** A9, apparatus placement at d = 4. Unpaired: within 4 SE (max 3.7). Paired test owed. If it holds, C12's
comparison across dimension is a comparison at one placement, and C15's "independent of the separator" covers the
apparatus scale only.

**Label:** `pass` for the targets of `guidance-order-structure` and `flow-structure-above-two` as stated, and for
`pr-box-cost`'s closed forms. `cost-across-dimension`: `pass` on the ordering and the second term; `fail` on its
quoted digits (A8); `open` on A9 (placement dependence at d = 4).

## 7. Items closed on 2026-12-02

Each check below is a test whose criterion was written in its docstring before its full run; the docstring carries the
outcome. Runs are in `runs/` under the names given.

- **A9, apparatus placement.** `compute/crates/cglmp-guidance/tests/apparatus_label_placement_paired_dimension_four.rs`;
  `runs/2026-12-02-apparatus-label-placement-paired-dimension-four-full.log` and `...-with-T2-full.log`.
  - Derivation: label rotation (`w` is circulant, `I_d` sees only `A - B`) and position reversal (`v(-z) = -v(z)` under
    the reversed placement; Born is even) leave the Born measure of the extremal class unchanged. At d = 3 they reach
    all six placements, so **at d = 3 the cost does not depend on the placement**, exactly. At d = 4 they leave four
    orbits. Both symmetries checked on the integrated flow: 0 of 120,000 configurations differ.
  - Paired measurement, M = 120,000, null `z = -0.72`: **at d = 4 `q` depends on the placement** (`|z|` 4.6 to 10.5
    for five of six orbit pairs). Cost `-ln q + T2` per orbit: `0.4688` (natural order), `0.4351`, `0.4853`,
    `0.4359` nats; `T2` moves from `0.0078` to `0.0347`.
  - Inference, as declared: C12's comparison across dimension is a comparison at the natural order. At two of the
    four orbits the d = 4 cost exceeds d = 3's `0.429` by `0.006` to `0.007`, about 2 SE: the rise is not established
    there. C15 covers the apparatus's scale, not its placement. New claim C36.
- **A18, finite magnet (C9).** `compute/crates/bohm-chsh/tests/finite_magnet_outcome_map_cell_for_cell.rs`;
  `runs/2026-12-02-finite-magnet-outcome-map-cell-for-cell-full.log`. The earlier test did not compare cells. This one
  does: 0 of 4 x 160,000 cells differ at each of three durations; null 0. Survived.
- **A19, separator (C15).** `compute/crates/cglmp-guidance/tests/extremal_measure_and_the_separator.rs`;
  `runs/2026-12-02-extremal-measure-and-the-separator-full.log`.
  - `sigma`: exact by scaling (derived; 0 of 40,000 outcome tables differ).
  - `t_end` 2 against 4: 0 differ.
  - `K` = 5, 10, 20, 40: 1 of 40,000 configurations changes.
  - `K = 3`: `q` lower by `0.0066` (16 SE), where the packets never separate by more than six widths.
  - The predicted `(K sigma)^-2` approach failed (the change falls far faster), so the independence above `K sigma = 5`
    is measured, not derived. Survived as restated.
- **A20, Schmidt family (C16, C17).**
  `compute/crates/cglmp-guidance/tests/cost_minimum_and_influence_over_the_schmidt_family.rs`;
  `runs/2026-12-02-cost-minimum-and-influence-over-the-schmidt-family-full.log`. This is an independent implementation.
  - C16 at d = 3: `cost(1.00) - cost(0.89) = +0.0080 +/- 0.0005`; the cost at 0.79 and 1.15 is higher still.
  - C17: the influence is strictly monotone at d = 3 and 4.
  - Not checked: C16's d = 4 factor of 4.05, whose minimum is too shallow for sampling. Survived, d = 3 and C17.
- **A21, the coupling's sign (C30, C31).**
  `compute/crates/cglmp-guidance/tests/coupling_sign_circulant_and_totally_positive_kernel.rs`; `runs/2026-12-02.log`.
  This is an independent implementation, by central differences.
  - The d = 3 witnesses reproduced to four digits; both signs at d = 3 and 4.
  - The kernel `exp[-(k-l)^2/2]` is TP2 by derivation, so C31 follows from C27, and the measurement agrees (one sign).
  - The d = 2 control holds.
  - Across the apparatus scale (the paper's "K from 1 to 100, sigma from 0.25 to 4"): both signs for CGLMP and one
    for the kernel at four corners, at the same stage of separation. A first version at fixed times was ill-formed
    and is kept in `runs/2026-12-02.log`. Survived.

**Verdict, updated 2026-12-02.**
- Survived: A18, A19 (as restated), A20 (d = 3 and C17), A21.
- Failed: A9 at d = 4, against C12's comparison read as placement-free.
- Open: none of A9, A18-A21. The d = 4 factor in C16 stays on the grid computation alone.
- Label for `cost-across-dimension`: `pass` on the ordering at the natural placement and on the second term; `fail` on
  the rise with dimension as a placement-free statement; the paper must say so.

