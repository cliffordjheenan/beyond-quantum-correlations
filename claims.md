# Claims

Every claim this study makes, with its status, what it rests on, and its evidence; for a proved or computed claim,
whether its statement has been accepted. An entry is never deleted, only refuted or retracted.

C1-C31 are the results of the four earlier papers, as each paper states them. A `stated` claim has not been
re-examined; its evidence line gives where its paper puts it, which is its origin, not its support. A status moves
only on a derivation, a computation or a proof named in the entry; the referee checks are in `review/`.
Statuses use `stated | derived | computed | proved | refuted | retracted`.

Common model, referred to below as **the Stern-Gerlach model**: two spin-1/2 particles in the singlet, each confined
to the deflection coordinate `z_j` of its own magnet; settings `a, b` in a plane, `theta = a - b`; impulsive magnet
giving branch `s` a mean momentum `s k`, then free Gaussian spreading; guidance `v_j = Im(psi^dag d_j psi) /
psi^dag psi`, `hbar = m = 1`; outcome = sign of the final coordinate. **The CGLMP model**: the same with `d`
orthogonal outcome states carried by an impulse to `d` packets with mean momenta `p_k = (k - (d-1)/2) K`, amplitudes
from Collins et al., PRL 88, 040404 (2002), Eq. (15). Cost = minimum Kullback-Leibler divergence (nats) of a
configuration distribution from the Born distribution `|psi|^2`, subject to attaining a prescribed Bell value.

## Paper `pr-box-cost` (`papers/pr-box-cost/paper.tex`, dated 8 Sep 2026)

## C1 -- In the Stern-Gerlach model the outcome product depends on the settings only through |a - b|

- Status: derived (2026-11-27): `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, A1 -- the branch weights are `(1 + c s1 s2)/4`, `c = -cos theta`, the two-spin Ising form, so the settings enter only through `|a - b|`
- Rests on: C18 (the branch weights carry the whole setting dependence)
- Evidence: paper, paragraph "The outcome product depends only on the setting difference"; earlier grid check,
  zero differing cells, `bohm-chsh` `tests/product_depends_on_difference.rs`
- Statement accepted: not yet
- Notes: holds when no gradient depends on the orientation of its own setting (paper's own scope).

## C2 -- The sets {p_theta = +1} are nested in |theta|

- Status: derived (2026-11-27), and computed: `pass`
- Rests on: C24
- Evidence: derivation and census in `compute/crates/stern-gerlach-guidance/tests/single_crossing_in_the_coupling.rs`
  (docstring); run in `runs/2026-11-27.log`; full state in `data/derived/single-crossing-in-the-coupling-2026-11-27.csv`
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "In the Stern-Gerlach model with equal impulses on the two wings (singlet, impulse magnet, free Gaussian branches), the sets of initial configurations on which the two outcomes agree are nested in |theta|: the set at a smaller setting difference is contained in the set at a larger one. For unequal impulses this is measured only (k_2 = 2.5 k: no configuration of 1,600 crossed twice), not derived."
- Notes: in the paper this was measured (worst violation `1.99e-4` Born measure). It now follows from C24 by
  `guidance-order-structure` Eq. (8).

## C3 -- The minimum-relative-entropy distribution attaining |S| = 4 is the Born distribution conditioned on the extremal class {w = -4}, at cost -ln q

- Status: derived (2026-11-27): `|S| = 4` with `S` the average of the integer field `w >= -4` forces every configuration of a distribution attaining it into `E = {w = -4}`; for `sigma` supported on `E`, `KL(sigma || p) = KL(sigma || p_E) - ln p(E) >= -ln q` (chain rule), with equality at `sigma = p_E`, the Born distribution conditioned on `E`
- Rests on: `S = int rho w` with `w = p00 + p01 + p10 - p11` pointwise in `{-4,...,4}` (paper Eq. 2)
- Evidence: paper, paragraphs "The correlation is an average of an integer field" and "The cost in closed form"
- Statement accepted: not yet
- Notes: a general fact about conditioning; needs only that |S| = 4 forces support on the extremal class.

## C4 -- Under nesting, q = (1/2)[cos theta_max(3) - cos theta_4]

- Status: computed (2026-11-27): `pass` at two arrangements -- at the CHSH-optimal settings `q = 0.70806 +/- 0.0016` against the formula's `1/sqrt 2` (`compute/crates/stern-gerlach-guidance/tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs`, (Z)); at differences 60, 60, 60, 180 degrees the cost `0.28371` against the formula's `ln(4/3) = 0.28768`, inside `4 SE + F` (`.../settings_minimising_the_no_signalling_cost.rs`, (K1))
- Rests on: C2, C3, marginals `P(p_theta = +1) = (1 - cos theta)/2`
- Evidence: paper Eq. (3)
- Statement accepted: 2026-11-27, Claude, on the author's delegation, as stated

## C5 -- At the settings maximising the quantum CHSH value, the cost of |S| = 4 is (ln 2)/2 nats

- Status: computed (2026-11-27): `pass` -- `0.3457 +/- 0.0017` nats in the CGLMP model at `d = 2` (`compute/crates/cglmp-guidance/tests/cost_of_the_algebraic_maximum_across_dimension.rs`), `8e-4` from `(ln 2)/2 = 0.34657`; and `q = 0.70806 +/- 0.0016` in the Stern-Gerlach model (C4's first check)
- Rests on: C4
- Evidence: paper Eq. (4); grid value `q = 0.70361` against `1/sqrt 2`
- Statement accepted: 2026-11-27, Claude, on the author's delegation, as stated

## C6 -- Over all setting arrangements the minimum cost is ln(3 sqrt 3 / 4) = 0.261624 nats, at cos M = 1/sqrt 3, where the equilibrium CHSH value is 14 sqrt 3 / 9

- Status: proved (Lean), given C4
- Rests on: C4 (the gap formula, itself resting on C2, now derived)
- Evidence: `compute/lean/Study/CheapestSettings.lean`: `gap_le` (for all real settings,
  `min(cos(a0-b0), cos(a0-b1), cos(a1-b0)) - cos(a1-b1) <= 8 sqrt 3 / 9`), `gap_attained`, `cost_ge`
  (`ln(3 sqrt 3 / 4) <= -ln q` whenever `q > 0`), `cost_attained`. `lake build` 2026-11-27 in `runs/2026-11-27.log`:
  zero errors, axioms `propext, Classical.choice, Quot.sound` only. No comparator run yet (no accepted challenge
  file).
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "Given the gap formula C4, for every choice of the four real setting angles the Born measure of the extremal class is at most 4 sqrt 3 / 9, so the relative-entropy cost of attaining |S| = 4 is at least ln(3 sqrt 3 / 4) = 0.2616 nats; that value is attained at the settings with three setting differences of magnitude M and the fourth 3M, cos M = 1/sqrt 3."
- Notes: the paper's one-sentence reduction ("the optimum has all three at a common magnitude M") is replaced in
  the proof by an argument through `(-pi, pi]` representatives. The case `cos M <= 1/2` is bounded by `3/2`. The
  equilibrium value `14 sqrt 3 / 9` and the `9.74` degree displacement are not in the Lean file.

## C7 -- At maximal entanglement w is even and each outcome odd under reflection through the origin, so the conditioned ensemble has marginals 1/2: super-quantum and non-signalling at no extra cost

- Status: proved (Lean), the measure-theoretic part, given two physical premises
- Rests on: C25 (reflection preserves the Born measure at maximal entanglement); oddness of each outcome under
  reflection (in `pr-box-cost` the outcome map is built equivariant, so it is imposed there, not measured)
- Evidence: `compute/lean/Study/Parity.lean`: `product_even`, `halves_equal`, `conditional_marginal_half`
  (`mu(E ∩ {A = 1}) = mu(E)/2` for a measure-preserving `R` negating `A`, with `R^-1 E = E`). `lake build` 2026-11-27,
  `runs/2026-11-27.log`, standard axioms only.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "If the reflection z -> -z preserves the Born measure (true for the singlet, premise C25) and negates each outcome (premise: the outcome map is odd, which the 2026-11-27 attack derived and measured for the singlet flow), then the extremal class is invariant under it, and the Born distribution conditioned on that class gives each outcome +1 with probability exactly 1/2."
- Notes: the derivation in `stern-gerlach-guidance/tests/single_crossing_in_the_coupling.rs` (`sign X`, `sign Y`
  invariant, the flow odd under `z -> -z`) bears on the oddness premise for the singlet; not yet written as its own
  claim.

## C8 -- Replacing the trajectories with independent random signs gives cost ln 16; the dynamics' extremal set is about eleven times larger in Born measure

- Status: derived (2026-11-27): `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, section 5 and A16 -- independent signs give each outcome pattern probability `1/16`, so `-ln q = ln 16`, arithmetic
- Rests on: none (control)
- Evidence: paper, paragraph "What the dynamics contributes"; measured `2.763742` against `ln 16 = 2.772589`
- Statement accepted: not yet

## C9 -- A finite-duration linear magnet potential leaves the outcome map identical, cell for cell, to the impulse model

- Status: computed: `pass` (2026-12-02)
- Rests on: the Stern-Gerlach model with `Drive::ConstantForce` (`compute/crates/bohm-chsh/src/lib.rs`)
- Evidence: `compute/crates/bohm-chsh/tests/finite_magnet_outcome_map_cell_for_cell.rs`,
  `runs/2026-12-02-finite-magnet-outcome-map-cell-for-cell-full.log`: 0 of 4 x 160,000 cells differ on either wing at
  each of `t_sg = 0.2, 1, 2`; null (impulse rebuilt) 0. `tests/finite_magnet.rs` checks `|S|`, `min w` and the cost, not
  the cells (`review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, A18, section 7).
- Proposed statement (2026-12-02): "In the Stern-Gerlach model at CHSH's settings (singlet, sigma = 1, read-out at
  t = 2), replacing the impulse k = 10 by a constant force F = 10/t_sg acting for t_sg = 0.2, 1 or 2 leaves the outcome
  of every cell of the 400^2 grid on [-5, 5]^2 unchanged, on both wings at all four setting pairs."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "In the Stern-Gerlach model at CHSH's settings (singlet, sigma = 1, read-out at t = 2), replacing the impulse k = 10 by a constant force F = 10/t_sg acting for t_sg = 0.2, 1 or 2 leaves the outcome of every cell of the 400^2 grid on [-5, 5]^2 unchanged, on both wings at all four setting pairs."

## Paper `cost-across-dimension` (`papers/cost-across-dimension/paper.tex`, dated 8 Sep 2026)

## C10 -- The CGLMP model's trajectories reproduce CGLMP's quantum values at d = 2, 3, 4

- Status: computed: `pass` (2026-11-27)
- Rests on: orthogonality of outcome states (no cross terms)
- Evidence: `compute/crates/cglmp-guidance/tests/cost_of_the_algebraic_maximum_across_dimension.rs`, (K) and (Q):
  Eq. 15 gives the published values to `1.3e-15`; Born-sampled trajectories (150,000 per d) give `2.8324`, `2.8768`,
  `2.9008` against `2.8284`, `2.8729`, `2.8962`, within `0.74`, `0.83`, `1.03` SE. Runs: `runs/2026-11-27.log` and
  `runs/2026-11-27-cost-of-the-algebraic-maximum-across-dimension-full.log`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "In the CGLMP guidance model at d = 2, 3, 4 (CGLMP settings, sigma = 1, K = 10, t_end = 2), the Born average of I_d over the trajectories reproduces CGLMP's quantum values 2.8284, 2.8729, 2.8962 within the sampling error of 150,000 configurations (within 1.03 standard errors)."

## C11 -- For any sigma attaining I_d = 4, KL(sigma || p) = KL(sigma || p_E) - ln q

- Status: derived (2026-11-27): the chain rule for relative entropy, as in C3: for `sigma` supported on `E`, `KL(sigma || p) = KL(sigma || p_E) - ln p(E)`, `p(E) = q`
- Rests on: `|I_d| <= 4` pointwise, so attaining 4 forces support on the extremal set E
- Evidence: paper Eq. (1)
- Statement accepted: not yet

## C12 -- The cost of the algebraic maximum I_d = 4 in the CGLMP guidance model is 0.346 +/- 0.002, 0.429 +/- 0.002 and 0.466 +/- 0.002 nats at d = 2, 3, 4 (no-signalling term 0, 0.009, 0.029): it rises with dimension. Restated 2026-11-27; supersedes the September grid values 0.3515, 0.4319, 0.4732

- Status: computed: `pass` (2026-11-27)
- Rests on: C10, C11, C13
- Evidence: `compute/crates/cglmp-guidance/tests/cost_of_the_algebraic_maximum_across_dimension.rs`, Born sampling,
  150,000 configurations per d: `0.345738 +/- 0.00166`, `0.429068 +/- 0.00187`, `0.465819 +/- 0.00191`; second term
  `0.00000`, `0.00919`, `0.02868`. At d = 2 the value is `8.4e-4` from the exact `(ln 2)/2`. The earlier grid values
  were biased high by `3e-3` to `7e-3`. Runs: `runs/2026-11-27.log`,
  `runs/2026-11-27-cost-of-the-algebraic-maximum-across-dimension-full.log`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "In the CGLMP guidance model with outcome labels placed in order of position (sigma = 1, K = 10, t_end = 2, CGLMP settings, maximal entanglement), the minimum relative entropy at which I_d = 4 is attained with no signalling is 0.346 +/- 0.002, 0.429 +/- 0.002 and 0.466 +/- 0.002 nats at d = 2, 3, 4."
- Notes: "in order of position" is part of the statement, and it matters at d = 4 (C36): over the four orbits of
  placements the d = 4 cost is `0.4688` (this order), `0.4351`, `0.4853`, `0.4359` nats. The rise from d = 3 to d = 4
  is established at this order; at two of the four orbits it is about 2 SE and not established. At d = 2 and d = 3 the
  cost does not depend on the placement. (A9 closed 2026-12-02,
  `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, section 7.)

## C13 -- Above d = 2 the extremal class is not forced to be occupied by the polytope argument, yet it carries Born measure 0.657 +/- 0.001 (d = 3) and 0.646 +/- 0.001 (d = 4). Restated 2026-11-27; supersedes the September grid values 0.654885, 0.641081

- Status: computed: `pass` (2026-11-27)
- Rests on: C10
- Evidence: as C12: `q = 0.657127`, `0.645880`, standard errors `0.0012`; the grid values were `2.2e-3` and `4.8e-3`
  low.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "In the CGLMP guidance model with outcome labels placed in order of position, the extremal class I_d = 4 carries Born measure 0.657 +/- 0.001 at d = 3 and 0.646 +/- 0.001 at d = 4, although at those dimensions the polytope argument does not force any measure into it."

## C14 -- The polytope floor -ln[(<I_d> + 4)/8] falls from 0.158347 to 0.148465 across d = 2..4 while the cost rises

- Status: derived (2026-11-27): the floor `-ln[(<I_d> + 4)/8]` from CGLMP's closed-form `<I_d>`, recomputed by `papers/cost-across-dimension/fig1.py` on 2026-11-27: `0.158347, 0.151850, 0.148465` at `d = 2, 3, 4`; the cost's rise is C12
- Rests on: C12, CGLMP quantum values
- Evidence: paper, same paragraph; Fig. 1(b)
- Statement accepted: not yet

## C15 -- The extremal-class measure q is independent of impulse K, duration t_end and packet width sigma. Restated 2026-12-02: exactly in sigma; in t_end once the packets separate; in K for K sigma >= 5, not at K sigma = 3

- Status: derived (sigma, 2026-12-02) and computed: `pass` as restated (2026-12-02)
- Rests on: `hbar = m = 1` scaling of the free flow (`z -> s z`, `t -> s^2 t`, `K -> K/s`, `sigma -> s sigma`)
- Evidence: `compute/crates/cglmp-guidance/tests/extremal_measure_and_the_separator.rs` (derivation in the docstring),
  `runs/2026-12-02-extremal-measure-and-the-separator-full.log`, d = 3, M = 40,000. sigma: 0 of 40,000 outcome tables
  differ between `(1, 10, 2)` and `(2, 5, 8)` on scaled configurations. t_end 2 against 4: 0 differ. K = 5, 10, 20,
  40 (`K t_end = 20`): 1 configuration changes. K = 3: `q` lower by `0.0066 +/- 0.0004`. The paper's earlier
  sentence (`q = 0.654961205` unchanged on a `150^2` grid under fourfold changes) rested on a run not in this study,
  with its K values unrecorded, and was removed from the paper on 2026-12-02.
- Proposed statement (2026-12-02): "In the CGLMP guidance model at d = 3 (CGLMP settings, maximal entanglement), the
  Born measure q of the extremal class does not depend on the packet width sigma once K and t_end are scaled with it
  (exact, by the scaling of the free flow); does not change between read-out times t_end = 2 and 4 at K = 10 (0 of
  40,000 configurations); and changes in 1 of 40,000 configurations across K = 5, 10, 20, 40 sigma^-1 at K t_end = 20.
  At K = 3 sigma^-1, where the packets never separate by more than six widths, q is lower by 0.0066 +/- 0.0004."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "In the CGLMP guidance model at d = 3 (CGLMP settings, maximal entanglement), the Born measure q of the extremal class does not depend on the packet width sigma once K and t_end are scaled with it (exact, by the scaling of the free flow); does not change between read-out times t_end = 2 and 4 at K = 10 (0 of 40,000 configurations); and changes in 1 of 40,000 configurations across K = 5, 10, 20, 40 sigma^-1 at K t_end = 20. At K = 3 sigma^-1, where the packets never separate by more than six widths, q is lower by 0.0066 +/- 0.0004."
- Notes: the separator's scale only; which packet the apparatus sends each outcome to is C36. Why q is independent of
  K above `K sigma = 5` is not derived: the expected `(K sigma)^-2` correction is not seen.

## C16 -- The cost's minimum over the symmetric Schmidt family is displaced from maximal entanglement at d = 3 (gamma ~ 0.89), and the displacement shrinks by a factor 4.05 at d = 4

- Status: computed: `pass` at d = 3 (2026-12-02, an independent implementation); the d = 4 factor stated
- Rests on: C11; the symmetric Schmidt family `(1, gamma, 1)`, `(1, gamma, gamma, 1)` at CGLMP's settings
- Evidence: paper, paragraph "The cost does not track the violation" (grid, `bohm-cglmp/tests/figure_data.rs`).
  Independent check: `compute/crates/cglmp-guidance/tests/cost_minimum_and_influence_over_the_schmidt_family.rs`,
  `runs/2026-12-02-cost-minimum-and-influence-over-the-schmidt-family-full.log`, M = 120,000: cost `0.4661, 0.4222,
  0.4302, 0.4566` at `gamma = 0.79, 0.89, 1.00, 1.15`; `cost(1.00) - cost(0.89) = +0.0080 +/- 0.0005`.
- Proposed statement (2026-12-02): "In the CGLMP guidance model at d = 3 with outcome labels in order of position, over
  the Schmidt states (1, gamma, 1) at CGLMP's settings, the relative-entropy cost of I_3 = 4 is lower at gamma = 0.89
  than at maximal entanglement by 0.0080 +/- 0.0005 nats, and lower than at gamma = 0.79 and 1.15: its minimum is
  displaced from maximal entanglement. At d = 4 the displacement is smaller by a factor of 4.05 on the paper's grid
  computation; that factor has not been recomputed independently."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "In the CGLMP guidance model at d = 3 with outcome labels in order of position, over the Schmidt states (1, gamma, 1) at CGLMP's settings, the relative-entropy cost of I_3 = 4 is lower at gamma = 0.89 than at maximal entanglement by 0.0080 +/- 0.0005 nats, and lower than at gamma = 0.79 and 1.15: its minimum is displaced from maximal entanglement. At d = 4 the displacement is smaller by a factor of 4.05 on the paper's grid computation; that factor has not been recomputed independently."

## C17 -- Over the same family the influence <|dv_1/dz_2|> is strictly monotone while the cost has an interior extremum, so the cost is not a function of the influence

- Status: computed: `pass` (2026-12-02, an independent implementation)
- Rests on: C16
- Evidence: paper, paragraph "What is priced is atypicality"; Fig. 2(b). Independent check: as C16: the influence at
  `t = 0.02`, setting pair (1,1), rises from `0.8256` to `0.9494` (d = 3, gamma 0.60 to 1.15) and from `1.5541` to
  `1.7667` (d = 4, gamma 0.65 to 1.06); smallest step `7.6e-3` against a quadrature difference `4e-6`.
- Proposed statement (2026-12-02): "Over the same families, the Born-weighted influence <|dv_1/dz_2|> at t = 0.02 and
  setting pair (1, 1) is strictly increasing in gamma at the seven values computed at each of d = 3 and d = 4, while at
  d = 3 the cost has an interior minimum (C16); so the cost is not a function of the influence."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "Over the same families, the Born-weighted influence <|dv_1/dz_2|> at t = 0.02 and setting pair (1, 1) is strictly increasing in gamma at the seven values computed at each of d = 3 and d = 4, while at d = 3 the cost has an interior minimum (C16); so the cost is not a function of the influence."
- Notes: the influence measure is Mousavi, arXiv:2509.13856, Eqs. (21)-(22) (2025), uncited in the paper.

## Paper `guidance-order-structure` (`papers/guidance-order-structure/paper.tex`, dated 7 Sep 2026)

## C18 -- In the Stern-Gerlach model all branch cross terms vanish, and v_j is a weighted average of four setting-independent branch velocities with weights |c_s1s2|^2 G_s1s2

- Status: derived (2026-11-27): `compute/crates/stern-gerlach-guidance/src/lib.rs`, the model's docstring -- orthogonal spin factors remove every branch cross term, so the guidance velocity is the weighted average of the branch velocities
- Rests on: orthonormal spin factors; the gradient does not act on spin
- Evidence: paper Eq. (2)
- Statement accepted: not yet

## C19 -- v_j is a Moebius function of tau = tan^2(theta/2), equivalently of c = -cos theta

- Status: proved (Lean) and computed: `pass`
- Rests on: C18; the squared amplitudes take two values, linear in c
- Evidence: `compute/lean/Study/GuidanceAlgebra.lean`, `velocity₁_mobius`, `velocity₁_affine_ratio_in_c` (`lake build`,
  `runs/2026-11-27.log`, standard axioms). Numerics, new code: `stern-gerlach-guidance/tests/
  mobius_dependence_in_the_overlap.rs`, 1924 determined points, three-point prediction error `6.2e-12` against the
  null's `196`. An earlier design, `tests/mobius_metzler_decoupling.rs` (M), is `fail` on its sample count
  (72 determined points < 100; criterion corrected once, then failed again): a result about the sampled region, kept
  on the record.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "For the singlet in the Stern-Gerlach model, each component of the guidance velocity is a Möbius function of tau = tan^2(theta/2), and a ratio of two functions affine in c = -cos theta, at every configuration and time; the coefficients do not depend on the settings."
- Notes: also immediate from the two-spin Ising form (C24's evidence): the weights `(1 + c s1 s2)/4` are affine in c.

## C20 -- dv_1/dtau carries the sign of z_2, and dv_2/dtau the sign of z_1, everywhere for t > 0

- Status: proved (Lean, the identity)
- Rests on: C19; `A_1 D - B_1 C = f_+ f_- (P_+ - P_-)(g_+^2 - g_-^2)`
- Evidence: `GuidanceAlgebra.lean`, `drive_numerator`. The sign of each factor is from the paper (`P_+ - P_- > 0`,
  `g_+^2 - g_-^2` has the sign of `z_2`); not formalised.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "The numerator of dv_1/dtau equals f_+ f_- (P_+ - P_-)(g_+^2 - g_-^2), so dv_1/dtau carries the sign of z_2 (and dv_2/dtau that of z_1), given P_+ > P_- and positive Gaussians."

## C21 -- Both off-diagonal Jacobian entries carry the sign of -cos theta everywhere on the plane (the Jacobian is Metzler up to one coordinate reversal; the flow is monotone)

- Status: proved (Lean) and computed: `pass`
- Rests on: C18
- Evidence: `GuidanceAlgebra.lean`, `offdiagonal_numerator`, `amplitude_difference`, `offdiagonal_sign`
  (`dv1/dz2 = -cos theta / 4 * (positive)` given positive Gaussians, `k, t, d > 0`, `P_+ > P_-`). Numerics, new code:
  `tests/mobius_metzler_decoupling.rs` (S): 54,340 eligible central-difference signs at 15 angles and 4 times, 0
  disagreeing; at `theta = pi/2` both entries `<= 1.4e-10` (finite-difference noise).
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "At every configuration and every t > 0, the off-diagonal Jacobian entry dv_1/dz_2 equals -cos theta / 4 times a strictly positive quantity, so it is negative for cos theta > 0, positive for cos theta < 0 and zero at theta = pi/2; dv_2/dz_1 likewise."
- Notes: the Lean statement takes `dv1/dz2 = (P_+ - P_-)(X'Y - XY')/(X+Y)^2` and the Gaussian derivative forms as
  given; the differentiation itself is not formalised. Also immediate from the Ising form: `dv_1/dz_2` is
  proportional to `Cov(s_1, s_2)`, whose sign is the sign of `J`.

## C22 -- At theta = pi/2 the flow decouples exactly: v_1 depends on z_1 and t alone

- Status: proved (Lean) and computed: `pass`
- Rests on: C18 (all four weights equal)
- Evidence: `GuidanceAlgebra.lean`, `decoupling`, `amplitudes_equal_at_right_angle`. Numerics: `tests/
  mobius_metzler_decoupling.rs` (D): spread of `v_1` over `z_2` `5.7e-14` at `pi/2`, against `0.997` at `pi/2 + 0.05`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "At theta = pi/2, where the four squared amplitudes are equal, particle 1's guidance velocity is (f_+ P_+ + f_- P_-)/(f_+ + f_-), independent of particle 2's coordinate, and symmetrically for particle 2."

## C23 -- On an axis the crossing direction is sign(c) times the sign of the other coordinate, so one pair of quadrants is invariant

- Status: derived (2026-11-27): `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, A15
- Rests on: C18
- Evidence: paper Eq. (9)
- Statement accepted: not yet

## C24 -- At every initial configuration off the two diagonals z_1 = +/- z_2, the outcome product p is nondecreasing in c = -cos theta: -1, then +1, with at most one switch (single crossing)

- Status: derived (2026-11-27), and computed: `pass`
- Rests on: C18; the Kamke-Müller comparison theorem (Hirsch and Smith 2005, Section 3.1, Theorem 3.2 and condition
  (3.3), pp. 47-49 of the preprint)
- Evidence: `compute/crates/stern-gerlach-guidance/tests/single_crossing_in_the_coupling.rs`. Derivation in its
  docstring. (1) The branch weights are the Boltzmann weights of two Ising spins, coupling `J = artanh(-cos theta)`,
  fields `h_j = k t z_j / D`. (2) In `X = z_1 + z_2`, `Y = z_1 - z_2` each velocity carries its own variable's sign,
  so the diagonals are invariant and `p = sign(|X_T| - |Y_T|)`. (3) `(|X|, -|Y|, J)` satisfies the Kamke-Müller
  condition, so `|X_T| - |Y_T|` is nondecreasing in `J`. Census with new code (new velocity, RK4, outcome rule):
  80^2 grid, 49 angles, `sigma = 1`, `k = 10`, `T = 2`. Zero resolved decreases and at most one crossing at every
  configuration. The null (coupling made non-monotone in `c`) gives double crossings at Born measure `0.906`.
  Run: `runs/2026-11-27.log`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "In the Stern-Gerlach model with equal impulses on the two wings, at every initial configuration off the two diagonals z_1 = +/- z_2, the product of the two outcomes is nondecreasing in c = -cos theta: -1, then +1, switching at most once. The proof uses the two-spin Ising form of the branch weights and the Kamke-Müller comparison theorem (Hirsch and Smith, Theorem 3.2)."
- Notes: the paper's Eq. (8) equivalence (nesting iff single crossing) was checked line by line and holds, using
  `p = -1` at `theta = 0`. The paper's quadrant-invariance mechanism (Eq. 9) is true at each fixed `c`, but it does
  not by itself give single crossing, which compares different `c`. The earlier `1.58e-3` two-threshold measure is
  not reproduced: zero off the diagonals, which is consistent with the earlier reading that it was a boundary
  artefact. Scope: singlet, impulse magnet, free Gaussian branches; nothing depends on `k`, `sigma`, `T`. The
  diagonals carry Born measure zero. The census included 160 diagonal grid cells, where the step-halving error is
  large; the off-diagonal reading is in the test's post-run note.

## C25 -- The four-branch density is parity-even exactly when |c_++|^2 = |c_--|^2 and |c_+-|^2 = |c_-+|^2; for cos e |+-> - sin e |-+> with settings a, b in a plane this holds at every setting pair at e = pi/4, and away from it only when a, b are in {pi/2, 3pi/2} (both magnets along the axis perpendicular to the quantisation axis), where the quantum CHSH value is at most 2 sin 2e <= 2

- Status: derived (2026-11-27)
- Rests on: C18
- Evidence: expansion of `amplitudes_partial` (`compute/crates/bohm-chsh/src/lib.rs`): `c_++ - c_-- ∝ (cos e - sin e)
  sin((a+b)/2)`, `c_++ + c_-- ∝ (cos e + sin e) sin((b-a)/2)`, `c_+- + c_-+ ∝ (cos e - sin e) cos((a+b)/2)`,
  `c_+- - c_-+ ∝ (cos e + sin e) cos((a-b)/2)`. Both balances need a factor of each pair to vanish; off `e = pi/4` only
  `a = b, a + b = pi` or `a + b = 0, a - b = pi` (mod 2 pi) do, giving `a, b` in `{pi/2, 3pi/2}`. Checked by
  `compute/crates/bohm-chsh/tests/parity_needs_maximal_entanglement.rs` (rewritten 2026-11-27).
- Statement accepted: not yet
- Notes: corrected 2026-11-27. An earlier statement gave the condition as "e = pi/4, or sin((a+b)/2) = 0, or a = b", which is the condition for the
  first balance only, and a later entry inferred the no-signalling term "positive off it, again for any family". The
  term is zero wherever parity holds, including the x-axis arrangements. Whether those arrangements admit `|S| = 4` in
  non-equilibrium is not examined; the third step's saved outcome tables (`data/derived/settings-grid-outcomes-*.bin`,
  directions 90 and 270 degrees) would answer it without new trajectories.

## C26 -- In the CGLMP model dv_1/dz_2 = dv_2/dz_1 = (1 - a t) t / D * Cov_pi(p_k, p_l), with positive prefactor; the flow is curl-free

- Status: derived (2026-11-27): `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, A12
- Rests on: Gaussian branches with common spreading; orthogonal outcome states
- Evidence: paper Eq. (1); agreement with central differences `2.6e-8` relative
- Statement accepted: not yet

## C27 -- If the squared-amplitude matrix w is totally positive of order two, the coupling is non-negative everywhere and the flow is monotone

- Status: derived (2026-12-02): `papers/flow-structure-above-two/paper.tex`, Eq. (2). Over two independent copies of
  the branch index, `Cov_pi(p_k, p_l) = sum_{k<k', l<l'} (p_k' - p_k)(p_l' - p_l)(pi_kl pi_k'l' - pi_kl' pi_k'l)`;
  `pi_kl` is `w_kl` times a factor of `k` times a factor of `l`, so each minor of `pi` is a positive multiple of the
  same minor of `w`; with `p_k` increasing and C26's positive prefactor, TP2 of `w` makes the coupling non-negative.
  Checked by hand 2026-12-02 (the four ordered pairs over each row pair and column pair).
- Rests on: C26
- Evidence: paper, paragraph "Total positivity of the amplitude matrix is sufficient". Dümbgen et al., ESAIM 2023,
  Thm 13 and Rem 4, reach the same conclusion through stochastic orders; the paper cites them as a second route.
  Before 2026-12-02 the claim cited Karlin and Rinott 1980, which nobody here had read; the derivation replaced it.
- Proposed statement (2026-12-02): "In the CGLMP guidance model with any positive squared-amplitude matrix w, if every
  2x2 minor of w is non-negative (w totally positive of order two), then dv_1/dz_2 = dv_2/dz_1 >= 0 at every
  configuration and every time t > 0, so the Jacobian is Metzler and the flow is monotone."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "In the CGLMP guidance model with any positive squared-amplitude matrix w, if every 2x2 minor of w is non-negative (w totally positive of order two), then dv_1/dz_2 = dv_2/dz_1 >= 0 at every configuration and every time t > 0, so the Jacobian is Metzler and the flow is monotone."

## C28 -- At d = 2 the single minor's sign predicts the coupling's sign at every setting phase, crossing zero at phi = 1/2

- Status: stated
- Rests on: C26, C27
- Evidence: paper, paragraph "At two outcomes the criterion is a single minor"; 241 phases
- Statement accepted: not yet

## C29 -- A circulant w with unequal entries is never TP2 at d >= 3

- Status: derived (2026-11-27): `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, A10 and A11 -- no ordering of rows and columns makes CGLMP's matrix TP2, stronger than the paper's natural-order argument, and the argument for every `d >= 3` written there
- Rests on: the product of three subtracted terms equals the product of three leading terms (d = 3); "the same
  argument applies at every d >= 3"
- Evidence: paper, paragraph "Above two outcomes this measurement cannot meet the criterion"
- Statement accepted: not yet
- Notes: the general-d step is asserted, not written out. A candidate for Lean.

## C30 -- For CGLMP amplitudes at d = 3 and d = 4 the coupling takes both signs, so the flow is not monotone

- Status: computed: `pass` (2026-12-02, an independent implementation)
- Rests on: C26
- Evidence: paper, paragraph "The coupling is measured taking both signs"; `+3.2011` / `-0.5211` at d = 3.
  Independent check by central differences of a separate code:
  `compute/crates/cglmp-guidance/tests/coupling_sign_circulant_and_totally_positive_kernel.rs`, `runs/2026-12-02.log`:
  the witnesses reproduced to four digits; d = 4 `+3.9986` / `-2.2244`, against floors below `1e-6`.
  Across the apparatus scale, `(K, sigma) = (1, 1), (100, 1), (10, 0.25), (10, 4)`, compared at `K t / sigma = 0.2`
  and `1`: both signs at every corner, d = 3 and 4 (same test, `coupling_sign_across_the_apparatus_scale`). Before the
  branches separate (`K t / sigma <= 0.25`, at the two corners tried) the coupling has one sign.
- Proposed statement (2026-12-02): "In the CGLMP guidance model (sigma = 1, K = 10) at setting phase 1/4, the coupling
  dv_1/dz_2 takes both signs at d = 3 (+3.2011 at (-0.100, 0.100), -0.5211 at (2.369, -2.369), t = 0.10) and at d = 4
  (+3.998, -2.224), so no reversal of one coordinate makes the Jacobian Metzler and the flow is not monotone."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "In the CGLMP guidance model (sigma = 1, K = 10) at setting phase 1/4, the coupling dv_1/dz_2 takes both signs at d = 3 (+3.2011 at (-0.100, 0.100), -0.5211 at (2.369, -2.369), t = 0.10) and at d = 4 (+3.998, -2.224), so no reversal of one coordinate makes the Jacobian Metzler and the flow is not monotone."

## C31 -- At d = 3 the totally positive kernel exp[-(k-l)^2/2] gives a coupling of one sign, locating the obstruction in the circulant structure

- Status: derived (2026-12-02) and computed: `pass` (2026-12-02)
- Rests on: C26, C27
- Evidence: derivation: each minor of `exp[-(k-l)^2/2]` with `k < k'`, `l < l'` is positive because
  `(k-l')^2 + (k'-l)^2 - (k-l)^2 - (k'-l')^2 = 2(k'-k)(l'-l) > 0`, so the kernel is TP2 and C27 applies. Measured: paper,
  paragraph "A control locates the obstruction" (`+0.0058` to `+1.9166`); independent check as C30: `+0.0056` to
  `+1.9168`.
- Proposed statement (2026-12-02): "At d = 3 the kernel w_kl = exp[-(k-l)^2/2] is totally positive of order two, so by
  C27 the coupling it gives is non-negative everywhere; computed, it runs from +0.006 to +1.917. Three branches with a
  totally positive kernel give a monotone flow; CGLMP's circulant (C29, C30) does not."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "At d = 3 the kernel w_kl = exp[-(k-l)^2/2] is totally positive of order two, so by C27 the coupling it gives is non-negative everywhere; computed, it runs from +0.006 to +1.917. Three branches with a totally positive kernel give a monotone flow; CGLMP's circulant (C29, C30) does not."

## The no-signalling cost away from maximal entanglement (entered 2026-11-27)

## C32 -- Away from maximal entanglement, staying non-signalling at |S| = 4 has a positive relative-entropy cost for spin measurements in a plane, and none for CGLMP's Fourier-basis measurements at d = 2

- Status: computed: `pass` (2026-11-27)
- Rests on: C11 (the decomposition), C7 and C25 (parity at the singlet), the models of `pr-box-cost` and
  `cost-across-dimension`
- Evidence: `compute/crates/stern-gerlach-guidance/tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs`
  (`runs/2026-11-27-no-signalling-cost-for-spin-measurements-full.log`): for `cos a |+z,-z> - sin a |-z,+z>` at the
  settings `0, pi/2` and `pi/4, -pi/4`, the no-signalling term `T2` is `0.028, 0.076, 0.140, 0.239, 0.424, 1.007` nats
  at `a = 0.7, 0.6, 0.5, 0.4, 0.3, 0.2`, against a floor of `1.5e-5` at the singlet; 6 to 36 per cent of the total cost.
  `compute/crates/cglmp-guidance/tests/no_signalling_cost_away_from_maximal_entanglement.rs`
  (`runs/2026-11-27-no-signalling-cost-away-from-maximal-entanglement-full.log`): in CGLMP's family `P(k, l)` depends
  only on `k - l`, so every d = 2 Schmidt state is parity-even and `T2 = 0` exactly (measured `<= 2e-5`); at d = 3,
  `T2 = 7.7e-3` to `0.108` nats for `gamma = 1` to `0.4`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "For the state cos a |+z,-z> - sin a |-z,+z> with spin measured along directions in the x-z plane, at the settings that maximise CHSH for the singlet (0, pi/2; pi/4, -pi/4), restoring no-signalling at |S| = 4 costs 0.028, 0.076, 0.140, 0.239, 0.424 and 1.007 nats at a = 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, and nothing at the singlet; for CGLMP's Fourier-basis measurements at d = 2 it costs nothing at any entanglement. Whether settings optimised for each state remove or shrink the cost is open."
- Notes: Born sampling, `M = 80000` (d = 2), `40000` (d = 3). The optimisation over settings is C34 and C35. The prediction of the first test's (P) was void (recorded in that file).

## C33 -- At settings refined from a 15-degree grid, optimising the settings for each state lowers the total cost of |S| = 4 and shrinks the no-signalling term, but at the cost-minimising settings the term stays: 0.0435, 0.138, 0.459 nats at a = 0.6, 0.4, 0.2, at total costs 0.560, 1.165, 2.335 nats (values from a fresh sample). Over the grid, arrangements with the no-signalling term near the estimator's floor appear at a = 0.6 and 0.4 only with extremal classes of Born measure about 0.09, and none at a = 0.2

- Status: computed: `pass` (2026-11-27)
- Rests on: C32's model and estimator; a 15-degree grid of settings, refined by local search (C34)
- Evidence: grid search `compute/crates/stern-gerlach-guidance/tests/settings_minimising_the_no_signalling_cost.rs`
  (`runs/2026-11-27-settings-minimising-the-no-signalling-cost-full.log`); refinement and fresh-sample read-out
  `tests/settings_minimising_the_no_signalling_cost_off_the_grid.rs`
  (`runs/2026-11-27-settings-minimising-the-no-signalling-cost-off-the-grid-full.log`), `M = 10000`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "For cos a |+z,-z> - sin a |-z,+z> with spin measured in the x-z plane, at settings refined from a 15-degree grid to minimise the total relative-entropy cost of |S| = 4, that cost is 0.560, 1.165 and 2.335 nats at a = 0.6, 0.4, 0.2, and the no-signalling term in it is 0.0435, 0.138 and 0.459 nats (read out on a sample independent of the one the settings were chosen on). Over the grid, arrangements with the no-signalling term near the estimator's floor appear at a = 0.6 and 0.4 only with extremal classes of Born measure about 0.09, and none at a = 0.2; whether such arrangements survive a fresh sample is open."
- Notes: **Superseded numbers, kept.** The statement accepted earlier on 2026-11-27 gave the grid's in-sample minima:
  total costs `0.550, 1.137, 2.273`, no-signalling terms `0.040, 0.105, 0.422`. They were the best of about 300,000
  arrangements on one sample, so selection biased them low, by 3 to 4 SE (the winner's curse). They are replaced by the
  fresh-sample values at the refined settings. The "near the floor" arrangements, and the floor `F = 2.9e-3` itself
  (a maximum over arrangements), are also in-sample extremes and are not yet read out on a fresh sample.
  A grid minimum refined locally is a local minimum; that no other basin is lower rests on the grid's coverage.

**Note added to C33, 2026-11-27.** Its numbers are in-sample minima over about 300,000 arrangements and carry selection
bias, low by 3 to 4 SE. Out-of-sample values at the same arrangements: total costs `0.579, 1.179, 2.335` nats,
no-signalling terms `0.057, 0.123, 0.458` nats (`tests/settings_minimising_the_no_signalling_cost_off_the_grid.rs`).
The qualitative statement is unchanged; C34 gives the values off the grid. (Superseded the same day: C33 now carries
the fresh-sample values directly.)

## C34 -- Off the grid, at settings minimising the total cost (found by a local search and read out on a fresh sample), staying non-signalling at |S| = 4 still costs 0.043, 0.138 and 0.459 nats at a = 0.6, 0.4, 0.2, at total costs 0.560, 1.165 and 2.335 nats; at the singlet the search reaches the closed-form minimum ln(3 sqrt 3/4)

- Status: computed: `pass` (2026-11-27)
- Rests on: C32, C33; C6 (the singlet's continuum minimum)
- Evidence: `compute/crates/stern-gerlach-guidance/tests/settings_minimising_the_no_signalling_cost_off_the_grid.rs`,
  `runs/2026-11-27-settings-minimising-the-no-signalling-cost-off-the-grid-full.log`. Nelder-Mead from the grid minima,
  60 evaluations at most. Fresh independent sample, `M = 10000`: singlet `0.2636 +/- 0.0055` against `0.26162`;
  `T2 = 0.0435`, `0.1379`, `0.4589`, each above `10 F = 0.029`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "For cos a |+z,-z> - sin a |-z,+z> with spin measured in the x-z plane, at settings found by a local search (Nelder-Mead) from the grid minimum to minimise the total relative-entropy cost of |S| = 4, read out on an independent sample of 10000 configurations, the no-signalling term is 0.0435, 0.138 and 0.459 nats at a = 0.6, 0.4, 0.2, at total costs 0.560, 1.165 and 2.335 nats, and at the singlet the same search reaches the closed-form minimum ln(3 sqrt 3/4) = 0.2616 (read out 0.2636 +/- 0.0055)."
- Notes: a local search finds a local minimum; that no other basin is lower is supported only by the grid's
  coverage at 15 degrees. The fresh-sample standard errors are `0.008`, `0.013`, `0.024` on the cost; the half-split
  spreads of `T2` are `0.005`, `0.027`, `0.012`.

## C35 -- At d = 3, the CGLMP offsets do not minimise the cost of I_3 = 4: offsets refined at each state lower it by 0.08 to 0.14 nats, trading quantum violation for a larger extremal class; the no-signalling term is present at CGLMP's offsets at every state (0.013 to 0.225 nats) and is of similar size at the refined offsets

- Status: computed: `pass` (2026-11-27)
- Rests on: C10, C11; the CGLMP guidance model with the three offsets free
- Evidence: `compute/crates/cglmp-guidance/tests/no_signalling_cost_at_dimension_three_off_the_family.rs`,
  `runs/2026-11-27-no-signalling-cost-at-dimension-three-off-the-family-full.log`. Search sample and fresh read-out,
  `M = 6000` each; states `(1,1,1)`, `(1,0.792,1)`, `(1,0.7,0.4)`, `(1,0.4,0.2)`.
- Statement accepted: 2026-11-27, Claude, on the author's delegation, in these words: "In the CGLMP guidance model at d = 3, for the Schmidt states (1,1,1), (1,0.792,1), (1,0.7,0.4), (1,0.4,0.2) (normalised), offsets found by a local search (Nelder-Mead from CGLMP's, 30 evaluations), a local minimum, lower the total relative-entropy cost of I_3 = 4 below its value at CGLMP's offsets by 0.08 to 0.14 nats, read out on an independent sample of 6000 configurations, at lower quantum values of I_3. The no-signalling term is present at CGLMP's offsets at every state (0.013 to 0.225 nats); at the refined offsets it is resolved from zero at one of the four states at M = 6000."
- Notes: Nelder-Mead from CGLMP's offsets, 30 evaluations: a local minimum. At `M = 6000` the no-signalling term at
  the refined offsets is resolved from zero at one of four states only. **Bears on `cost-across-dimension`**, which says
  its cost is "its minimum over a setting family, attained at CGLMP's own settings at both d = 2 and d = 3"
  (`papers/cost-across-dimension/paper.tex`, the separator-control paragraph). Over the three free offsets this run finds
  lower costs at d = 3. At d = 2, if that family is `pr-box-cost`'s one-parameter family (the paper says it is),
  then C6 puts the minimum at 54.74 degrees, not at CGLMP's settings. To check: which family the earlier test used,
  and whether the sentence holds for it.

## Apparatus placement (entered 2026-12-02)

## C36 -- The cost of I_d = 4 does not depend on which packet the apparatus sends each outcome to at d = 3, and does at d = 4

- Status: derived (d = 3; the two symmetries at d = 4) and computed: `pass` (d = 4) (2026-12-02)
- Rests on: C10, C11; CGLMP's circulant joint probabilities (Eq. 15); the Born distribution even under `z -> -z`
- Evidence: `compute/crates/cglmp-guidance/tests/apparatus_label_placement_paired_dimension_four.rs` (derivation in
  the docstring), `runs/2026-12-02-apparatus-label-placement-paired-dimension-four-full.log` and
  `runs/2026-12-02-apparatus-label-placement-paired-dimension-four-with-T2-full.log`, M = 120,000, paired.
  - Derivation: label rotation leaves the flow unchanged and shifts every outcome on both wings, which `I_d` does not
    see. Position reversal mirrors the flow, `v(-z) = -v(z)`, and the Born distribution is even. Each therefore
    preserves the extremal class's Born measure and the no-signalling term's distribution.
  - At d = 3 these reach all six placements. At d = 4 they leave four orbits, of sizes 8, 4, 8 and 4.
  - Checks: both symmetries hold on the integrated flow, 0 of 120,000 configurations differing. Null `z = -0.72`.
  - Per orbit: `q = 0.6451, 0.6529, 0.6372, 0.6518`; paired `|z|` 4.6 to 10.5 for five of six pairs. Costs
    `0.4688, 0.4351, 0.4853, 0.4359` nats.
- Proposed statement (2026-12-02): "In the CGLMP guidance model at maximal entanglement and CGLMP's settings
  (sigma = 1, K = 10, t_end = 2), the apparatus may send outcome k to any packet position. At d = 3 the relative-entropy
  cost of I_3 = 4 is the same for all six placements: rotating the labels and reversing the positions reach every
  placement and preserve it. At d = 4 those operations leave four classes of placements. The cost differs between
  them: 0.469 nats with labels in order of position, 0.435, 0.485 and 0.436 nats at the other three (sampling error
  about 0.002 in -ln q). Between classes the Born measure of the extremal class differs by up to 0.0157 +/- 0.0015."
- Statement accepted: 2026-12-02, the author's other session, on the author's delegation (standing since 2026-11-28), after checking the statement's numbers against its logs in `runs/`, in these words: "In the CGLMP guidance model at maximal entanglement and CGLMP's settings (sigma = 1, K = 10, t_end = 2), the apparatus may send outcome k to any packet position. At d = 3 the relative-entropy cost of I_3 = 4 is the same for all six placements: rotating the labels and reversing the positions reach every placement and preserve it. At d = 4 those operations leave four classes of placements. The cost differs between them: 0.469 nats with labels in order of position, 0.435, 0.485 and 0.436 nats at the other three (sampling error about 0.002 in -ln q). Between classes the Born measure of the extremal class differs by up to 0.0157 +/- 0.0015."
- Notes: consequence for C12: the rise from d = 3 (`0.429`) to d = 4 holds at the natural order, and at two of the four
  classes it is about 2 SE, not established.

## C37 -- The cost of |S| = 4 depends on the guidance law: a law with the same quantum predictions gives ln(4 - 2 sqrt 2) = 0.158 nats at the settings maximising the quantum value, against (ln 2)/2 under the standard law

- Status: derived (2026-12-23): a quarter turn of the (z_1, z_2) plane keeps the round Born density and, at the fourth setting pair, carries {p = -1} onto the set where the other three products are +1, so the extremal class has measure (2 + sqrt 2)/4, the bound set by the marginals
- Rests on: C2, C5 and the symmetry between setting differences theta and pi - theta under the turn
- Evidence: `papers/pr-box-cost/paper.tex`, Scope; `compute/checks/other_law_turn.py`, `runs/2026-12-23-other-law-turn.log` (0.8530, 0.1590 on 60,000 samples)
- Statement accepted: not yet
