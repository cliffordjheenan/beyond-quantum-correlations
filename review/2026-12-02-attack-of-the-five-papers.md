# Attack on the five papers before release (2026-12-02)

Each paper is attacked as a release text: what it claims, against the status of its claims in `claims.md`; every
number in its abstract and in any passage changed since the referee checks, traced to a run or a derivation; and the
removed-effect and changed-condition checks behind each headline, named. The claim-level checks are the referee checks,
`review/2026-11-27-referee-check-of-the-four-earlier-papers.md` (A1-A21, with section 7 added on 2026-12-02) and
`review/2026-11-27-referee-check-of-the-no-signalling-cost-paper.md`. This pass shares the blind spots of the agent
that wrote the papers. It rests on checks, each named below, not on judgement.

## `cost-across-dimension`

**Target.** With outcome labels in order of position, the cost of `I_d = 4` rises with `d` while the polytope floor
falls (C12, C14); its minimum over the symmetric Schmidt family is displaced from maximal entanglement (C16); the
influence is monotone where the cost is not (C17). *Reason:* the extremal class is a basin structure of the flow,
which shrinks in Born measure as more branches compete.

- **Removed effect.** Product state: 0 extremal configurations of 30,000, maximum `I_3 = 2` (referee check, section 3).
- **Changed conditions.** Placement (A9) and the apparatus scale (A19), checked 2026-12-02 (section 7 there).
- **Failed, repaired in the text.**
  1. The abstract stated the rise with dimension with no placement condition. C36: at d = 4 the cost depends on the
     placement, and at two of the four classes the rise above d = 3 is about 2 SE. The abstract and the results now
     say so; the scope paragraph no longer calls placement open.
  2. The separator paragraph credited K-independence to "the flow's topology". No derivation supports that. The
     paragraph also rested on a grid run not in this study, with its K values unrecorded, which the new K σ = 3 result
     may contradict. Replaced by:
     - the exact scaling in σ;
     - the logged measurements in K and `t_end`;
     - the K σ = 3 failure;
     - the statement that the K-independence is not derived.
  3. Fig. 2's turnover depth, `1.06e-2` nats, is a grid value: the grid biases costs (A8). Born sampling gives
     `0.0080 +/- 0.0005`. Both are now stated.
- **Survived.** C16 at d = 3 and C17, in an independent implementation (A20). The d = 2 value agrees with `(ln 2)/2`
  to `8.4e-4` (C12).
- **Untested.** C16's d = 4 factor of 4.05: too shallow a minimum to sample; the paper's grid computation stands
  alone for it.
- **Label:** `pass` after the repairs, on the statements as now written.

## `pr-box-cost`

**Target.** The cost of `|S| = 4` with marginals at 1/2 is `-ln q`: `(ln 2)/2` at the quantum-optimal settings, and
`ln(3 sqrt 3/4)` at its minimum over settings. *Reason:* `w` is an integer field, the level sets are nested, and the
flow is odd under reflection.

- **Removed effect.**
  - Independent signs give `ln 16` (C8).
  - Reversing `J` in the Ising identity, and unequal `(++)`, `(--)` weights for the oddness, both fire (referee
    check, section 3).
- **Changed conditions.**
  - Read-out time (A7) and unequal magnets (A3, measured only, as the paper says).
  - Finite magnet (A18, 2026-12-02): 0 cells differ. The sentence now points to that check.
- **Construction.** Abstract arithmetic: `ln(3 sqrt 3/4) = 0.261624`; `14 sqrt 3/9 = 2.694301` (A16).
- **Failed:** none. **Untested:** none new.
- **Label:** `pass`.

## `guidance-order-structure`

**Target.** The settings enter the flow Möbius-linearly through `tau`; the off-diagonal Jacobian carries the sign of
`-cos theta` (a monotone flow); the flow decouples at `pi/2`; the level sets are nested for equal magnets. *Reason:*
two amplitude classes, and branch Gaussians that factorise.

- **Removed effect.**
  - Möbius: `sin^4`/`cos^4` weights give `196` against `6.2e-12`.
  - Decoupling at `pi/2 + 0.05`: `0.997` against `5.7e-14` (referee check, section 3).
- **Changed conditions.** Unequal magnets: the proof's mechanism is lost as predicted, and single crossing holds by
  measurement (A3). The paper confines the derivation to equal magnets.
- **Construction.** Lean `GuidanceAlgebra.lean`. The paper now names the Lean and Mathlib versions.
- **Failed, repaired (found later on 2026-12-02, while the notices were drafted).** The introduction said it gave a
  criterion "for the same system" as the two-qubit studies of Tzemos and Contopoulos. Their systems have nodes and
  this model's density has none, as `papers/guidance-order-structure/literature.md` (section 2) says. The sentence
  now names the model and says the two approaches do not meet on a common system.
- **Label:** `pass`.

## `flow-structure-above-two`

**Target.** The coupling is a positive factor times a local covariance (C26). TP2 of `w` makes it one-signed (C27).
CGLMP's circulant is never TP2 above d = 2 (C29), and its coupling takes both signs (C30). A TP2 kernel at d = 3 keeps
one sign (C31). *Reason:* Eq. (2) writes the covariance as a positive combination of the 2x2 minors.

- **Removed effect.** Product state: the coupling is 0 to the floor (2026-12-02, and the paper's own test).
- **Changed conditions, 2026-12-02.** Independent implementation by central differences: the d = 3 witnesses are
  reproduced to four digits.
- **Failed, repaired.** The sentence "survives K from 1 to 100 and sigma from 0.25 to 4, as Eq. (1) requires" gave a
  reason that holds only for the TP2 kernel; for the circulant it is a measurement. No logged run of this study
  varied K or sigma, so one was added.
  - First version, at fixed times: one sign at `(K, sigma) = (1, 1)` and `(10, 4)`. Audited as ill-formed: at those
    scales the times fall before the branches separate, so the window fixed the answer. Corrected once, and both
    versions are kept.
  - Corrected version, at `K t / sigma = 0.2, 1`: both signs at all four corners for the circulant; one sign for the
    kernel, as C27 requires.
  - The paper now says which part is derived and which is measured, and points to the run.
- **Construction.** C27 rests on the paper's Eq. (2), checked by hand on 2026-12-02. It no longer cites an unread
  source.
- **Label:** `pass` after the repair.

## `no-signalling-cost-away-from-maximal-entanglement`

**Target.** The no-signalling term `T2` is positive away from the singlet for spin measurements in a plane. It vanishes
for CGLMP's measurement at d = 2 at every entanglement, and is present at d = 3 even at maximal entanglement.
*Reason:* the reflection parity, which C25 decides.

- **Removed effect and changed conditions.** The paper's own referee check: `pass`, with B12 (the apparatus scale for
  `T2`) untested and said so in the paper.
- **Changed conditions, 2026-12-02.** Its d = 3 results do not depend on the apparatus's placement, which is exact by
  C36's derivation. Its d = 3 runs use labels in order; at d = 3 that is no restriction.
- **Failed, repaired.** The paper pointed to commit `742ec0c` of the private history, which the public repository will
  not contain. It now points to the repository at release v1.0.
- **Label:** `pass`.

## All five

- **Repaired.**
  - Each disclosure now names the public repository at release v1.0.
  - Where Lean is used: Lean 4 v4.36.0 and Mathlib v4.36.0, commit `fc4f59e`.
  - Where a December check is cited: the model that ran it.
- The companion papers were cited as `@unpublished` with no locator. Each now points to its folder in the repository at
  v1.0.
- Five comments in the `refs.bib` files pointed into `sources/`, which is not published. They are removed.
- **Open, for the author.** Each disclosure says the author delegated the acceptance of each claim's statement to the
  assistant. The statements proposed on 2026-12-02 (C9, C15, C16, C17, C27, C30, C31, C36) go to the author's session.
  If they are accepted otherwise than by delegation, that sentence changes.

## Referee check of what changed

Every number in the passages changed on 2026-12-02 was traced to its log:

| Passage | Value | Log |
|---|---|---|
| `cost-across-dimension`, results | `0.469, 0.435, 0.485, 0.436` nats; up to 10 paired SE | `runs/2026-12-02-apparatus-label-placement-paired-dimension-four-with-T2-full.log`: `0.4688, 0.4351, 0.4853, 0.4359`; `z = 10.54` |
| same, "about two standard errors" | `0.435 - 0.429`, `0.436 - 0.429` against `sqrt(0.0022^2 + 0.0019^2) = 0.0029` | 2.1 and 2.4 SE |
| separator | 0 of 40,000; 1 in 40,000; none; `0.0066 +/- 0.0004` | `runs/2026-12-02-extremal-measure-and-the-separator-full.log` |
| Schmidt family | `0.0080 +/- 0.0005`; higher at 0.79 and 1.15 | `runs/2026-12-02-cost-minimum-and-influence-over-the-schmidt-family-full.log` |
| `flow-structure-above-two` | both signs at four corners; kernel one sign; `Kt/sigma <= 0.25` one sign | `runs/2026-12-02.log` |
| `pr-box-cost` | `4 x 160,000` cells | `runs/2026-12-02-finite-magnet-outcome-map-cell-for-cell-full.log` |

One value was corrected in this check: an error of `+/- 0.003` on the placement costs had not been measured. The text
now gives the measured sampling error, about 0.002 in `-ln q`.

**Label for the changes:** `pass`.
