# Referee check of the no-signalling cost paper (2026-11-27)

Target: `papers/no-signalling-cost-away-from-maximal-entanglement/paper.tex` at commit `bac5970`, claims C32-C35. The
agent that ran this pass wrote the paper and shares its blind spots, so each line points at a run, a derivation or a
sentence of the paper. Findings are reported here; fixes come after and are listed at the end.

## 1. Target, and the reason it would be true

**Claim.** Away from the singlet, staying non-signalling at the algebraic maximum costs relative entropy `T2 > 0`
whenever the measurement breaks the reflection parity of the Born density. For spin measured in a plane it survives at
the cost-minimising settings: `0.0435, 0.138, 0.459` nats at `a = 0.6, 0.4, 0.2`. For CGLMP's two-outcome measurement
it vanishes at every entanglement. At three outcomes it is present at maximal entanglement.

**Reason.** At the singlet the reflection `z -> -z` preserves the Born measure and negates each outcome, so it maps the
extremal class to itself and pins every conditioned marginal at one half (`compute/lean/Study/Parity.lean`, C7). Where
the reflection fails, nothing pins the marginals, and the conditioned ensemble signals, which costs relative entropy to
undo.

## 2. What must be true, and how it was checked

| # | Assumption | Check | Result |
|---|---|---|---|
| B1 | The split `KL(sigma \|\| p) = -ln q + KL(sigma \|\| p_E)` | chain rule, given support on `E` (C11; `cost-across-dimension` Eq. 1) | survived (derivation) |
| B2 | The `T2` solver returns the minimum | weak duality: the dual's primal point, if feasible, is optimal. Feasibility residuals printed at `<= 1e-13` in the spin test and the first CGLMP test; **not printed** in the settings tests or the d = 3 test | survived where printed; untested in three runs |
| B3 | The settings `(0, pi/2; pi/4, -pi/4)` maximise the singlet's CHSH value | differences `-pi/4, pi/4, pi/4, 3pi/4` (C5) | survived |
| B4 | CGLMP's d = 2 measurement keeps the parity at every entanglement | derivation: `P(k, l)` depends on `k - l` alone, so `P(0,0) = P(1,1)`, `P(0,1) = P(1,0)`; measured `T2 <= 2e-5` at every `a` | survived (derived, measured) |
| B5 | At d = 3 no reflection maps `{I_3 = 4}` to itself | derivation: `s = B_1 - A_2 - 1` goes to `-s + 1 (mod 3)` | survived (derivation) |
| B6 | "Positive at every partially entangled state" (abstract; paragraph "The term grows as entanglement falls") | measured at six states, `a = 0.7` to `0.2`; the parity fails at every `a != pi/4` (derived), but parity failing does not imply `T2 > 0`, since the marginals could be pinned another way | **failed as worded**: an extrapolation from six states. Supported: "at every state examined" |
| B7 | "At three outcomes their relations break it at every state, so the term is present even at maximal entanglement" (abstract) | B5 shows the parity argument does not apply; the presence of `T2` is measured | **failed as worded**: "so" makes a measurement read as a consequence of B5. Supported: the argument does not apply, and the term is measured present |
| B8 | "The estimator floor (`2.9e-3`, measured at the singlet)" | the floor is the largest `T2` over about 300,000 singlet arrangements, an in-sample maximum (handoff.md, selection-bias practice) | **imprecise**: the floor is named but not as the maximum it is |
| B9 | Table II values are fresh-sample values | the test's read-out is on an independent sample (`settings_minimising_the_no_signalling_cost_off_the_grid.rs`) | survived |
| B10 | "Three to four standard errors" of selection bias | C33's note, from the fresh read-out | survived |
| B11 | Every number traces to a run | each number in the text and tables was found in the named run logs (Table I: spin run; II: off-grid run; III: d = 3 run; `1.9` SE, `0.7081 +/- 0.0016`, `55.5` degrees, `0.33` and `0.79` parity violations) | survived |
| B12 | `T2` does not depend on the apparatus scale (`K`, `sigma`, `t_end`) | not run for `T2`; C15 holds for `q` only, at one family (September) | untested |
| B13 | References support what they are cited for | Crossref-resolved (`references-checked.md`); Valentini 2002 read in full; Brunner et al. abstract only, cited for provenance of a sentence in its abstract | survived |
| B14 | "To our knowledge" | a literature search for relative-entropy prices of non-signalling | survived, at the strength of that search |

## 3. Effect removed

Every run carries its null, and each fired as expected. The product state gives no extremal configuration in all four
tests. At the singlet `T2` sits at the floor (`9e-7`; `5e-5` fresh). The d = 2 CGLMP family, where parity holds by
derivation, gives `T2 <= 2e-5` at every `a`: a second, independent null for the parity mechanism.

## 4. Conditions changed

Prediction of the reason: `T2` is zero where the parity holds and positive where it fails. Two measurements that differ
only in whether parity holds at d = 2 were run on matched states: spin in a plane (fails, `T2` up to `1.007`) and
CGLMP's Fourier bases (holds, `T2 <= 2e-5`). The prediction held both ways. Sample size: `T2` at the fixed settings,
`a = 0.6`, is `0.0763` at `M = 80000` and `0.0664` at `M = 10000`, within the half-split spreads. Integrator: no
outcome changed between 1000 and 2000 steps (third step), nor between 2000 and 4000 (cost test). The apparatus scale
was not changed (B12).

## 5. The construction

- Something else producing the same result: plug-in bias of the `T2` estimator, of order `(constraints)/(2n)`. At the
  sizes used it is `4e-4` (d = 2, `a = 0.6`) to `1e-3` (d = 3), below every value reported as resolved.
- Thresholds chosen after the result: none. Each test's criteria were written before its run; the
  one void criterion, (P) of the first CGLMP test, is recorded as void.
- Selection bias: handled by fresh read-outs (Table II, Table III); the in-sample floor is B8.

## 6. Verdict

**Survived:** B1, B3, B4, B5, B9, B10, B11, B13, B14; B2 where the residual is printed.

**Failed (wording):** B6, B7, the abstract and one body paragraph claiming more than was measured. B8, the floor named
imprecisely.

**Untested:** B2 in the settings and d = 3 runs (the residual was not printed). B12, the apparatus scale.

**Void:** none.

**Label:** `pass` for the computed results as tabulated; `fail` for the wording of B6 and B7, until fixed.

## Fixes proposed (not yet made)

1. Abstract and the body paragraph: "positive at every partially entangled state" becomes "positive at every
   partially entangled state examined (`a` from 0.7 to 0.2)".
2. Abstract: "At three outcomes their relations break it at every state, so the term is present even at maximal
   entanglement" becomes "At three outcomes their relations break the parity at every state, and the term is measured
   present even at maximal entanglement".
3. Body: "the estimator floor (`2.9 x 10^-3`, measured at the singlet)" becomes "the estimator floor
   (`2.9 x 10^-3`, the largest value over all singlet arrangements, where the exact value is zero)".
4. Scope paragraph: add that the apparatus scale was not varied for `T2`, and that the solver's feasibility residual
   was printed in two of the four runs.


## Verdict updated, 2026-11-27, after the fixes and the B2 check

- **B6, B7, B8 fixed** in the paper as proposed: "at every partially entangled state examined (`a` from 0.7 to 0.2)";
  at three outcomes "break the parity at every state, and the term is measured present"; the floor named as "the
  largest value over all singlet arrangements, where the exact value is zero".
- **B2 closed, `pass`.** New tests `compute/crates/stern-gerlach-guidance/tests/
  feasibility_residual_at_the_reported_two_outcome_arrangements.rs` and `compute/crates/cglmp-guidance/tests/
  feasibility_residual_at_the_reported_three_outcome_arrangements.rs` (run log `runs/2026-11-27.log`) recompute `T2` at
  every arrangement in Tables II and III, on the same fresh samples, and print the solver's residual. Criteria written
  in their docstrings before the runs: residual `<= 1e-10`, and `T2` equal to the reported value within its half-split
  spread. Residuals were `5.6e-17` to `9.8e-13` (d = 2) and `4.2e-17` to `1.0e-13` (d = 3). `T2` was reproduced exactly,
  except `a = 0.2` at d = 2, which is `3.7e-4` off from rounding the angles to 0.01 degree, inside its spread of
  `1.2e-2`. The Scope paragraph now states the certificate.
- **B12 stays untested**, stated in the Scope paragraph: the apparatus scale was not varied for `T2`.

**Label, updated:** `pass` for the paper as revised, with B12 named as untested.
