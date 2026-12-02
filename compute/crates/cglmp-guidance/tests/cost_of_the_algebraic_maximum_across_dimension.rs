//! The relative-entropy cost of attaining the algebraic maximum `I_d = 4` in the CGLMP guidance model at
//! `d = 2, 3, 4`, recomputed independently of the earlier code (`bohm-cglmp`): `claims.md` C10, C12, C13.
//!
//! # What is computed
//!
//! Model, settings and Bell expression: `src/lib.rs`. For a configuration distribution `sigma` attaining
//! `<I_d> = 4`, `papers/cost-across-dimension` Eq. (1) gives `KL(sigma || p) = KL(sigma || p_E) - ln q`, with `E`
//! the extremal class `{I_d = 4}`, `q` its Born measure and `p_E` the Born distribution conditioned on `E`. The
//! cost is `-ln q` plus the minimum of `KL(sigma || p_E)` over no-signalling `sigma` supported on `E`. The no-
//! signalling constraints involve the outcomes only, so the minimiser reweights `p_E` by a function of the outcome
//! pattern, and the second term equals the minimum over pattern distributions (log-sum inequality; equality when
//! `sigma`'s density ratio to `p_E` is constant on each pattern). It is computed by
//! [`cglmp_guidance::no_signalling_projection`].
//!
//! **Estimator.** Instead of a grid (the earlier papers: `400^2` at `d = 2, 3`, `250^2` at `d = 4`, cell centres on
//! `[-5, 5]^2`), configurations are drawn independently from the Born distribution, `N(0, sigma^2)` per coordinate,
//! `M` of them. `q_hat` is the extremal fraction, unbiased, standard error `sqrt(q (1 - q) / M)`, and the error of
//! `-ln q_hat` is `sqrt((1 - q) / (q M))`. This removes the grid's boundary bias, at the price of a statistical
//! error of known size. Independence from the earlier code: implementation (new velocity, new fixed-step RK4, new outcome
//! rule, new Bell evaluation from CGLMP's Eqs. 6, 10, 11, new projection), and quadrature (sampling against grid).
//!
//! **Known values.** At `d = 2` the extremal measure is `1/sqrt 2` exactly (`claims.md` C5; `papers/pr-box-cost`
//! Eq. 4), so the cost is `(ln 2)/2 = 0.346574` and the paper's `0.351530` sits `4.956e-3` above it. That offset is
//! the grid bias of the paper's method, measured from the paper's own number against a closed form; it is used
//! below as the scale of the paper's quadrature error at `d = 3, 4`.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (K) |sum P - 1| per pair; |<I_d>_QM from Eq. 15 - published value|
//!                  (Q) <I_d>_hat - <I_d>_QM, sample mean over trajectories
//!                  (C) cost_hat = -ln q_hat + T2_hat against the paper's 0.351530, 0.431909, 0.473237;
//!                      at d = 2 also against (ln 2)/2
//!                  (N) q_hat for the null below
//!   noise(params): (K) eps * d^2 ~ 1e-15. (Q) SE = sample std(I_d) / sqrt(M).
//!                  (C) SE_c = sqrt((1 - q)/(q M)) for -ln q; plus the integrator: fraction f_int of configurations
//!                      whose outcomes change between 2000 and 4000 RK4 steps (measured on a subsample), moving q by
//!                      at most f_int. The second term T2's sampling error is measured by splitting the sample in
//!                      two halves; no criterion is set on T2 alone (its scale is unmeasured: scale measurement).
//!   inputs:        sigma = 1, K = 10, t_end = 2 (the earlier papers' values);
//!                  alpha = (0, 1/2), beta = (1/4, -1/4) exact in binary; M = 150000 per d; seed fixed;
//!                  published: 4/(6 sqrt 3 - 9), (2/3)(sqrt 2 + sqrt(10 - sqrt 2)) computed in f64 (16 digits);
//!                  paper's costs to 6 digits
//!   independence:  implementation and quadrature, as above; not derivation (same model equations)
//!   external:      the paper's values carry its grid error, scale 4.956e-3 (measured at d = 2, above)
//!   null:          P_kl = 1/d^2 (a product state): the weights factorise, the flow decouples exactly, each
//!                  outcome depends on its own wing only, I_d <= 2 everywhere (CGLMP's local bound), q = 0 exactly
//!   null power:    null q = 0 against q ~ 0.65
//!   inference:     (K) fails: Eq. 15 transcribed wrongly. (Q) fails: the flow does not reproduce the measurement it
//!                  claims to (the paper's own check, C10). (C) fails at d = 2: the estimator or model is wrong; at
//!                  d = 3, 4: the paper's numbers are not reproduced, C12 open or refuted. (N) fails: the outcome
//!                  bookkeeping manufactures extremal configurations.
//!
//! Criteria: (K) both below 1e-12. (Q) |diff| < 4 SE. (C) d = 2: |cost_hat - (ln 2)/2| < 4 SE_c + f_int / q;
//! d = 3, 4: |cost_hat - paper| < 4 SE_c + f_int / q + 4.956e-3. (N) q_hat = 0 exactly.
//! ```
//!
//! # Post-run reading, 2026-11-27 (invocation `runs/2026-11-27.log`; complete output
//! `runs/2026-11-27-cost-of-the-algebraic-maximum-across-dimension-full.log`)
//!
//! All criteria `pass`. (K) `<= 1.3e-15`. (Q) trajectories reproduce CGLMP's values within `0.74`, `0.83`, `1.03` SE.
//! (N) product state: 0 extremal configurations, max `I_3 = 2`. Integrator: no outcome changed between 2000 and
//! 4000 steps on 3000 configurations at any d.
//!
//! | d | q (paper) | -ln q +/- SE | T2 (paper) | cost (paper) | cost - paper |
//! |---|---|---|---|---|---|
//! | 2 | 0.707700 (0.703611) | 0.345735 +/- 0.00166 | 0.00000 (0) | 0.345738 (0.351530) | -5.8e-3 |
//! | 3 | 0.657127 (0.654885) | 0.419878 +/- 0.00187 | 0.00919 (8.6e-3) | 0.429068 (0.431909) | -2.8e-3 |
//! | 4 | 0.645880 (0.641081) | 0.437142 +/- 0.00191 | 0.02868 (2.9e-2) | 0.465819 (0.473237) | -7.4e-3 |
//!
//! At d = 2 the sample cost is `8.4e-4` from `(ln 2)/2`, inside 1 SE; the paper's grid value is `4.96e-3` above it.
//! At every d the paper's `q` is below the sampled `q` (by `4.1e-3`, `2.2e-3`, `4.8e-3`) and its cost above: the grid
//! under-counts the extremal class. At d = 4 the difference, `7.4e-3`, is `3.9` SE of this run, so it is not sampling
//! noise; it is consistent with the coarser `250^2` grid there. The ordering of the paper's claim survives: the cost
//! rises `0.346 -> 0.429 -> 0.466`. The paper's six-digit figures do not: each carries a grid bias of `3e-3` to
//! `7e-3` nats.

use cglmp_guidance::*;

const SIGMA: f64 = 1.0;
const IMPULSE: f64 = 10.0;
const T_END: f64 = 2.0;
const SAMPLES: usize = 150_000;
const STEPS: usize = 2000;
const CHECK: usize = 3000;
const THREADS: usize = 10;

struct Rng(u64);
impl Rng {
    fn uniform(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn normal_pair(&mut self) -> [f64; 2] {
        let (u, v) = (self.uniform(), self.uniform());
        let r = (-2.0 * u.ln()).sqrt();
        let th = 2.0 * std::f64::consts::PI * v;
        [r * th.cos(), r * th.sin()]
    }
}

fn configurations(seed: u64) -> Vec<[f64; 2]> {
    let mut rng = Rng(seed);
    (0..SAMPLES).map(|_| { let z = rng.normal_pair(); [SIGMA * z[0], SIGMA * z[1]] }).collect()
}

/// Outcomes at the four setting pairs for every configuration, by `THREADS` threads.
fn outcome_table(app: &Apparatus, d: usize, pmat: &[Vec<f64>; 4], zs: &[[f64; 2]], steps: usize) -> Vec<Outcomes> {
    let chunk = (zs.len() + THREADS - 1) / THREADS;
    std::thread::scope(|s| {
        let hs: Vec<_> = zs
            .chunks(chunk)
            .map(|c| {
                s.spawn(move || {
                    c.iter()
                        .map(|&z| {
                            let mut o: Outcomes = [[(0, 0); 2]; 2];
                            for a in 0..2 {
                                for b in 0..2 {
                                    o[a][b] = app.outcomes(z, &pmat[2 * a + b], d, steps);
                                }
                            }
                            o
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

fn second_term(table: &[Outcomes], d: usize) -> (f64, f64, usize) {
    let mut counts: std::collections::BTreeMap<[usize; 4], f64> = Default::default();
    for o in table {
        if (bell_value(o, d) - 4.0).abs() < 1e-9 {
            *counts.entry([o[0][0].0, o[0][1].0, o[1][0].0, o[1][1].0]).or_insert(0.0) += 1.0;
        }
    }
    let pats: Vec<([usize; 4], f64)> = counts.into_iter().collect();
    let n = pats.len();
    let (kl, res) = no_signalling_projection(&pats, d);
    (kl, res, n)
}

#[test]
fn cost_of_the_algebraic_maximum_across_dimension() {
    let app = Apparatus { sigma: SIGMA, impulse: IMPULSE, t_end: T_END };
    let published = [2.0 * 2f64.sqrt(), 4.0 / (6.0 * 3f64.sqrt() - 9.0), (2.0 / 3.0) * (2f64.sqrt() + (10.0 - 2f64.sqrt()).sqrt())];
    let paper_cost = [0.351530, 0.431909, 0.473237];
    let paper_q = [0.703611, 0.654885, 0.641081];
    let paper_t2 = [0.0, 8.6e-3, 2.9e-2];
    let grid_bias = 0.351530 - 0.5 * 2f64.ln();
    let zs = configurations(0x9E37_79B9_7F4A_7C15);
    let mut failures = Vec::new();

    for (i, d) in [2usize, 3, 4].into_iter().enumerate() {
        // (K)
        let pmat: [Vec<f64>; 4] = [joint_probabilities(d, 0, 0), joint_probabilities(d, 0, 1), joint_probabilities(d, 1, 0), joint_probabilities(d, 1, 1)];
        let norm = pmat.iter().map(|p| (p.iter().sum::<f64>() - 1.0).abs()).fold(0.0, f64::max);
        let iq = quantum_bell_value(d);
        println!("d = {d}: (K) max |sum P - 1| = {norm:.2e}; <I_d>_QM from Eq. 15 = {iq:.15} against published {:.15} (diff {:.2e})", published[i], (iq - published[i]).abs());
        if norm > 1e-12 || (iq - published[i]).abs() > 1e-12 {
            failures.push(format!("(K) d = {d}"));
        }

        let table = outcome_table(&app, d, &pmat, &zs, STEPS);
        let check = outcome_table(&app, d, &pmat, &zs[..CHECK], 2 * STEPS);
        let f_int = table[..CHECK].iter().zip(&check).filter(|(a, b)| a != b).count() as f64 / CHECK as f64;

        // (Q)
        let vals: Vec<f64> = table.iter().map(|o| bell_value(o, d)).collect();
        let mean = vals.iter().sum::<f64>() / SAMPLES as f64;
        let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (SAMPLES as f64 - 1.0);
        let se_i = (var / SAMPLES as f64).sqrt();
        println!("d = {d}: (Q) <I_d>_trajectories = {mean:.6} +/- {se_i:.6} against {iq:.6}; diff {:.2} SE", (mean - iq) / se_i);
        if (mean - iq).abs() > 4.0 * se_i {
            failures.push(format!("(Q) d = {d}"));
        }

        // Class census.
        let mut hist: std::collections::BTreeMap<i64, usize> = Default::default();
        for v in &vals {
            *hist.entry((v * (d as f64 - 1.0)).round() as i64).or_insert(0) += 1;
        }
        let q = vals.iter().filter(|v| (**v - 4.0).abs() < 1e-9).count() as f64 / SAMPLES as f64;
        let se_c = ((1.0 - q) / (q * SAMPLES as f64)).sqrt();
        let (t2, res, npat) = second_term(&table, d);
        let (t2a, _, _) = second_term(&table[..SAMPLES / 2], d);
        let (t2b, _, _) = second_term(&table[SAMPLES / 2..], d);
        let cost = -q.ln() + t2;
        println!(
            "d = {d}: classes (I_d * (d-1) -> count) {:?}", hist
        );
        println!(
            "d = {d}: q = {q:.6} (paper {:.6}); -ln q = {:.6} +/- {se_c:.6}; T2 = {t2:.5} (halves {t2a:.5}, {t2b:.5}; paper {:.1e}; \
             residual {res:.1e}; {npat} patterns); cost = {cost:.6} (paper {:.6}); integrator: f_int = {f_int:.2e}",
            paper_q[i], -q.ln(), paper_t2[i], paper_cost[i]
        );
        let tol = 4.0 * se_c + f_int / q;
        if d == 2 {
            let dev = cost - 0.5 * 2f64.ln();
            println!("d = 2: cost - (ln 2)/2 = {dev:.2e}, tolerance {tol:.2e}; paper - (ln 2)/2 = {grid_bias:.3e}");
            if dev.abs() > tol {
                failures.push("(C) d = 2 against (ln 2)/2".into());
            }
        } else {
            let dev = cost - paper_cost[i];
            println!("d = {d}: cost - paper = {dev:.2e}, tolerance {:.2e}", tol + grid_bias);
            if dev.abs() > tol + grid_bias {
                failures.push(format!("(C) d = {d} against the paper"));
            }
        }
    }

    // (N) null: product-state joint probabilities at d = 3.
    let d = 3;
    let flat = vec![1.0 / 9.0; 9];
    let pnull = [flat.clone(), flat.clone(), flat.clone(), flat];
    let tnull = outcome_table(&app, d, &pnull, &zs[..30_000], STEPS);
    let qn = tnull.iter().filter(|o| (bell_value(o, d) - 4.0).abs() < 1e-9).count();
    let maxv = tnull.iter().map(|o| bell_value(o, d)).fold(f64::NEG_INFINITY, f64::max);
    println!("(N) product state, d = 3, 30000 configurations: extremal count {qn}, max I_d {maxv:.4} (local bound 2)");
    if qn != 0 {
        failures.push("(N) null produced extremal configurations".into());
    }

    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
