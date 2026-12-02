//! The relative-entropy cost of staying non-signalling at the algebraic maximum `I_d = 4`, away from maximal
//! entanglement. The criteria and the null below were declared before the run.
//!
//! # What is computed
//!
//! For a distribution `sigma` of initial configurations attaining `I_d = 4`,
//! `KL(sigma || p) = KL(sigma || p_E) - ln q` (`papers/cost-across-dimension` Eq. 1, `claims.md` C11), with `E` the
//! extremal class, `q` its Born measure and `p_E` the Born distribution conditioned on `E`. The second term, minimised
//! over no-signalling `sigma` supported on `E`, is `T2`: the cost of restoring no-signalling. At `d = 2` and maximal
//! entanglement `T2 = 0`, because reflection through the origin preserves the Born measure and negates each outcome
//! (`compute/lean/Study/Parity.lean`, `conditional_marginal_half`; C7). Away from maximal entanglement that parity
//! fails (C25), and `T2` measures what restoring no-signalling costs.
//!
//! **The state.** For the Schmidt state `sum_j lambda_j |j>|j>` with CGLMP's phases and Fourier measurement (CGLMP,
//! PRL 88, 040404, Eqs. 13-14, with `1/sqrt d` replaced by `lambda_j`), the amplitude of outcome `(k, l)` at setting
//! pair `(a, b)` is `(1/d) sum_j lambda_j exp[2 pi i j (k - l + alpha_a + beta_b)/d]`, so
//!
//! ```text
//!     P(k, l) = (1/d^2) |sum_j lambda_j exp[2 pi i j (k - l + alpha_a + beta_b)/d]|^2 .
//! ```
//!
//! At `lambda_j = 1/sqrt d` this is CGLMP Eq. 15's first line. `sum_kl P = 1` by Parseval for any normalised
//! `lambda`, and each marginal is `1/d`. The guidance model needs only `P`, since orthogonal outcome states leave no
//! cross terms (`src/lib.rs`). The settings are CGLMP's at every `lambda`, and that is part of the result.
//!
//! **Estimator.** Born sampling, as in `tests/cost_of_the_algebraic_maximum_across_dimension.rs`: `N(0, 1)` per
//! coordinate, the same configurations for every state (paired). `T2` comes from
//! `cglmp_guidance::no_signalling_projection` on the outcome patterns of `E`, which is exact given the patterns'
//! frequencies; its sampling error is read from a half-sample split and from its value where it is exactly zero.
//! Signalling of the conditioned ensemble before projection: the largest total-variation change of one wing's
//! marginal under a change of the other wing's setting.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (K) |sum P - 1|; |<I_d> from P at lambda uniform - CGLMP's value|; <I_d>_trajectories - <I_d>_P
//!                  (Z) T2 and q at d = 2, a = pi/4
//!                  (P) T2(a) at d = 2, a < pi/4, against floor F = max(T2(pi/4), |T2 halves difference at pi/4|)
//!                  (N) count of extremal configurations for lambda = (1, 0) and (1, 0, 0)
//!   noise(params): (K) eps d^2; SE of the trajectory mean, sample std / sqrt M. (Z) T2 is a plug-in estimate on
//!                  ~ q M configurations and 4(d-1) constraints: bias of order 4(d-1) / (2 q M), ~ 4e-5 at d = 2,
//!                  M = 80000. (P) the same, plus the half-split spread, both measured.
//!   inputs:        sigma = 1, K = 10, t_end = 2, RK4 2000 steps (the earlier papers' values; the integrator check in the cost
//!                  test found no outcome change between 2000 and 4000 steps); M = 80000 (d = 2), 40000 (d = 3);
//!                  a in {pi/4, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2}; gamma in {1, 0.9, 0.792, 0.6, 0.4}
//!   independence:  T2 = 0 at maximal entanglement is proved (Lean, given premises); this run measures it
//!   external:      none
//!   null:          product states: q = 0 exactly (outcomes local, I_d <= 2, CGLMP's local bound)
//!   null power:    0 extremal configurations against ~ 0.7 M
//!   inference:     (K) fails: P or the flow is wrong. (Z) fails: the estimator has a floor above the declared one,
//!                  and (P) cannot be read. (P) fails at some a < pi/4: parity is not the only thing pinning the
//!                  marginals there. (N) fails: the bookkeeping manufactures extremal configurations.
//! Criteria: (K) 1e-12, 1e-12, 4 SE. (Z) T2(pi/4) < 1e-3 and |q - 1/sqrt 2| < 4 SE. (P) T2(a) > 10 F for every
//! a < pi/4. (N) count = 0.
//! ```
//!
//! # Outcome, 2026-11-27 (`runs/2026-11-27-no-signalling-cost-away-from-maximal-entanglement-full.log`)
//!
//! (K) `pass` at every state: the trajectory average of `I_d` sits within 1.4 SE of the quantum value from `P`.
//! (Z) `pass`: at maximal entanglement `T2 = 1.3e-5`, `q = 0.707725 +/- 0.0016`. (N) `pass`: 0 extremal configurations
//! for both product states. **(P) fired at all six `a < pi/4`, and the criterion was void before the run:** in this
//! family `P(k, l)` depends only on `k - l` (the sum over `j` carries `k - l` alone), so at d = 2 every state has
//! `P(0,0) = P(1,1)` and `P(0,1) = P(1,0)`. That is C25's parity condition. The density is parity-even for every
//! `a`, and `T2 = 0` exactly by C7, not only at maximal entanglement. The plan's premise, "parity fails off maximal
//! entanglement", holds for `pr-box-cost`'s spin measurements in a plane (C25), not for CGLMP's Fourier bases.
//! Measured at d = 2: `T2` stays at the estimator floor, `6e-6` to `2e-5`, at every `a`; the signalling before
//! projection stays at `0.002-0.004`. The cost rises from `0.3457` to `1.2828` nats as `a` falls from `pi/4` to 0.2,
//! all of it in `-ln q`. At d = 3 the middle branch breaks the parity at every `gamma`, and `T2` rises as entanglement
//! falls: `7.7e-3, 8.3e-3, 1.21e-2, 3.25e-2, 1.08e-1` nats at `gamma = 1, 0.9, 0.792, 0.6, 0.4`. That is 1.8 to 11
//! per cent of the total cost. The signalling before projection rises from `0.046` to `0.170`. The total cost is
//! lowest of the five at `gamma = 0.9` (`0.4195`), consistent with C16's displaced minimum near `0.89`.

use cglmp_guidance::*;

const IMPULSE: f64 = 10.0;
const T_END: f64 = 2.0;
const STEPS: usize = 2000;
const THREADS: usize = 10;

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
}

fn configurations(m: usize, seed: u64) -> Vec<[f64; 2]> {
    let mut r = Rng(seed);
    (0..m)
        .map(|_| {
            let (u, v) = (r.u(), r.u());
            let rad = (-2.0 * u.ln()).sqrt();
            [rad * (6.283185307179586 * v).cos(), rad * (6.283185307179586 * v).sin()]
        })
        .collect()
}

/// `P(k, l)` for the Schmidt state `lambda` at setting pair `(a, b)`.
fn schmidt_joint(lambda: &[f64], a: usize, b: usize) -> Vec<f64> {
    let d = lambda.len();
    let df = d as f64;
    let mut p = vec![0.0; d * d];
    for k in 0..d {
        for l in 0..d {
            let (mut re, mut im) = (0.0, 0.0);
            for (j, lj) in lambda.iter().enumerate() {
                let ph = 2.0 * std::f64::consts::PI * j as f64 * (k as f64 - l as f64 + ALPHA[a] + BETA[b]) / df;
                re += lj * ph.cos();
                im += lj * ph.sin();
            }
            p[k * d + l] = (re * re + im * im) / (df * df);
        }
    }
    p
}

/// `<I_d>` from the joint probabilities, by the same bookkeeping as `quantum_bell_value`.
fn bell_value_from(pm: &[Vec<f64>; 4], d: usize) -> f64 {
    let mut total = 0.0;
    for &(idx, alice_minus_bob, shift) in &[(0usize, true, 0i64), (2, false, -1), (3, true, 0), (1, false, 0)] {
        let p = &pm[idx];
        for k in 0..d {
            for l in 0..d {
                let diff = if alice_minus_bob { k as i64 - l as i64 } else { l as i64 - k as i64 } + shift;
                total += p[k * d + l] * f_weight(reduce(diff, d), d);
            }
        }
    }
    total
}

fn outcome_table(app: &Apparatus, d: usize, pm: &[Vec<f64>; 4], zs: &[[f64; 2]]) -> Vec<Outcomes> {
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
                                    o[a][b] = app.outcomes(z, &pm[2 * a + b], d, STEPS);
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

/// `(T2, residual, signalling before projection)` from the extremal configurations of `table`.
fn no_signalling_term(table: &[Outcomes], d: usize) -> (f64, f64, f64) {
    let ext: Vec<&Outcomes> = table.iter().filter(|o| (bell_value(o, d) - 4.0).abs() < 1e-9).collect();
    let mut counts: std::collections::BTreeMap<[usize; 4], f64> = Default::default();
    for o in &ext {
        *counts.entry([o[0][0].0, o[0][1].0, o[1][0].0, o[1][1].0]).or_insert(0.0) += 1.0;
    }
    let pats: Vec<([usize; 4], f64)> = counts.into_iter().collect();
    let (t2, res) = no_signalling_projection(&pats, d);
    // Signalling: Alice's marginal at x under y = 0 against y = 1, and Bob's at y under x = 0 against x = 1.
    let n = ext.len() as f64;
    let mut sig = 0.0f64;
    for fixed in 0..2 {
        let mut ta = 0.0;
        let mut tb = 0.0;
        for k in 0..d {
            let a0 = ext.iter().filter(|o| o[fixed][0].0 == k).count() as f64 / n;
            let a1 = ext.iter().filter(|o| o[fixed][1].0 == k).count() as f64 / n;
            let b0 = ext.iter().filter(|o| o[0][fixed].1 == k).count() as f64 / n;
            let b1 = ext.iter().filter(|o| o[1][fixed].1 == k).count() as f64 / n;
            ta += (a0 - a1).abs() / 2.0;
            tb += (b0 - b1).abs() / 2.0;
        }
        sig = sig.max(ta).max(tb);
    }
    (t2, res, sig)
}

#[test]
fn no_signalling_cost_away_from_maximal_entanglement() {
    let app = Apparatus { sigma: 1.0, impulse: IMPULSE, t_end: T_END };
    let mut failures: Vec<String> = Vec::new();

    for (d, m, family) in [
        (2usize, 80_000usize, vec![std::f64::consts::FRAC_PI_4, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2]),
        (3usize, 40_000usize, vec![1.0, 0.9, 0.792, 0.6, 0.4]),
    ] {
        let zs = configurations(m, 0x0E5_2026_1127 + d as u64);
        let mut floor = f64::NAN;
        println!("d = {d}, M = {m}");
        println!("  param       q        SE(q)    -ln q     T2        T2 halves           signal   cost      <I>_traj  SE      <I>_P");
        for &par in &family {
            let lambda: Vec<f64> = if d == 2 {
                vec![par.cos(), par.sin()]
            } else {
                let n = (2.0 + par * par).sqrt();
                vec![1.0 / n, par / n, 1.0 / n]
            };
            let pm: [Vec<f64>; 4] = [schmidt_joint(&lambda, 0, 0), schmidt_joint(&lambda, 0, 1), schmidt_joint(&lambda, 1, 0), schmidt_joint(&lambda, 1, 1)];
            let norm = pm.iter().map(|p| (p.iter().sum::<f64>() - 1.0).abs()).fold(0.0, f64::max);
            let ip = bell_value_from(&pm, d);
            let uniform = (d == 2 && (par - std::f64::consts::FRAC_PI_4).abs() < 1e-12) || (d == 3 && par == 1.0);
            if norm > 1e-12 {
                failures.push(format!("(K) normalisation d = {d}, {par}"));
            }
            if uniform && (ip - quantum_bell_value(d)).abs() > 1e-12 {
                failures.push(format!("(K) Eq. 15 not reproduced at d = {d}"));
            }
            let table = outcome_table(&app, d, &pm, &zs);
            let vals: Vec<f64> = table.iter().map(|o| bell_value(o, d)).collect();
            let mean = vals.iter().sum::<f64>() / m as f64;
            let se_i = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (m as f64 - 1.0) / m as f64).sqrt();
            if (mean - ip).abs() > 4.0 * se_i {
                failures.push(format!("(K) trajectories off the quantum value, d = {d}, {par}"));
            }
            let q = vals.iter().filter(|v| (**v - 4.0).abs() < 1e-9).count() as f64 / m as f64;
            let se_q = (q * (1.0 - q) / m as f64).sqrt();
            let (t2, res, sig) = no_signalling_term(&table, d);
            let (t2a, _, _) = no_signalling_term(&table[..m / 2], d);
            let (t2b, _, _) = no_signalling_term(&table[m / 2..], d);
            println!(
                "  {par:<9.4} {q:.6} {se_q:.6} {:.6} {t2:.3e} ({t2a:.2e}, {t2b:.2e}) {sig:.4}   {:.6}  {mean:.4}    {se_i:.4}  {ip:.4}   (residual {res:.1e})",
                -q.ln(),
                -q.ln() + t2
            );
            if d == 2 && uniform {
                floor = t2.max((t2a - t2b).abs());
                if t2 >= 1e-3 {
                    failures.push("(Z) T2 not zero at maximal entanglement".into());
                }
                if (q - std::f64::consts::FRAC_1_SQRT_2).abs() > 4.0 * se_q {
                    failures.push("(Z) q off 1/sqrt 2 at maximal entanglement".into());
                }
            }
            if d == 2 && !uniform && !(t2 > 10.0 * floor) {
                failures.push(format!("(P) T2 within the floor at a = {par}: {t2:.3e} against {floor:.3e}"));
            }
        }
        if d == 2 {
            println!("  floor F = {floor:.3e}");
        }
        // (N) product state.
        let lambda: Vec<f64> = (0..d).map(|j| if j == 0 { 1.0 } else { 0.0 }).collect();
        let pm: [Vec<f64>; 4] = [schmidt_joint(&lambda, 0, 0), schmidt_joint(&lambda, 0, 1), schmidt_joint(&lambda, 1, 0), schmidt_joint(&lambda, 1, 1)];
        let tn = outcome_table(&app, d, &pm, &zs[..20_000]);
        let count = tn.iter().filter(|o| (bell_value(o, d) - 4.0).abs() < 1e-9).count();
        let maxv = tn.iter().map(|o| bell_value(o, d)).fold(f64::NEG_INFINITY, f64::max);
        println!("  (N) product state: extremal count {count} of 20000, max I_d {maxv:.4}");
        if count != 0 {
            failures.push(format!("(N) product state produced extremal configurations at d = {d}"));
        }
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
