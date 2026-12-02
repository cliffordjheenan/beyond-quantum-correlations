//! The cost of staying non-signalling at `I_3 = 4`, at d = 3, beyond CGLMP's family of states and settings. The derivation and criteria below were written before the run.
//!
//! # Why no zero is predicted at d = 3
//!
//! With packets at `(k - 1) K`, the reflection `z -> -z` maps outcome `k` to `2 - k` on each wing. The relations of
//! `I_3 = 4` are `r = s = t = u = 0` with `s = B_1 - A_2 - 1` (`src/lib.rs`). Under the reflection `s -> -s - 2`, which
//! is `-s + 1 (mod 3)`, so the extremal class is not mapped to itself whatever the state or settings. At d = 2 the same
//! map gives `-s (mod 2)`, which is why parity zeroes the no-signalling term there (C7) and not here.
//!
//! # What is computed
//!
//! Joint probabilities for the Schmidt state `sum_j lambda_j |j j>` with phase offsets `delta_ab = alpha_a + beta_b`:
//! `P(k, l) = (1/9) |sum_j lambda_j exp[2 pi i j (k - l + delta_ab)/3]|^2` (CGLMP Eqs. 13-14 with general `lambda`
//! and offsets; `tests/no_signalling_cost_away_from_maximal_entanglement.rs`). `alpha_0 = 0`; the free offsets are
//! `(alpha_1, beta_0, beta_1)`, CGLMP's being `(1/2, 1/4, -1/4)`. For each state, Nelder-Mead minimises the total cost
//! `-ln q + T2` from CGLMP's offsets on a search sample, and both CGLMP's and the refined offsets are read out on a fresh
//! sample.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (K) fresh-sample q and T2 at lambda uniform, CGLMP offsets, against the values of `cglmp-guidance/tests/no_signalling_cost_away_from_maximal_entanglement.rs`, 0.657450 and
//!                  7.723e-3; <I_3>_trajectories against <I_3>_P at CGLMP offsets, every state
//!                  (R) T2 at refined offsets against 4 s + b; (N) extremal count, product state
//!   noise(params): SE(q) = sqrt(q(1-q)/M), M = 6000; s = half-split spread of T2; b = 8/(2 n) plug-in bias, n the
//!                  number of extremal configurations, 8 constraints
//!   inputs:        sigma = 1, K = 10, t_end = 2; RK4 1000 steps if no outcome changes against 2000 on 300
//!                  configurations at CGLMP's offsets, else 2000; states (1,1,1), (1,0.792,1), (1,0.7,0.4), (1,0.4,0.2),
//!                  normalised; Nelder-Mead, initial steps 0.1 in each offset, at most 30 evaluations
//!   independence:  fresh sample against search sample; `cglmp-guidance/tests/no_signalling_cost_away_from_maximal_entanglement.rs` (M = 40000) against this read-out
//!   external:      none
//!   null:          product state (1, 0, 0): outcomes local, I_3 <= 2, q = 0
//!   null power:    0 against ~ 4000 configurations
//!   inference:     (K) fails: the offsets' bookkeeping is wrong. (N) fails: extremal configurations manufactured.
//!                  (R) is a measurement: how far settings move the term at d = 3.
//! Criteria: (K) |q - 0.657450| < 4 sqrt(SE^2 + SE_1^2), |T2 - 7.723e-3| < 4 (s + s_1) + b; <I_3> within 4 SE.
//! (N) count 0. (R) reported.
//! ```
//!
//! # Outcome, 2026-11-27 (`runs/2026-11-27-no-signalling-cost-at-dimension-three-off-the-family-full.log`)
//!
//! All criteria `pass`. Integrator: no outcome changed between 1000 and 2000 steps; 1000 used. (K) at `lambda` uniform
//! and CGLMP's offsets: `q = 0.6480` against `0.6575` (1.5 SE), `T2 = 0.0131` against `0.0077`, inside the tolerance;
//! `<I_3>` within 1.3 SE of the quantum value at every state. (N) 0 of 3000. Fresh-sample values:
//!
//! | state | CGLMP's offsets: cost (T2) | refined offsets (alpha_1, beta_0, beta_1) | refined: cost (T2) | quantum I_3, CGLMP / refined |
//! |---|---|---|---|---|
//! | (1,1,1) | 0.447 (0.0131) | 0.597, 0.317, -0.283 | 0.365 (0.0133, not resolved) | 2.873 / 2.725 |
//! | (1,0.792,1) | 0.489 (0.0200) | 0.624, 0.315, -0.314 | 0.378 (0.0191) | 2.915 / 2.705 |
//! | (1,0.7,0.4) | 0.734 (0.0405) | 0.565, 0.316, -0.250 | 0.640 (0.0258, not resolved) | 2.341 / 2.264 |
//! | (1,0.4,0.2) | 1.444 (0.225) | 0.574, 0.313, -0.262 | 1.306 (0.175, not resolved) | 1.590 / 1.536 |
//!
//! Reading. (1) At every state the offsets minimising the total cost are not CGLMP's. The refined offsets lower the cost
//! by `0.08` to `0.14` nats (the standard error of `-ln q` is about `0.01`), and they do it by giving up quantum
//! violation for a larger extremal class. That is the d = 3 counterpart of C6's displaced optimum at d = 2. (2) The
//! no-signalling term is present at CGLMP's offsets at every state, resolved from zero, from `0.013` to `0.225` nats.
//! At the refined offsets it is of the same size or modestly smaller (`0.013` to `0.175`), but at `M = 6000` the
//! half-split criterion resolves it from zero at only one of the four refined points. Nothing here indicates that
//! settings drive it to zero at d = 3; a larger sample is needed to say how far they shrink it.

use cglmp_guidance::*;

const D: usize = 3;
const M: usize = 6000;
const THREADS: usize = 6;

fn joint(lambda: &[f64], delta: f64) -> Vec<f64> {
    let df = D as f64;
    let mut p = vec![0.0; D * D];
    for k in 0..D {
        for l in 0..D {
            let (mut re, mut im) = (0.0, 0.0);
            for (j, lj) in lambda.iter().enumerate() {
                let ph = 2.0 * std::f64::consts::PI * j as f64 * (k as f64 - l as f64 + delta) / df;
                re += lj * ph.cos();
                im += lj * ph.sin();
            }
            p[k * D + l] = (re * re + im * im) / (df * df);
        }
    }
    p
}

/// Joint probabilities at the four pairs, order `(0,0), (0,1), (1,0), (1,1)`, offsets `(alpha_1, beta_0, beta_1)`.
fn pairs(lambda: &[f64], off: [f64; 3]) -> [Vec<f64>; 4] {
    let alpha = [0.0, off[0]];
    let beta = [off[1], off[2]];
    [joint(lambda, alpha[0] + beta[0]), joint(lambda, alpha[0] + beta[1]), joint(lambda, alpha[1] + beta[0]), joint(lambda, alpha[1] + beta[1])]
}

fn quantum_value(pm: &[Vec<f64>; 4]) -> f64 {
    let mut total = 0.0;
    for &(idx, alice_minus_bob, shift) in &[(0usize, true, 0i64), (2, false, -1), (3, true, 0), (1, false, 0)] {
        for k in 0..D {
            for l in 0..D {
                let diff = if alice_minus_bob { k as i64 - l as i64 } else { l as i64 - k as i64 } + shift;
                total += pm[idx][k * D + l] * f_weight(reduce(diff, D), D);
            }
        }
    }
    total
}

fn sample(seed: u64) -> Vec<[f64; 2]> {
    let mut r = seed;
    let mut u = || {
        r ^= r << 13;
        r ^= r >> 7;
        r ^= r << 17;
        ((r >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    (0..M)
        .map(|_| {
            let (a, b) = (u(), u());
            let rad = (-2.0 * a.ln()).sqrt();
            [rad * (6.283185307179586 * b).cos(), rad * (6.283185307179586 * b).sin()]
        })
        .collect()
}

fn table(app: &Apparatus, pm: &[Vec<f64>; 4], zs: &[[f64; 2]], steps: usize) -> Vec<Outcomes> {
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
                                    o[a][b] = app.outcomes(z, &pm[2 * a + b], D, steps);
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

struct Reading {
    q: f64,
    n: usize,
    t2: f64,
    halves: (f64, f64),
    mean_i: f64,
    se_i: f64,
}

impl Reading {
    fn cost(&self) -> f64 {
        -self.q.ln() + self.t2
    }
    fn spread(&self) -> f64 {
        (self.halves.0 - self.halves.1).abs()
    }
    fn bias(&self) -> f64 {
        8.0 / (2.0 * self.n.max(1) as f64)
    }
}

fn t2_of(t: &[Outcomes]) -> (usize, f64) {
    let mut counts: std::collections::BTreeMap<[usize; 4], f64> = Default::default();
    let mut n = 0;
    for o in t {
        if (bell_value(o, D) - 4.0).abs() < 1e-9 {
            n += 1;
            *counts.entry([o[0][0].0, o[0][1].0, o[1][0].0, o[1][1].0]).or_insert(0.0) += 1.0;
        }
    }
    if n < 20 {
        return (n, f64::NAN);
    }
    let pats: Vec<([usize; 4], f64)> = counts.into_iter().collect();
    (n, no_signalling_projection(&pats, D).0)
}

fn read(app: &Apparatus, pm: &[Vec<f64>; 4], zs: &[[f64; 2]], steps: usize) -> Reading {
    let t = table(app, pm, zs, steps);
    let vals: Vec<f64> = t.iter().map(|o| bell_value(o, D)).collect();
    let mean_i = vals.iter().sum::<f64>() / M as f64;
    let se_i = (vals.iter().map(|v| (v - mean_i).powi(2)).sum::<f64>() / (M as f64 - 1.0) / M as f64).sqrt();
    let (n, t2) = t2_of(&t);
    let (_, ta) = t2_of(&t[..M / 2]);
    let (_, tb) = t2_of(&t[M / 2..]);
    Reading { q: n as f64 / M as f64, n, t2, halves: (ta, tb), mean_i, se_i }
}

fn nelder_mead3(f: &mut dyn FnMut([f64; 3]) -> f64, x0: [f64; 3], step: f64, max_evals: usize) -> ([f64; 3], f64, usize) {
    let mut sx: Vec<([f64; 3], f64)> = vec![(x0, f(x0))];
    for i in 0..3 {
        let mut x = x0;
        x[i] += step;
        sx.push((x, f(x)));
    }
    let mut evals = 4;
    while evals < max_evals {
        sx.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        let mut c = [0.0; 3];
        for (x, _) in &sx[..3] {
            for i in 0..3 {
                c[i] += x[i] / 3.0;
            }
        }
        let worst = sx[3];
        let pt = |t: f64| -> [f64; 3] { [c[0] + t * (worst.0[0] - c[0]), c[1] + t * (worst.0[1] - c[1]), c[2] + t * (worst.0[2] - c[2])] };
        let xr = pt(-1.0);
        let fr = f(xr);
        evals += 1;
        if fr < sx[0].1 {
            let xe = pt(-2.0);
            let fe = f(xe);
            evals += 1;
            sx[3] = if fe < fr { (xe, fe) } else { (xr, fr) };
        } else if fr < sx[2].1 {
            sx[3] = (xr, fr);
        } else {
            let xc = if fr < worst.1 { pt(-0.5) } else { pt(0.5) };
            let fc = f(xc);
            evals += 1;
            if fc < worst.1.min(fr) {
                sx[3] = (xc, fc);
            } else {
                let best = sx[0].0;
                for k in 1..4 {
                    let mut x = sx[k].0;
                    for i in 0..3 {
                        x[i] = best[i] + 0.5 * (x[i] - best[i]);
                    }
                    sx[k] = (x, f(x));
                    evals += 1;
                }
            }
        }
    }
    sx.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    (sx[0].0, sx[0].1, evals)
}

#[test]
fn no_signalling_cost_at_dimension_three_off_the_family() {
    let app = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 2.0 };
    let search = sample(0xD3_2026_1127u64);
    let fresh = sample(0xF3E5_2026_1127u64);
    let cglmp = [0.5, 0.25, -0.25];
    let mut failures: Vec<String> = Vec::new();

    let norm = |v: [f64; 3]| -> Vec<f64> { let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt(); v.iter().map(|x| x / n).collect() };
    // Integrator check at CGLMP's offsets, maximal entanglement.
    let pm0 = pairs(&norm([1.0, 1.0, 1.0]), cglmp);
    let t1 = table(&app, &pm0, &search[..300], 1000);
    let t2 = table(&app, &pm0, &search[..300], 2000);
    let mism = t1.iter().zip(&t2).filter(|(a, b)| a != b).count();
    let steps = if mism == 0 { 1000 } else { 2000 };
    println!("integrator: {mism} of 300 configurations change between 1000 and 2000 steps; using {steps}");

    for (name, lam) in [("(1,1,1)", [1.0, 1.0, 1.0]), ("(1,0.792,1)", [1.0, 0.792, 1.0]), ("(1,0.7,0.4)", [1.0, 0.7, 0.4]), ("(1,0.4,0.2)", [1.0, 0.4, 0.2])] {
        let lambda = norm(lam);
        let mut f = |x: [f64; 3]| -> f64 {
            let r = read(&app, &pairs(&lambda, x), &search, steps);
            if r.t2.is_nan() { 1e3 } else { r.cost() }
        };
        let (xr, fr, evals) = nelder_mead3(&mut f, cglmp, 0.1, 30);
        let pc = pairs(&lambda, cglmp);
        let pr = pairs(&lambda, xr);
        let rc = read(&app, &pc, &fresh, steps);
        let rr = read(&app, &pr, &fresh, steps);
        println!("state {name}: {evals} evaluations; refined offsets (alpha_1, beta_0, beta_1) = ({:.4}, {:.4}, {:.4}); search-sample cost {fr:.5}", xr[0], xr[1], xr[2]);
        for (label, r, pm) in [("CGLMP  ", &rc, &pc), ("refined", &rr, &pr)] {
            let iq = quantum_value(pm);
            let resolved = r.t2 > 4.0 * r.spread() + r.bias();
            println!(
                "  fresh, {label}: q = {:.4} -ln q = {:.4}  T2 = {:.4e} (halves {:.2e}, {:.2e}; 4s + b = {:.2e}, {})  cost = {:.4}  share {:.1}%  <I_3> = {:.4} +/- {:.4} (quantum {iq:.4})",
                r.q, -r.q.ln(), r.t2, r.halves.0, r.halves.1, 4.0 * r.spread() + r.bias(), if resolved { "resolved" } else { "not resolved from 0" }, r.cost(), 100.0 * r.t2 / r.cost(), r.mean_i, r.se_i
            );
        }
        if (rc.mean_i - quantum_value(&pc)).abs() > 4.0 * rc.se_i {
            failures.push(format!("(K) trajectories off the quantum value at {name}, CGLMP's offsets"));
        }
        if name == "(1,1,1)" {
            let se = (rc.q * (1.0 - rc.q) / M as f64).sqrt();
            let se1 = (0.657450f64 * 0.342550 / 40000.0).sqrt();
            if (rc.q - 0.657450).abs() > 4.0 * (se * se + se1 * se1).sqrt() {
                failures.push(format!("(K) q at maximal entanglement {:.4} against 0.6575", rc.q));
            }
            if (rc.t2 - 7.723e-3).abs() > 4.0 * (rc.spread() + (8.70e-3 - 6.95e-3)) + rc.bias() {
                failures.push(format!("(K) T2 at maximal entanglement {:.4e} against 7.723e-3", rc.t2));
            }
        }
    }
    // (N) product state.
    let pn = pairs(&[1.0, 0.0, 0.0], cglmp);
    let tn = table(&app, &pn, &fresh[..3000], steps);
    let count = tn.iter().filter(|o| (bell_value(o, D) - 4.0).abs() < 1e-9).count();
    println!("(N) product state: extremal configurations {count} of 3000");
    if count != 0 {
        failures.push("(N) product state produced extremal configurations".into());
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
