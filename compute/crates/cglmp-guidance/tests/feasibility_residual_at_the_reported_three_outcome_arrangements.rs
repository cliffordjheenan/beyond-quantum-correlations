//! The no-signalling solver's feasibility residual at the d = 3 arrangements the paper `papers/no-signalling-cost-away-from-maximal-entanglement` reports (its Table III), on the same fresh sample: item B2 of `review/2026-11-27-referee-check-of-the-no-signalling-cost-paper.md`, where the residual
//! was not printed by `tests/no_signalling_cost_at_dimension_three_off_the_family.rs`.
//!
//! `cglmp_guidance::no_signalling_projection` returns the dual's primal point's largest constraint violation; if it is
//! at roundoff, weak duality certifies the value as the minimum. The helpers are copied verbatim from the d = 3 test,
//! with the residual returned; the sample is its fresh sample (same generator, same seed). Refined offsets are as the
//! run log printed them, to four decimals.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      residual; T2 at CGLMP's offsets and at the refined offsets, four states
//!   noise(params): residual at the Newton tolerance (1e-13 on the gradient) or below; T2 moves only through the
//!                  four-decimal rounding of the refined offsets
//!   inputs:        fresh sample seed 0xF3E5_2026_1127, M = 6000, RK4 1000 steps (as that run used); offsets and reported
//!                  values from runs/2026-11-27-no-signalling-cost-at-dimension-three-off-the-family-full.log
//!   independence:  none in the solver; the check is the certificate
//!   external:      the reported T2 and half-split spreads
//!   null:          --
//!   null power:    --
//!   inference:     residual > 1e-10: the reported T2 is not certified as the minimum
//! Criteria: residual <= 1e-10 at all eight arrangements; |T2 - T2_reported| <= half-split spread of the report.
//! ```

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

#[allow(dead_code)]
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

fn t2_of(t: &[Outcomes]) -> (usize, f64, f64) {
    let mut counts: std::collections::BTreeMap<[usize; 4], f64> = Default::default();
    let mut n = 0;
    for o in t {
        if (bell_value(o, D) - 4.0).abs() < 1e-9 {
            n += 1;
            *counts.entry([o[0][0].0, o[0][1].0, o[1][0].0, o[1][1].0]).or_insert(0.0) += 1.0;
        }
    }
    if n < 20 {
        return (n, f64::NAN, f64::NAN);
    }
    let pats: Vec<([usize; 4], f64)> = counts.into_iter().collect();
    let (kl, res) = no_signalling_projection(&pats, D);
    (n, kl, res)
}


#[test]
fn feasibility_residual_at_the_reported_three_outcome_arrangements() {
    let app = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 2.0 };
    let fresh = sample(0xF3E5_2026_1127u64);
    let norm = |v: [f64; 3]| -> Vec<f64> { let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt(); v.iter().map(|x| x / n).collect() };
    let cglmp = [0.5, 0.25, -0.25];
    // (state, offsets, reported T2, reported halves)
    let reported: [([f64; 3], [f64; 3], f64, (f64, f64)); 8] = [
        ([1.0, 1.0, 1.0], cglmp, 1.3140e-2, (1.34e-2, 1.30e-2)),
        ([1.0, 1.0, 1.0], [0.5969, 0.3174, -0.2832], 1.3254e-2, (1.55e-2, 1.15e-2)),
        ([1.0, 0.792, 1.0], cglmp, 2.0006e-2, (1.87e-2, 2.19e-2)),
        ([1.0, 0.792, 1.0], [0.6244, 0.3148, -0.3135], 1.9098e-2, (2.08e-2, 1.79e-2)),
        ([1.0, 0.7, 0.4], cglmp, 4.0509e-2, (3.77e-2, 4.46e-2)),
        ([1.0, 0.7, 0.4], [0.5645, 0.3161, -0.2496], 2.5812e-2, (2.26e-2, 3.00e-2)),
        ([1.0, 0.4, 0.2], cglmp, 2.2534e-1, (2.45e-1, 2.07e-1)),
        ([1.0, 0.4, 0.2], [0.5739, 0.3125, -0.2620], 1.7549e-1, (2.03e-1, 1.54e-1)),
    ];
    let mut failures = Vec::new();
    for (lam, off, t2_rep, halves) in reported {
        let t = table(&app, &pairs(&norm(lam), off), &fresh, 1000);
        let (n, t2, res) = t2_of(&t);
        let spread = (halves.0 - halves.1).abs();
        println!("state {lam:?}, offsets {off:?}: n = {n}, T2 = {t2:.4e} (reported {t2_rep:.4e}, spread {spread:.1e}), residual {res:.2e}");
        if !(res <= 1e-10) {
            failures.push(format!("residual {res:.2e} at {lam:?}, {off:?}"));
        }
        if (t2 - t2_rep).abs() > spread {
            failures.push(format!("T2 {t2:.4e} against reported {t2_rep:.4e} at {lam:?}, {off:?}"));
        }
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
