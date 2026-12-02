//! The no-signalling solver's feasibility residual at the d = 2 arrangements the paper `papers/no-signalling-cost-away-from-maximal-entanglement` reports (its Table II), on the same fresh sample: item B2 of `review/2026-11-27-referee-check-of-the-no-signalling-cost-paper.md`, where the residual
//! was not printed by `tests/settings_minimising_the_no_signalling_cost_off_the_grid.rs`.
//!
//! The solver minimises `KL(sigma || p_E)` over no-signalling `sigma` through the convex dual. If the primal point the
//! dual returns satisfies the constraints, weak duality makes it the minimum, so the largest constraint violation (the
//! residual) certifies the value. The helpers below are copied verbatim from the off-grid test, with the residual
//! returned as well; the sample is that test's fresh sample (same generator, same seed). The angles are the refined
//! ones as the run log printed them, to 0.01 degree.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      residual = max over constraints |E_sigma*[g]|; T2 at each reported arrangement
//!   noise(params): residual at the Newton stopping tolerance (1e-12 on the gradient) or below; T2 against the reported
//!                  value moves only through the 0.01-degree rounding of the angles
//!   inputs:        fresh sample seed 0xF2E5_2026_1127, M = 10000; angles and classes from
//!                  runs/2026-11-27-settings-minimising-the-no-signalling-cost-off-the-grid-full.log
//!   independence:  none in the solver (the same code); the check is the certificate, not a second method
//!   external:      the reported T2 and its half-split spread, from that log
//!   null:          the singlet, where T2 is zero exactly: its reported 5.4e-5 must be reproduced within its spread
//!   null power:    --
//!   inference:     residual > 1e-10: the reported T2 is not certified as the minimum
//! Criteria: residual <= 1e-10 at every arrangement; |T2 - T2_reported| <= half-split spread of the report.
//! ```

use stern_gerlach_guidance::*;

const K: f64 = 10.0;
const T_END: f64 = 2.0;
const STEPS: usize = 1000;
const M: usize = 10_000;
const THREADS: usize = 6;

fn overlaps(s: f64, t: f64) -> (f64, f64) {
    if s > 0.0 { ((t / 2.0).cos(), (t / 2.0).sin()) } else { (-(t / 2.0).sin(), (t / 2.0).cos()) }
}

fn weights(a: f64, ta: f64, tb: f64) -> [f64; 4] {
    let mut w = [0.0; 4];
    for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
        let (a_up, a_dn) = overlaps(s1, ta);
        let (b_up, b_dn) = overlaps(s2, tb);
        let c = a.cos() * a_up * b_dn - a.sin() * a_dn * b_up;
        w[i] = c * c;
    }
    w
}

fn weight_of(w: &[f64; 4], s1: f64, s2: f64) -> f64 {
    w[BRANCHES.iter().position(|&(x, y)| x == s1 && y == s2).unwrap()]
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

/// Alice's and Bob's outcomes (true = +1) at the four pairs `00, 01, 10, 11` for every configuration.
fn outcome_table(model: &Model, a: f64, ang: [f64; 4], zs: &[[f64; 2]]) -> Vec<[(bool, bool); 4]> {
    let pairs = [(ang[0], ang[2]), (ang[0], ang[3]), (ang[1], ang[2]), (ang[1], ang[3])];
    let ws: Vec<[f64; 4]> = pairs.iter().map(|&(x, y)| weights(a, x, y)).collect();
    let chunk = (zs.len() + THREADS - 1) / THREADS;
    std::thread::scope(|s| {
        let hs: Vec<_> = zs
            .chunks(chunk)
            .map(|c| {
                let ws = &ws;
                s.spawn(move || {
                    c.iter()
                        .map(|&z0| {
                            let mut o = [(false, false); 4];
                            for (k, w) in ws.iter().enumerate() {
                                let zt = integrate_rk4(|z, t| model.velocity_with_weights(z, t, |s1, s2| weight_of(w, s1, s2)), z0, T_END, STEPS, |_, _| {});
                                o[k] = (zt[0] > 0.0, zt[1] > 0.0);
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

fn projection(counts: &[(usize, f64)], sgn: [f64; 4]) -> (f64, f64) {
    let total: f64 = counts.iter().map(|c| c.1).sum();
    let w: Vec<f64> = counts.iter().map(|c| c.1 / total).collect();
    let ind = |x: f64| if x > 0.0 { 1.0 } else { 0.0 };
    let g: Vec<[f64; 4]> = counts
        .iter()
        .map(|&(pat, _)| {
            let a: Vec<f64> = (0..4).map(|b| if pat >> b & 1 == 1 { 1.0 } else { -1.0 }).collect();
            let bb: Vec<f64> = (0..4).map(|i| sgn[i] * a[i]).collect();
            [ind(a[0]) - ind(a[1]), ind(a[2]) - ind(a[3]), ind(bb[0]) - ind(bb[2]), ind(bb[1]) - ind(bb[3])]
        })
        .collect();
    let eval = |lam: &[f64; 4]| -> (f64, [f64; 4], Vec<f64>) {
        let e: Vec<f64> = g.iter().map(|gp| (0..4).map(|j| gp[j] * lam[j]).sum()).collect();
        let mx = e.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let q: Vec<f64> = w.iter().zip(&e).map(|(wi, ei)| wi * (ei - mx).exp()).collect();
        let z: f64 = q.iter().sum();
        let qn: Vec<f64> = q.iter().map(|x| x / z).collect();
        let mut grad = [0.0; 4];
        for (qi, gp) in qn.iter().zip(&g) {
            for j in 0..4 {
                grad[j] += qi * gp[j];
            }
        }
        (z.ln() + mx, grad, qn)
    };
    let mut lam = [0.0; 4];
    for _ in 0..200 {
        let (f, grad, qn) = eval(&lam);
        if grad.iter().map(|x| x.abs()).fold(0.0, f64::max) < 1e-12 {
            break;
        }
        let mut a = [[0.0; 4]; 4];
        for (qi, gp) in qn.iter().zip(&g) {
            for i in 0..4 {
                for j in 0..4 {
                    a[i][j] += qi * (gp[i] - grad[i]) * (gp[j] - grad[j]);
                }
            }
        }
        for i in 0..4 {
            a[i][i] += 1e-12;
        }
        let mut b = [-grad[0], -grad[1], -grad[2], -grad[3]];
        for c in 0..4 {
            let piv = (c..4).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap()).unwrap();
            a.swap(c, piv);
            b.swap(c, piv);
            for r in c + 1..4 {
                let m = a[r][c] / a[c][c];
                for k in c..4 {
                    a[r][k] -= m * a[c][k];
                }
                b[r] -= m * b[c];
            }
        }
        let mut step = [0.0; 4];
        for c in (0..4).rev() {
            let mut s = b[c];
            for k in c + 1..4 {
                s -= a[c][k] * step[k];
            }
            step[c] = s / a[c][c];
        }
        let dec: f64 = (0..4).map(|j| -grad[j] * step[j]).sum();
        let mut alpha = 1.0;
        loop {
            let trial = [lam[0] + alpha * step[0], lam[1] + alpha * step[1], lam[2] + alpha * step[2], lam[3] + alpha * step[3]];
            if eval(&trial).0 <= f - 1e-4 * alpha * dec || alpha < 1e-10 {
                lam = trial;
                break;
            }
            alpha *= 0.5;
        }
    }
    let (f, grad, _) = eval(&lam);
    (-f, grad.iter().map(|x| x.abs()).fold(0.0, f64::max))
}

/// `(q, T2)` of the class on a slice of the table.
fn class_cost(table: &[[(bool, bool); 4]], plus: bool) -> (f64, f64, f64) {
    let sgn = if plus { [1.0, 1.0, 1.0, -1.0] } else { [-1.0, -1.0, -1.0, 1.0] };
    let mut counts = [0.0f64; 16];
    let mut n = 0usize;
    for o in table {
        let p: Vec<f64> = o.iter().map(|&(x, y)| if x == y { 1.0 } else { -1.0 }).collect();
        if (0..4).all(|k| p[k] == sgn[k]) {
            n += 1;
            let pat = (0..4).fold(0usize, |acc, k| acc | ((o[k].0 as usize) << k));
            counts[pat] += 1.0;
        }
    }
    let q = n as f64 / table.len() as f64;
    if n < 20 {
        return (q, f64::NAN, f64::NAN);
    }
    let pats: Vec<(usize, f64)> = counts.iter().enumerate().filter(|(_, c)| **c > 0.0).map(|(i, c)| (i, *c)).collect();
    let (t2, res) = projection(&pats, sgn);
    (q, t2, res)
}


#[test]
fn feasibility_residual_at_the_reported_two_outcome_arrangements() {
    let model = Model { sigma: 1.0, k: K };
    let fresh = sample(0xF2E5_2026_1127u64);
    let deg = std::f64::consts::PI / 180.0;
    // (a, angles in degrees, class w = +4, reported T2, reported halves)
    let reported: [(f64, [f64; 4], bool, f64, (f64, f64)); 4] = [
        (std::f64::consts::FRAC_PI_4, [3.36, 114.29, 58.85, 307.9], false, 5.3891e-5, (1.07e-4, 6.04e-4)),
        (0.6, [29.88, 283.43, 334.28, 79.09], false, 4.3486e-2, (4.65e-2, 4.14e-2)),
        (0.4, [20.24, 286.09, 329.95, 61.33], false, 1.3787e-1, (1.53e-1, 1.26e-1)),
        (0.2, [43.75, 315.44, 179.8, 240.57], true, 4.5888e-1, (4.65e-1, 4.53e-1)),
    ];
    let mut failures = Vec::new();
    for (a, ang, plus, t2_rep, halves) in reported {
        let t = outcome_table(&model, a, ang.map(|d| d * deg), &fresh);
        let (q, t2, res) = class_cost(&t, plus);
        let spread = (halves.0 - halves.1).abs();
        println!("a = {a:.4}: q = {q:.4}, T2 = {t2:.4e} (reported {t2_rep:.4e}, spread {spread:.1e}), residual {res:.2e}");
        if !(res <= 1e-10) {
            failures.push(format!("residual {res:.2e} at a = {a}"));
        }
        if (t2 - t2_rep).abs() > spread {
            failures.push(format!("T2 {t2:.4e} against reported {t2_rep:.4e} at a = {a}"));
        }
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
