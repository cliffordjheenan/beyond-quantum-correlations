//! The grid minima of `tests/settings_minimising_the_no_signalling_cost.rs` refined off the grid by a local continuous
//! search: does "at the cost-minimising settings the no-signalling term stays" (C33, over a 15-degree grid) hold when
//! the settings are free? The criteria below were declared before the run.
//!
//! # Method
//!
//! State `cos a |+z,-z> - sin a |-z,+z>`, spin along directions in the x-z plane, weights and outcome rule as in the
//! `tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs` and `tests/settings_minimising_the_no_signalling_cost.rs`. From the grid minimum of each state, Nelder-Mead minimises the total cost `-ln q + T2` over
//! the four angles `(a_0, a_1; b_0, b_1)`, the class (`w = -4` or `+4`) kept from the grid minimum. Initial simplex
//! steps of 7.5 degrees, at most 60 evaluations, stop under 0.3 degrees. Every evaluation uses the same `M = 10000`
//! configurations (common random numbers). The refined arrangement and the grid minimum are then both evaluated on a
//! fresh independent sample of `M = 10000`, because a minimum found on one sample is biased low on that sample.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (C) fresh-sample total cost at the refined singlet arrangement, against ln(3 sqrt 3/4) = 0.261624
//!                  (C6, the continuum minimum); (R) fresh-sample |cost_ref - cost_grid| and |T2_ref - T2_grid| at
//!                  a = 0.6, 0.4, 0.2; (P) fresh-sample T2_ref against 10 F
//!   noise(params): SE = sqrt((1 - q)/(q M)) for -ln q, M = 10000; s = half-split spread of T2 on the fresh sample;
//!                  F = 2.9e-3, the floor measured in runs/2026-11-27-settings-minimising-the-no-signalling-cost-full.log
//!   inputs:        sigma = 1, k = 10, T = 2, RK4 1000 steps (no outcome change against 2000 in `tests/settings_minimising_the_no_signalling_cost.rs`);
//!                  grid minima from that log, in degrees: singlet (0, 120; 60, 300) w = -4; a = 0.6 (30, 285; 330, 75)
//!                  w = -4; a = 0.4 (15, 285; 330, 60) w = -4; a = 0.2 (45, 315; 180, 240) w = +4
//!   independence:  fresh sample against the search sample; C against a closed form
//!   external:      none
//!   null:          at the singlet T2 = 0 at every arrangement (C25): its fresh-sample T2 must sit within F
//!   null power:    F against T2 values of 0.04 to 0.4 off the singlet
//!   inference:     (C) fails: the search does not reach the continuum minimum where it is known. (R) fails: the
//!                  refinement moved beyond the grid's resolution, so C33's numbers are restated off the grid. (P) fails
//!                  at some a: off the grid, settings minimising the total cost can make the term vanish
//! Criteria: (C) |cost - 0.261624| <= 4 SE + F. (R) |dcost| <= 4 SE + F, |dT2| <= 4 s + F. (P) T2_ref > 10 F.
//! ```
//!
//! # Outcome, 2026-11-27 (`runs/2026-11-27-settings-minimising-the-no-signalling-cost-off-the-grid-full.log`)
//!
//! All criteria `pass`. Fresh-sample values (`M = 10000`):
//!
//! | a | refined angles (deg) | cost, grid -> refined | T2 at refined (half-split) | (R) | (P) T2 > 10 F |
//! |---|---|---|---|---|---|
//! | pi/4 | 3.4, 114.3; 58.9, 307.9 | 0.2896 -> 0.2636 +/- 0.0055 | 5e-5 | (C) +0.0020 from ln(3 sqrt 3/4) | null within F |
//! | 0.6 | 29.9, 283.4; 334.3, 79.1 | 0.5794 -> 0.5597 +/- 0.0082 | 0.0435 (0.047, 0.041) | pass | 0.0435 |
//! | 0.4 | 20.2, 286.1; 330.0, 61.3 | 1.1793 -> 1.1651 +/- 0.0134 | 0.1379 (0.153, 0.126) | pass | 0.1379 |
//! | 0.2 | 43.8, 315.4; 179.8, 240.6 | 2.3350 -> 2.3349 +/- 0.0235 | 0.4589 (0.465, 0.453) | pass | 0.4589 |
//!
//! At the singlet the search found the continuum optimum. Three setting differences of `55.5` degrees against the
//! closed form's `54.74`, and the fourth at `193.6`, the same cosine as `3 x 54.74 = 164.2`. The search-sample cost
//! there, `0.2580`, lies below the closed form: the bias a minimum on its own sample carries, which the fresh sample
//! removes.
//!
//! **A correction to C33's numbers, found by this run.** The grid minima of `tests/settings_minimising_the_no_signalling_cost.rs` were minima over about 300,000
//! arrangements on one sample, so they carry the same selection bias. At the same arrangements the fresh sample gives
//! total costs `0.579, 1.179, 2.335`, against C33's `0.550, 1.137, 2.273`. It gives `T2 = 0.057, 0.123, 0.458`, against
//! `0.040, 0.105, 0.422`. C33's qualitative statement stands; its numbers are biased low by 3 to 4 SE.

use stern_gerlach_guidance::*;

const K: f64 = 10.0;
const T_END: f64 = 2.0;
const STEPS: usize = 1000;
const M: usize = 10_000;
const THREADS: usize = 6;
const FLOOR: f64 = 2.9e-3;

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

fn projection(counts: &[(usize, f64)], sgn: [f64; 4]) -> f64 {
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
    -eval(&lam).0
}

/// `(q, T2)` of the class on a slice of the table.
fn class_cost(table: &[[(bool, bool); 4]], plus: bool) -> (f64, f64) {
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
        return (q, f64::NAN);
    }
    let pats: Vec<(usize, f64)> = counts.iter().enumerate().filter(|(_, c)| **c > 0.0).map(|(i, c)| (i, *c)).collect();
    (q, projection(&pats, sgn))
}

struct Reading {
    q: f64,
    t2: f64,
    t2_halves: (f64, f64),
}

impl Reading {
    fn cost(&self) -> f64 {
        -self.q.ln() + self.t2
    }
    fn se(&self) -> f64 {
        ((1.0 - self.q) / (self.q * M as f64)).sqrt()
    }
}

fn read(model: &Model, a: f64, ang: [f64; 4], plus: bool, zs: &[[f64; 2]]) -> Reading {
    let t = outcome_table(model, a, ang, zs);
    let (q, t2) = class_cost(&t, plus);
    let (_, ta) = class_cost(&t[..M / 2], plus);
    let (_, tb) = class_cost(&t[M / 2..], plus);
    Reading { q, t2, t2_halves: (ta, tb) }
}

fn nelder_mead(f: &mut dyn FnMut([f64; 4]) -> f64, x0: [f64; 4], step: f64, max_evals: usize, tol: f64) -> ([f64; 4], f64, usize) {
    let mut simplex: Vec<([f64; 4], f64)> = Vec::new();
    let v0 = f(x0);
    simplex.push((x0, v0));
    for i in 0..4 {
        let mut x = x0;
        x[i] += step;
        simplex.push((x, f(x)));
    }
    let mut evals = 5;
    while evals < max_evals {
        simplex.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        let size = simplex[1..].iter().map(|(x, _)| (0..4).map(|i| (x[i] - simplex[0].0[i]).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
        if size < tol {
            break;
        }
        let mut c = [0.0; 4];
        for (x, _) in &simplex[..4] {
            for i in 0..4 {
                c[i] += x[i] / 4.0;
            }
        }
        let worst = simplex[4];
        let pt = |t: f64| -> [f64; 4] { let mut y = [0.0; 4]; for i in 0..4 { y[i] = c[i] + t * (worst.0[i] - c[i]); } y };
        let xr = pt(-1.0);
        let fr = f(xr);
        evals += 1;
        if fr < simplex[0].1 {
            let xe = pt(-2.0);
            let fe = f(xe);
            evals += 1;
            simplex[4] = if fe < fr { (xe, fe) } else { (xr, fr) };
        } else if fr < simplex[3].1 {
            simplex[4] = (xr, fr);
        } else {
            let xc = if fr < worst.1 { pt(-0.5) } else { pt(0.5) };
            let fc = f(xc);
            evals += 1;
            if fc < worst.1.min(fr) {
                simplex[4] = (xc, fc);
            } else {
                let best = simplex[0].0;
                for k in 1..5 {
                    let mut x = simplex[k].0;
                    for i in 0..4 {
                        x[i] = best[i] + 0.5 * (x[i] - best[i]);
                    }
                    simplex[k] = (x, f(x));
                    evals += 1;
                }
            }
        }
    }
    simplex.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
    (simplex[0].0, simplex[0].1, evals)
}

#[test]
fn settings_minimising_the_no_signalling_cost_off_the_grid() {
    let model = Model { sigma: 1.0, k: K };
    let search = sample(0x5E7_2026_1127u64); // the sample of `tests/settings_minimising_the_no_signalling_cost.rs`
    let fresh = sample(0xF2E5_2026_1127u64);
    let deg = std::f64::consts::PI / 180.0;
    let starts: [(f64, [f64; 4], bool); 4] = [
        (std::f64::consts::FRAC_PI_4, [0.0, 120.0, 60.0, 300.0], false),
        (0.6, [30.0, 285.0, 330.0, 75.0], false),
        (0.4, [15.0, 285.0, 330.0, 60.0], false),
        (0.2, [45.0, 315.0, 180.0, 240.0], true),
    ];
    let mut failures: Vec<String> = Vec::new();
    for &(a, start_deg, plus) in &starts {
        let x0 = start_deg.map(|d| d * deg);
        let mut f = |x: [f64; 4]| -> f64 {
            let r = read(&model, a, x, plus, &search);
            if r.t2.is_nan() { 1e3 } else { r.cost() }
        };
        let (xr, fr, evals) = nelder_mead(&mut f, x0, 7.5 * deg, 60, 0.3 * deg);
        let grid_fresh = read(&model, a, x0, plus, &fresh);
        let ref_fresh = read(&model, a, xr, plus, &fresh);
        let xr_deg = xr.map(|v| (v / deg).rem_euclid(360.0));
        println!("a = {a:.4} ({}): {evals} evaluations; refined angles (deg) {:?}; search-sample cost {fr:.5}", if plus { "w=+4" } else { "w=-4" }, xr_deg.map(|v| (v * 100.0).round() / 100.0));
        for (name, r) in [("grid    ", &grid_fresh), ("refined ", &ref_fresh)] {
            println!("  fresh sample, {name}: q = {:.4} +/- {:.4}, -ln q = {:.5}, T2 = {:.4e} (halves {:.2e}, {:.2e}), cost = {:.5} +/- {:.5}", r.q, (r.q * (1.0 - r.q) / M as f64).sqrt(), -r.q.ln(), r.t2, r.t2_halves.0, r.t2_halves.1, r.cost(), r.se());
        }
        let singlet = (a - std::f64::consts::FRAC_PI_4).abs() < 1e-12;
        if singlet {
            let target = (3.0 * 3f64.sqrt() / 4.0).ln();
            let dev = ref_fresh.cost() - target;
            println!("  (C) refined cost - ln(3 sqrt 3/4) = {dev:+.5}, tolerance {:.5}; null: T2 = {:.2e} against F = {FLOOR}", 4.0 * ref_fresh.se() + FLOOR, ref_fresh.t2);
            if dev.abs() > 4.0 * ref_fresh.se() + FLOOR {
                failures.push(format!("(C) singlet refined cost {:.5} against {target:.5}", ref_fresh.cost()));
            }
            if ref_fresh.t2 > FLOOR {
                failures.push("(null) singlet T2 above F".into());
            }
        } else {
            let dc = (ref_fresh.cost() - grid_fresh.cost()).abs();
            let dt = (ref_fresh.t2 - grid_fresh.t2).abs();
            let s = (ref_fresh.t2_halves.0 - ref_fresh.t2_halves.1).abs().max((grid_fresh.t2_halves.0 - grid_fresh.t2_halves.1).abs());
            println!("  (R) |dcost| = {dc:.5} against {:.5}; |dT2| = {dt:.5} against {:.5}. (P) T2_ref = {:.4} against 10 F = {:.4}", 4.0 * ref_fresh.se() + FLOOR, 4.0 * s + FLOOR, ref_fresh.t2, 10.0 * FLOOR);
            if dc > 4.0 * ref_fresh.se() + FLOOR {
                failures.push(format!("(R) cost moved beyond the grid's resolution at a = {a}"));
            }
            if dt > 4.0 * s + FLOOR {
                failures.push(format!("(R) T2 moved beyond the grid's resolution at a = {a}"));
            }
            if !(ref_fresh.t2 > 10.0 * FLOOR) {
                failures.push(format!("(P) T2 at the refined minimum within 10 F at a = {a}"));
            }
        }
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
