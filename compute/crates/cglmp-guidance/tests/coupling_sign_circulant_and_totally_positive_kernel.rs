//! Referee check, item A21 of `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`: the sign of the
//! nonlocal coupling `dv_1/dz_2` of the guidance flow, recomputed in this crate, which shares no code with `bohm-cglmp`
//! (where `papers/flow-structure-above-two` computed it, `bohm-cglmp/tests/monotonicity_above_two.rs`). Here the
//! coupling is a central difference of [`cglmp_guidance::Apparatus::velocity`], not the covariance identity, so the
//! two computations are independent in implementation and in method.
//!
//! # What is checked, and what each claim predicts
//!
//! - **C30** (`claims.md`): with CGLMP amplitudes at setting pair `(a, b) = (1, 1)` (phase `alpha_1 + beta_1 = 1/4`),
//!   the coupling takes both signs at `d = 3` and `d = 4`. The paper's witnesses: `+3.2011` at `z = (-0.100, +0.100)`
//!   and `-0.5211` at `(+2.369, -2.369)`, `t = 0.10`, `d = 3`; extremes `+3.9975` and `-2.2233` at `d = 4`.
//! - **C31**: the kernel `w_kl = exp[-(k - l)^2 / 2]`, `0 <= k, l < 3`, gives a coupling of one sign (non-negative).
//!   Derivation, before the run: every 2x2 minor of this kernel is
//!   `exp[-((k-l)^2 + (k'-l')^2)/2] - exp[-((k-l')^2 + (k'-l)^2)/2]` with `k < k'`, `l < l'`, and
//!   `(k-l')^2 + (k'-l)^2 - (k-l)^2 - (k'-l')^2 = 2 (k' - k)(l' - l) > 0`, so every minor is positive: the kernel is
//!   totally positive of order two. C27 (TP2 implies a non-negative coupling, `papers/flow-structure-above-two`
//!   Eq. (2)) then gives C31 without a measurement. The measurement here checks the two against each other.
//! - **Control at d = 2**: at phase `1/4` the single minor `w_00 w_11 - w_01 w_10` has a sign, and C28 says the
//!   coupling has that sign everywhere. A sign change there convicts the search, not the model.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      c(z, t) = [v_1(z1, z2 + h) - v_1(z1, z2 - h)] / 2h on a 241^2 grid over the populated region
//!                  (|z_j| <= 3 sqrt(D(t)) + (d-1) K t / 2) at t = 0.02 and t = 0.10; its max and min
//!   noise(params): truncation O(h^2 c''') plus roundoff eps |v| / h; measured as max |c_h - c_{h/2}| over the grid,
//!                  h = 1e-4; the eligibility floor is 100 times that measured difference (the paper's rule)
//!   inputs:        sigma = 1, K = 10 (the paper's values); CGLMP Eq. (15) probabilities from src/lib.rs; the
//!                  kernel exp[-(k-l)^2/2] in double precision
//!   independence:  implementation and method (central difference here; covariance identity in bohm-cglmp)
//!   external:      the paper's witness values, four digits; compared to 2e-3 relative (central difference at h = 1e-4
//!                  carries ~1e-8 relative truncation, so the paper's last digit is the limit)
//!   null:          product state w_kl = 1/d^2: the coupling is identically 0, so its max |c| must lie below the floor
//!   null power:    floor ~ 1e-6 against witnesses of order 0.5 to 4
//!   inference:     C30 refuted at d if no point of each sign lies above the floor; C31 refuted if any point lies below
//!                  -floor; the d = 2 control fires if both signs lie above the floor (then the search is wrong).
//! ```
//!
//! # Outcome (`runs/2026-12-02.log`, 0.4 s): `pass`
//!
//! - The paper's d = 3 witnesses are reproduced to four digits: `+3.2011`, `-0.5211`.
//! - C30: both signs at `d = 3` (`+3.2011`, `-0.5212`) and `d = 4` (`+3.9986`, `-2.2244`; the paper's grid gives
//!   `+3.9975`, `-2.2233`), six orders above floors of `2.5e-7` and `7.5e-7`.
//! - C31: the kernel's worst minor is `+0.2325` (unnormalised; `+7.17e-3` after the paper's normalisation), and the
//!   coupling runs from `+0.0056` to `+1.9168`, one sign, as C27 requires.
//! - Control d = 2: one sign (`+0.0087` to `+1.7590`), the minor's. Null: the product state's coupling is 0 to the
//!   floor.
//!
//! # The apparatus scale (second test, `coupling_sign_across_the_apparatus_scale`)
//!
//! `papers/flow-structure-above-two` says the sign structure survives `K` from 1 to 100 and `sigma` from 0.25 to 4.
//! What Eq. (2) fixes: for a TP2 kernel the coupling is non-negative at every `K`, `sigma`, `t` (C27), so the kernel
//! must keep one sign at all four corners; that is the prediction, and its failure would contradict a derivation.
//! For CGLMP's circulant nothing derived fixes the sign pattern at other scales: whether both signs persist is a
//! measurement, reported without a prediction. Same search, floor and criteria as above, at
//! `(K, sigma) = (1, 1), (100, 1), (10, 0.25), (10, 4)`; the populated region scales with `sigma` and `K t`.
//!
//! **Corrected once, before its result was used.** The first version searched at the fixed times `t = 0.02, 0.10`
//! and reported one sign for CGLMP at `(1, 1)` and `(10, 4)` (`runs/2026-12-02.log`). That criterion was ill-formed:
//! those times were chosen for `K = 10, sigma = 1`, where the branches are part-separated at `t = 0.1`
//! (`K t / sigma = 1`); at `(1, 1)` and `(10, 4)` they fall before any separation (`K t / sigma` at most `0.1` and `0.25`),
//! where every branch overlaps and the window, not the flow, fixes the answer. The corrected version searches at
//! the same stage of separation at every scale, `t = tau sigma / K` with `tau = 0.2, 1` (the original times at
//! `K = 10, sigma = 1`). By the scaling of the free flow (`tests/extremal_measure_and_the_separator.rs`), only
//! `K sigma` then matters: `1, 100, 2.5, 40`.
//!
//! Outcome of the corrected version (`runs/2026-12-02.log`, 1.1 s): `pass`. CGLMP's coupling takes both signs at all
//! four corners, d = 3 and d = 4 (e.g. `K sigma = 1`: `+0.228` / `-0.028` at d = 3); the TP2 kernel keeps one sign at
//! all four (smallest `+8.1e-4`), as C27 requires. The first version's output stays as a measurement of its own: at
//! `K t / sigma <= 0.25`, before the branches separate, the circulant's coupling has one sign.

use cglmp_guidance::*;

const H: f64 = 1e-4;

fn coupling(app: &Apparatus, p: &[f64], d: usize, z: [f64; 2], t: f64, h: f64) -> f64 {
    let logp: Vec<f64> = p.iter().map(|x| if *x > 0.0 { x.ln() } else { f64::NEG_INFINITY }).collect();
    let up = app.velocity([z[0], z[1] + h], t, p, d, &logp)[0];
    let dn = app.velocity([z[0], z[1] - h], t, p, d, &logp)[0];
    (up - dn) / (2.0 * h)
}

/// (max, argmax, min, argmin, max |c_h - c_{h/2}|) over the grid at both times.
fn search(app: &Apparatus, p: &[f64], d: usize) -> (f64, [f64; 3], f64, [f64; 3], f64) {
    search_at(app, p, d, &[0.02, 0.10])
}

fn search_at(app: &Apparatus, p: &[f64], d: usize, times: &[f64]) -> (f64, [f64; 3], f64, [f64; 3], f64) {
    let n = 241;
    let (mut hi, mut lo, mut noise) = (f64::NEG_INFINITY, f64::INFINITY, 0.0f64);
    let (mut at_hi, mut at_lo) = ([0.0; 3], [0.0; 3]);
    for &t in times {
        let dd = app.sigma * app.sigma + t * t / (4.0 * app.sigma * app.sigma);
        let span = 3.0 * dd.sqrt() + (d as f64 - 1.0) / 2.0 * app.impulse * t;
        for i in 0..n {
            for j in 0..n {
                let z = [-span + 2.0 * span * i as f64 / (n - 1) as f64, -span + 2.0 * span * j as f64 / (n - 1) as f64];
                let c = coupling(app, p, d, z, t, H);
                noise = noise.max((c - coupling(app, p, d, z, t, H / 2.0)).abs());
                if c > hi {
                    hi = c;
                    at_hi = [z[0], z[1], t];
                }
                if c < lo {
                    lo = c;
                    at_lo = [z[0], z[1], t];
                }
            }
        }
    }
    (hi, at_hi, lo, at_lo, noise)
}

fn worst_minor(w: &[f64], d: usize) -> f64 {
    let mut worst = f64::INFINITY;
    for k in 0..d {
        for kp in (k + 1)..d {
            for l in 0..d {
                for lp in (l + 1)..d {
                    worst = worst.min(w[k * d + l] * w[kp * d + lp] - w[k * d + lp] * w[kp * d + l]);
                }
            }
        }
    }
    worst
}

#[test]
fn coupling_sign_circulant_and_totally_positive_kernel() {
    let app = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 2.0 };
    let mut fails: Vec<String> = Vec::new();

    // Witness points of the paper, d = 3, t = 0.10.
    let p3 = joint_probabilities(3, 0, 0);
    let w_plus = coupling(&app, &p3, 3, [-0.100, 0.100], 0.10, H);
    let w_minus = coupling(&app, &p3, 3, [2.369, -2.369], 0.10, H);
    println!("d = 3 witnesses: c(-0.100, +0.100) = {w_plus:+.4} (paper +3.2011); c(+2.369, -2.369) = {w_minus:+.4} (paper -0.5211)");
    if (w_plus - 3.2011).abs() > 2e-3 * 3.2011 || (w_minus + 0.5211).abs() > 2e-3 * 0.5211 {
        fails.push("d = 3 witness values differ from the paper beyond 2e-3 relative".into());
    }

    let cases: Vec<(&str, usize, Vec<f64>, i8)> = vec![
        ("d = 2, CGLMP, phase 1/4 (control)", 2, joint_probabilities(2, 0, 0), 0),
        ("d = 3, CGLMP, phase 1/4 (C30)", 3, joint_probabilities(3, 0, 0), 2),
        ("d = 4, CGLMP, phase 1/4 (C30)", 4, joint_probabilities(4, 0, 0), 2),
        ("d = 3, kernel exp[-(k-l)^2/2] (C31)", 3, (0..9).map(|i| (-(((i / 3) as f64 - (i % 3) as f64).powi(2)) / 2.0).exp()).collect(), 1),
        ("d = 3, product state (null)", 3, vec![1.0 / 9.0; 9], -1),
    ];
    for (name, d, p, expect) in cases {
        let (hi, ahi, lo, alo, noise) = search(&app, &p, d);
        let floor = 100.0 * noise;
        let minor = worst_minor(&p, d);
        println!(
            "{name}: worst minor {minor:+.3e}; max {hi:+.4} at z = ({:+.3}, {:+.3}), t = {:.2}; min {lo:+.4} at z = ({:+.3}, {:+.3}), t = {:.2}; floor {floor:.1e}",
            ahi[0], ahi[1], ahi[2], alo[0], alo[1], alo[2]
        );
        let both = hi > floor && lo < -floor;
        match expect {
            0 => {
                // d = 2: one sign, the sign of the single minor.
                if both {
                    fails.push(format!("{name}: both signs at d = 2: the search is wrong"));
                }
                let sign_ok = if minor >= 0.0 { lo >= -floor } else { hi <= floor };
                if !sign_ok {
                    fails.push(format!("{name}: the coupling's sign is not the minor's"));
                }
            }
            2 => {
                if !both {
                    fails.push(format!("{name}: one sign only (C30 refuted)"));
                }
            }
            1 => {
                if minor <= 0.0 {
                    fails.push(format!("{name}: kernel not TP2 (derivation contradicted)"));
                }
                if lo < -floor {
                    fails.push(format!("{name}: negative coupling above the floor (C31 refuted)"));
                }
            }
            _ => {
                if hi.abs().max(lo.abs()) > floor.max(1e-9) {
                    fails.push(format!("{name}: product state shows a coupling"));
                }
            }
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("; "));
}

#[test]
fn coupling_sign_across_the_apparatus_scale() {
    let mut fails: Vec<String> = Vec::new();
    let kernel: Vec<f64> = (0..9).map(|i| (-(((i / 3) as f64 - (i % 3) as f64).powi(2)) / 2.0).exp()).collect();
    for (k, sigma) in [(1.0f64, 1.0f64), (100.0, 1.0), (10.0, 0.25), (10.0, 4.0)] {
        let app = Apparatus { sigma, impulse: k, t_end: 2.0 };
        for (name, d, p, tp2) in [
            ("d = 3, CGLMP", 3usize, joint_probabilities(3, 0, 0), false),
            ("d = 4, CGLMP", 4, joint_probabilities(4, 0, 0), false),
            ("d = 3, kernel exp[-(k-l)^2/2]", 3, kernel.clone(), true),
        ] {
            let times = [0.2 * sigma / k, sigma / k];
            let (hi, _, lo, _, noise) = search_at(&app, &p, d, &times);
            let floor = 100.0 * noise;
            let both = hi > floor && lo < -floor;
            println!("K = {k}, sigma = {sigma}, t = {:.4} and {:.4}, {name}: max {hi:+.4e}, min {lo:+.4e}, floor {floor:.1e}: {}", times[0], times[1], if both { "both signs" } else { "one sign" });
            if tp2 && lo < -floor {
                fails.push(format!("K = {k}, sigma = {sigma}: TP2 kernel negative above the floor (contradicts C27)"));
            }
        }
    }
    assert!(fails.is_empty(), "{}", fails.join("; "));
}
