//! Numerical check, with new code, of three results of `papers/guidance-order-structure`: the Möbius dependence of
//! the guidance velocity on `tau = tan^2(theta/2)` (C19), the sign `-cos theta` of both off-diagonal Jacobian entries
//! (C21), and the exact decoupling at `theta = pi/2` (C22). The algebra is proved in Lean,
//! `compute/lean/Study/GuidanceAlgebra.lean`; this file checks the implemented velocity (`src/lib.rs`, the
//! four-branch average) against those statements, independently of the earlier crate `bohm-chsh`.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (M) r_M = max |v(tau_test) - Mobius fit from three tau| / max|v|, over 300 (z, t, component)
//!                  (S) n_S = number of eligible (z, t, theta) points where sign(dv1/dz2) or sign(dv2/dz1) differs from
//!                      sign(-cos theta); eligible: |central difference| > 100 * |D_h - D_{h/2}| and > 1e-9
//!                  (D) r_D = spread of v_1 over z_2 in [-8, 8] at fixed (z_1, t), theta = pi/2, over max |v_1|
//!   noise(params): (M) eps * kappa, kappa = conditioning of the 3x3 fit, ~1e3 -> ~1e-12.
//!                  (S) central difference at h = 1e-4: eps |v| / h ~ 1e-10 roundoff plus O(h^2 v''') truncation,
//!                      estimated per point by |D_h - D_{h/2}|.  (D) eps * k * (count of operations) ~ 1e-15.
//!   inputs:        sigma = 1, k = 10; t in {0.1, 0.25, 1, 2}; theta on a 15-angle ladder in (0, pi) excluding pi/2;
//!                  z on a 41 x 41 grid in [-8, 8]^2
//!   independence:  implementation (finite differences of the implemented field) against derivation (Lean)
//!   external:      none
//!   null:          (M) weights sin^4 / cos^4 (not affine in c): r_M must be O(1e-2) or larger.
//!                  (S) at theta = pi/2 the off-diagonal entries vanish identically: |dv1/dz2| below its noise.
//!                  (D) theta = pi/2 + 0.05: spread O(1).
//!   null power:    O(1) against roundoff
//!   inference:     (M) r_M > 1e-8: the field is not Mobius in tau. (S) n_S > 0: the Metzler sign fails somewhere.
//!                  (D) r_D > 1e-12: no exact decoupling.
//! ```
//!
//! # Criterion (M) corrected once, 2026-11-27 (both versions on the record, `runs/2026-11-27.log`)
//!
//! First run: `r_M = 386`, and the null `731`: both fired, so the check could not tell a Mobius field from a non-Mobius
//! one. Audit: wrong scale. Where the field hardly depends on `tau` (deep inside one branch packet `v` is that
//! branch's velocity for every weight), the three-point system `A tau + B - C tau v = v` is singular and Cramer's rule
//! returns noise; the pre-run block's `kappa ~ 1e3` was an estimate, not a measurement. Corrected criterion: (M) is
//! evaluated only at points where the fit is determined, i.e. `|det| / (product of row norms) > 1e-6` and the
//! field varies over the fit range by more than `1e-3` of its scale; the count of such points is reported and must
//! exceed 100; the null is evaluated on the same points. Thresholds unchanged.
//!
//! # Outcome, 2026-11-27: (M) `fail` on the method; (S) and (D) `pass`
//!
//! Second run: 72 determined points, below the 100 required, so (M) fails on its count clause and is not corrected
//! again. On those 72 points the error was `3.8e-12` against the null's `6.45`; that is reported, not claimed. The
//! sampled region (`z_1` in `[-4, 4]`, `z_2` in `[-3, 3]`, `t` up to 2) puts most points inside one branch packet,
//! where the field does not depend on `tau`: a result about the sampling, not the field. The Mobius check is
//! re-designed in `tests/mobius_dependence_in_the_overlap.rs`, with its region fixed before its run. (S): 54,340
//! eligible sign checks, 0 disagreeing with `sign(-cos theta)`; the off-diagonal entries at `theta = pi/2` are at most
//! `1.4e-10`, the finite-difference noise. (D): spread `5.7e-14` against the null's `0.997`.

use stern_gerlach_guidance::*;

fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    let det = |m: [[f64; 3]; 3]| {
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    };
    let d = det(a);
    let mut x = [0.0; 3];
    for c in 0..3 {
        let mut m = a;
        for r in 0..3 {
            m[r][c] = b[r];
        }
        x[c] = det(m) / d;
    }
    x
}

#[test]
fn mobius_metzler_decoupling() {
    let model = Model { sigma: 1.0, k: 10.0 };
    let theta_of_tau = |tau: f64| 2.0 * tau.sqrt().atan();

    // (M) Fit v = (A tau + B)/(C tau + 1) from three tau, predict three others (one 5x outside the fit range).
    let fit_taus = [0.041, 0.376, 2.426];
    let test_taus = [0.133, 0.959, 12.975];
    let mut r_m = 0.0f64;
    let mut r_null = 0.0f64;
    let mut n_determined = 0usize;
    let mut determined = false;
    for &t in &[0.1, 0.25, 1.0, 2.0] {
        for i in 0..5 {
            for j in 0..5 {
                let z = [-4.0 + 2.0 * i as f64, -3.0 + 1.5 * j as f64];
                for comp in 0..2 {
                    for null in [false, true] {
                        let v = |tau: f64| {
                            let th = theta_of_tau(tau);
                            if null {
                                let (s4, c4) = ((th / 2.0).sin().powi(4), (th / 2.0).cos().powi(4));
                                model.velocity_with_weights(z, t, |s1, s2| if s1 == s2 { s4 } else { c4 })[comp]
                            } else {
                                model.velocity(z, t, th)[comp]
                            }
                        };
                        // v (C tau + 1) = A tau + B  ->  A tau + B - C tau v = v
                        let rows: Vec<([f64; 3], f64)> = fit_taus.iter().map(|&tau| ([tau, 1.0, -tau * v(tau)], v(tau))).collect();
                        let a = [rows[0].0, rows[1].0, rows[2].0];
                        let det = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
                        let norms: f64 = a.iter().map(|r| (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt()).product();
                        let scale = fit_taus.iter().chain(&test_taus).map(|&tau| v(tau).abs()).fold(1.0, f64::max);
                        let vary = (v(fit_taus[2]) - v(fit_taus[0])).abs() / scale;
                        if !null {
                            determined = det.abs() / norms > 1e-6 && vary > 1e-3;
                            if determined { n_determined += 1; }
                        }
                        if !determined { continue; }
                        let x = solve3(a, [rows[0].1, rows[1].1, rows[2].1]);
                        for &tau in &test_taus {
                            let pred = (x[0] * tau + x[1]) / (x[2] * tau + 1.0);
                            let err = (pred - v(tau)).abs() / scale;
                            if null { r_null = r_null.max(err) } else { r_m = r_m.max(err) }
                        }
                    }
                }
            }
        }
    }
    println!("(M) Mobius three-point prediction at {n_determined} determined points: max relative error {r_m:.3e}; null (sin^4/cos^4 weights) on the same points {r_null:.3e}");

    // (S) Signs of the off-diagonal entries by central differences.
    let (mut eligible, mut wrong, mut equal_bad, mut null_max) = (0usize, 0usize, 0.0f64, 0.0f64);
    let diff = |th: f64, z: [f64; 2], t: f64, h: f64| -> (f64, f64) {
        let d12 = (model.velocity([z[0], z[1] + h], t, th)[0] - model.velocity([z[0], z[1] - h], t, th)[0]) / (2.0 * h);
        let d21 = (model.velocity([z[0] + h, z[1]], t, th)[1] - model.velocity([z[0] - h, z[1]], t, th)[1]) / (2.0 * h);
        (d12, d21)
    };
    for m in 1..16 {
        let th = m as f64 * std::f64::consts::PI / 16.0;
        let pi2 = m == 8;
        for &t in &[0.1, 0.25, 1.0, 2.0] {
            for i in 0..41 {
                for j in 0..41 {
                    let z = [-8.0 + 0.4 * i as f64, -8.0 + 0.4 * j as f64];
                    let (a, b) = diff(th, z, t, 1e-4);
                    let (a2, b2) = diff(th, z, t, 5e-5);
                    let (na, nb) = ((a - a2).abs(), (b - b2).abs());
                    if pi2 {
                        null_max = null_max.max(a.abs().max(b.abs()));
                        continue;
                    }
                    let want = -th.cos();
                    for (val, noise) in [(a, na), (b, nb)] {
                        if val.abs() > 100.0 * noise && val.abs() > 1e-9 {
                            eligible += 1;
                            if val.signum() != want.signum() {
                                wrong += 1;
                            }
                        }
                    }
                    if a.abs() > 1e-6 {
                        equal_bad = equal_bad.max((a - b).abs() / a.abs().max(b.abs()));
                    }
                }
            }
        }
    }
    println!("(S) eligible sign checks {eligible}, disagreeing with sign(-cos theta) {wrong}; at theta = pi/2 max |entry| {null_max:.3e}; \
              max relative |dv1/dz2 - dv2/dz1| where |entry| > 1e-6: {equal_bad:.3e} (reported, no criterion)");

    // (D) Decoupling at theta = pi/2, and its null.
    let spread = |th: f64| -> f64 {
        let mut worst = 0.0f64;
        for &t in &[0.1, 0.25, 1.0, 2.0] {
            for i in 0..21 {
                let z1 = -8.0 + 0.8 * i as f64;
                let vs: Vec<f64> = (0..161).map(|j| model.velocity([z1, -8.0 + 0.1 * j as f64], t, th)[0]).collect();
                let (lo, hi) = vs.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(*v), h.max(*v)));
                let scale = vs.iter().map(|v| v.abs()).fold(1.0, f64::max);
                worst = worst.max((hi - lo) / scale);
            }
        }
        worst
    };
    let r_d = spread(std::f64::consts::FRAC_PI_2);
    let r_d_null = spread(std::f64::consts::FRAC_PI_2 + 0.05);
    println!("(D) spread of v_1 over z_2 at theta = pi/2: {r_d:.3e}; at pi/2 + 0.05: {r_d_null:.3e}");

    assert!(n_determined > 100, "(M) too few determined points: {n_determined}");
    assert!(r_null > 1e-2, "(M) null not detected: check blind");
    assert!(r_m < 1e-8, "(M) not Mobius: {r_m:.3e}");
    assert!(eligible > 10000, "(S) too few eligible points: {eligible}");
    assert_eq!(wrong, 0, "(S) Metzler sign fails at {wrong} points");
    assert!(r_d_null > 1e-3, "(D) null not detected");
    assert!(r_d < 1e-12, "(D) no exact decoupling: {r_d:.3e}");
}
