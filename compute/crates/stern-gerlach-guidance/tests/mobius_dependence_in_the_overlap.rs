//! Numerical check, with new code, that the guidance velocity is a Mobius function of `tau = tan^2(theta/2)` (C19;
//! proved in Lean, `compute/lean/Study/GuidanceAlgebra.lean`, `velocity₁_mobius`). Re-designed after
//! `tests/mobius_metzler_decoupling.rs` (M) failed on its sample count: its region sat mostly inside single branch
//! packets, where the field does not depend on `tau`. The region here is fixed before the run: the overlap of the
//! packets, `z` in `[-2, 2]^2` on a 21 x 21 grid, `t` in `{0.1, 0.25, 0.5}`, both components: 2646 candidate points.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      r_M = max |v(tau_test) - (A tau + B)/(C tau + 1)| / scale over determined points, (A, B, C) fitted
//!                  at tau = 0.041, 0.376, 2.426, tested at 0.133, 0.959, 12.975 (5x outside the fit range)
//!   noise(params): eps times the fit's conditioning; determined points have |det| / (row-norm product) > 1e-6, so
//!                  the solve amplifies roundoff by at most ~1e6: noise <= 1e-9
//!   inputs:        sigma = 1, k = 10; the grid and times above
//!   independence:  implementation (fit to the implemented field) against derivation (Lean)
//!   external:      none
//!   null:          weights sin^4(theta/2), cos^4(theta/2), not affine in c, on the same points: O(1e-2) or larger
//!   null power:    O(1) against <= 1e-9
//!   inference:     r_M > 1e-8 on >= 1000 determined points: the implemented field is not Mobius in tau, which would
//!                  contradict the Lean theorem and so indicate the code does not implement paper Eq. 2
//! Criteria: n_determined >= 1000; r_null > 1e-2; r_M < 1e-8.
//! ```

use stern_gerlach_guidance::*;

fn solve3(a: [[f64; 3]; 3], b: [f64; 3]) -> ([f64; 3], f64) {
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
    (x, d)
}

#[test]
fn mobius_dependence_in_the_overlap() {
    let model = Model { sigma: 1.0, k: 10.0 };
    let theta_of_tau = |tau: f64| 2.0 * tau.sqrt().atan();
    let fit = [0.041, 0.376, 2.426];
    let test = [0.133, 0.959, 12.975];
    let (mut n_det, mut r_m, mut r_null) = (0usize, 0.0f64, 0.0f64);
    for &t in &[0.1, 0.25, 0.5] {
        for i in 0..21 {
            for j in 0..21 {
                let z = [-2.0 + 0.2 * i as f64, -2.0 + 0.2 * j as f64];
                for comp in 0..2 {
                    let live = |tau: f64| model.velocity(z, t, theta_of_tau(tau))[comp];
                    let null = |tau: f64| {
                        let th = theta_of_tau(tau);
                        let (s4, c4) = ((th / 2.0).sin().powi(4), (th / 2.0).cos().powi(4));
                        model.velocity_with_weights(z, t, |s1, s2| if s1 == s2 { s4 } else { c4 })[comp]
                    };
                    let run = |v: &dyn Fn(f64) -> f64| -> Option<f64> {
                        let a = [[fit[0], 1.0, -fit[0] * v(fit[0])], [fit[1], 1.0, -fit[1] * v(fit[1])], [fit[2], 1.0, -fit[2] * v(fit[2])]];
                        let (x, d) = solve3(a, [v(fit[0]), v(fit[1]), v(fit[2])]);
                        let norms: f64 = a.iter().map(|r| (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt()).product();
                        let scale = fit.iter().chain(&test).map(|&tau| v(tau).abs()).fold(1.0, f64::max);
                        if d.abs() / norms <= 1e-6 || (v(fit[2]) - v(fit[0])).abs() / scale <= 1e-3 {
                            return None;
                        }
                        Some(test.iter().map(|&tau| ((x[0] * tau + x[1]) / (x[2] * tau + 1.0) - v(tau)).abs() / scale).fold(0.0, f64::max))
                    };
                    if let Some(e) = run(&live) {
                        n_det += 1;
                        r_m = r_m.max(e);
                        if let Some(en) = run(&null) {
                            r_null = r_null.max(en);
                        }
                    }
                }
            }
        }
    }
    println!("determined points {n_det} of 2646; max relative error {r_m:.3e}; null on the same points {r_null:.3e}");
    assert!(n_det >= 1000, "too few determined points: {n_det}");
    assert!(r_null > 1e-2, "null not detected");
    assert!(r_m < 1e-8, "not Mobius: {r_m:.3e}");
}
