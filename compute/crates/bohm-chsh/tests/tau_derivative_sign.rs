//! Which way does the guidance field move when the setting difference grows?
//!
//! `tests/mobius_in_tau.rs` establishes that the field is a Moebius function
//! of `tau = tan^2(theta/2)` at every point:
//! `v_j = (tau A_j + B_j) / (tau C + D)`. Its derivative in `tau` is therefore
//! `(A_j D - B_j C) / (tau C + D)^2`, whose sign is fixed in `tau` and set by
//! the numerator alone. This computes that numerator in closed form and
//! measures the result against it.
//!
//! # The derivation
//!
//! The branch Gaussians factorise, `G_{s1 s2} = f_{s1}(z1) g_{s2}(z2)`,
//! because each branch is a product of one packet per particle. Writing `P_s`
//! and `Q_s` for the per-branch velocities on axes one and two, neither
//! depending on the settings, and grouping the four branches into the two
//! amplitude classes and dividing by `alpha^2`:
//!
//! ```text
//!     A_1 = f_+ g_+ P_+ + f_- g_- P_-      B_1 = f_+ g_- P_+ + f_- g_+ P_-
//!     C   = f_+ g_+     + f_- g_-          D   = f_+ g_-     + f_- g_+
//! ```
//!
//! Expanding `A_1 D - B_1 C`, the two terms carrying `f_+^2` and `f_-^2`
//! cancel identically and what survives is
//!
//! ```text
//!     A_1 D - B_1 C = f_+ f_- (P_+ - P_-) (g_+^2 - g_-^2).
//! ```
//!
//! Each factor has a known sign. `f_+ f_- > 0`, a product of Gaussians. For
//! the impulse drive `P_+ - P_- = 2k (1 - t^2 / (4 sigma^4 + t^2)) > 0` for
//! all `t`. And with `g_s = exp(-(z2 - s k t)^2 / 2d)`,
//! `g_+^2 - g_-^2` has the sign of `z2`, since `g_+ > g_-` exactly when
//! `(z2 - kt)^2 < (z2 + kt)^2`, that is when `z2 k t > 0`.
//!
//! So `d v_1 / d tau` has the sign of `z2`, and by the same argument with the
//! axes exchanged, `d v_2 / d tau` has the sign of `z1`. Exactly, everywhere
//! the field is defined, at every `tau` and every `t > 0`.
//!
//! # The bounded quantity, before the thresholds
//!
//! **Scale.** A velocity per unit `tau`. The field itself is of order `k = 10`
//! and `tau` runs over order one across the middle of its range, so the
//! derivative is of order 10. It vanishes identically on `z2 = 0` for axis
//! one, where `g_+ = g_-`, so the sign statement is void there and the test
//! excludes a band around it.
//!
//! **Exact values.** The sign is exactly `sign(z2)` for axis one and
//! `sign(z1)` for axis two. There is no tolerance on a sign; the tolerance is
//! on which derivatives are large enough to have a meaningful one.
//!
//! **Null reading.** Were the direction unrelated to the other particle's
//! coordinate, signs would agree on about half the sample. The measurement
//! separates agreement at 1.0 from agreement at 0.5 over hundreds of points.
//!
//! **Inference.** If it holds, the direction in which one particle's guidance
//! responds to the setting difference is fixed by the sign of the *other*
//! particle's coordinate. That is this model's nonlocality in closed form, and
//! it supplies the mechanism single crossing would need: in the quadrants
//! where `z1 z2 > 0` both particles are pushed away from the origin on the
//! side they already occupy, so the outcome product stays `+1`; where
//! `z1 z2 < 0` both are pushed toward changing sign, so the product moves from
//! `-1` to `+1` and not back. That is the observed direction of nesting.
//!
//! It is not a proof of single crossing. This bounds the instantaneous field,
//! while the outcome is the sign of an integrated trajectory, and the spatial
//! shear term in the variational equation is not controlled by anything here.
//!
//! Falsifier: any sampled point with `|z2| >= 0.1` at which the sign of
//! `d v_1 / d tau` differs from the sign of `z2` while the derivative's
//! magnitude exceeds `1e-9`, or the same for axis two against `z1`. The
//! magnitude floor is there because the derivative vanishes on the axis by
//! derivation, and a sign read off numerical noise is not a sign.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const K: f64 = 10.0;

fn v(theta: f64, z1: f64, z2: f64, t: f64) -> (f64, f64) {
    let st = State {
        sigma: SIGMA,
        k: K,
        c: amplitudes(Settings { a: theta, b: 0.0 }),
        drive: Drive::Impulse,
    };
    st.velocity(z1, z2, t)
}

/// Central difference of the field in `tau`, converting a step in `tau` to a
/// step in `theta` through `theta = 2 atan(sqrt(tau))`.
fn dv_dtau(tau: f64, z1: f64, z2: f64, t: f64) -> (f64, f64) {
    let h = 1e-5 * tau.max(1.0);
    let th = |x: f64| 2.0 * x.sqrt().atan();
    let (a1, a2) = v(th(tau + h), z1, z2, t);
    let (b1, b2) = v(th(tau - h), z1, z2, t);
    ((a1 - b1) / (2.0 * h), (a2 - b2) / (2.0 * h))
}

#[test]
fn tau_derivative_of_each_wing_has_the_sign_of_the_other_coordinate() {
    let mut checked = 0usize;
    let mut agree = 0usize;
    let mut worst_mag = 0.0f64;
    let mut bad: Vec<(f64, f64, f64, f64, f64)> = Vec::new();
    let coords: Vec<f64> = (-12..=12).map(|i| i as f64 * 0.25).collect();

    for &tau in &[0.05f64, 0.3, 1.0, 3.0, 9.0] {
        for &t in &[0.5f64, 1.0, 2.0] {
            for &z1 in &coords {
                for &z2 in &coords {
                    let (d1, d2) = dv_dtau(tau, z1, z2, t);
                    if z2.abs() >= 0.1 && d1.abs() > 1e-9 {
                        checked += 1;
                        worst_mag = worst_mag.max(d1.abs());
                        if (d1 > 0.0) == (z2 > 0.0) {
                            agree += 1
                        } else {
                            bad.push((tau, t, z1, z2, d1))
                        }
                    }
                    if z1.abs() >= 0.1 && d2.abs() > 1e-9 {
                        checked += 1;
                        worst_mag = worst_mag.max(d2.abs());
                        if (d2 > 0.0) == (z1 > 0.0) {
                            agree += 1
                        } else {
                            bad.push((tau, t, z2, z1, d2))
                        }
                    }
                }
            }
        }
    }
    println!("points checked (|other coord| >= 0.1, |derivative| > 1e-9): {checked}");
    println!("signs agreeing with the prediction               : {agree}");
    println!(
        "fraction                                         : {:.6}",
        agree as f64 / checked as f64
    );
    println!("largest |d v / d tau| encountered                : {worst_mag:.4}");
    println!("null reading if the direction were unrelated     : 0.5");
    println!("falsifier: any disagreement at all");
    for b in bad.iter().take(6) {
        println!(
            "  DISAGREE tau={:.3} t={:.2} own={:+.3} other={:+.3} dv={:+.3e}",
            b.0, b.1, b.2, b.3, b.4
        );
    }
    assert_eq!(
        agree,
        checked,
        "{} of {checked} sampled points have d v / d tau with the wrong sign",
        checked - agree
    );
}
