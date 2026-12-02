//! Is the guidance flow a monotone dynamical system?
//!
//! `tests/tau_derivative_sign.rs` fixes the sign of the parametric drive in
//! the variational equation `dS/dt = (dv/dz) S + dv/dtau`, whose solution is
//! `S(T) = integral Phi(T,s) (dv/dtau)(s) ds` with `Phi` the state-transition
//! matrix of the linearised flow. The drive's sign is known; what decides
//! whether `S` inherits it is the sign structure of `Phi`, and that is
//! governed by the off-diagonal entries of the Jacobian. A two-dimensional
//! system whose off-diagonal entries do not change sign generates a monotone
//! flow -- the Kamke condition -- and `Phi` is then sign-definite.
//!
//! # The derivation
//!
//! With the branch Gaussians factorising as `G_{s1 s2} = f_{s1}(z1) g_{s2}(z2)`,
//! writing `a = alpha^2 = cos^2(theta/2)/2`, `b = beta^2 = sin^2(theta/2)/2`,
//! and `P_s` for the per-branch velocities on axis one,
//!
//! ```text
//!     v_1 = (P_+ X + P_- Y) / (X + Y),
//!     X = f_+ (b g_+ + a g_-),   Y = f_- (b g_- + a g_+).
//! ```
//!
//! `v_1` depends on `z2` only through `g_+` and `g_-`, so
//! `dv_1/dz2 = (P_+ - P_-) (X' Y - X Y') / (X + Y)^2` with the prime a
//! `z2`-derivative. Expanding, the terms in `b a` cancel and
//!
//! ```text
//!     X' Y - X Y' = f_+ f_- (b^2 - a^2) (g_+' g_- - g_+ g_-').
//! ```
//!
//! With `g_s = exp(-(z2 - s k t)^2 / 2d)` one has
//! `g_+' g_- - g_+ g_-' = g_+ g_- (2 k t / d)`, strictly positive for `t > 0`.
//! And `b^2 - a^2 = (b - a)(b + a) = (-cos theta / 2)(1/2) = -cos theta / 4`.
//! Every remaining factor is strictly positive: `P_+ - P_- > 0`,
//! `f_+ f_- > 0`, `g_+ g_- > 0`, `(X + Y)^2 > 0`. Hence
//!
//! ```text
//!     sign(dv_1/dz2) = sign(-cos theta),
//! ```
//!
//! and by exchanging the axes the same for `dv_2/dz1`. The two off-diagonal
//! entries therefore carry the *same* sign as each other, that sign is
//! constant over the whole configuration plane at fixed `theta`, and it
//! reverses at `theta = pi/2`, where both vanish identically and the wings
//! decouple in the linearisation.
//!
//! # The bounded quantity, before the thresholds
//!
//! **Scale.** A velocity gradient, of order `k / sigma = 10` where the
//! branches overlap and falling off with the Gaussians. It vanishes
//! identically at `theta = pi/2` by derivation, and as `t -> 0` through the
//! factor `2 k t / d`, so those are excluded rather than tested.
//!
//! **Exact values.** `sign(dv_1/dz2) = sign(dv_2/dz1) = sign(-cos theta)`.
//! Zero at `theta = pi/2` exactly. There is no tolerance on a sign; the
//! tolerance is on which gradients are large enough to have one.
//!
//! **Null reading.** Were the off-diagonal sign not fixed by `theta` alone,
//! it would vary over the plane and agreement would sit near one half. The
//! measurement separates 1.0 from 0.5 over thousands of points.
//!
//! **Inference.** If it holds, the flow satisfies the Kamke condition at every
//! `theta` other than `pi/2`: cooperative for `theta > pi/2`, competitive
//! below it, and in two dimensions a competitive system becomes cooperative
//! under reversal of one coordinate. `Phi` is then sign-definite, and the
//! question of single crossing reduces to whether the parametric drive keeps
//! a definite sign along the trajectory -- a question about which quadrant the
//! trajectory occupies, which `tests/tau_derivative_sign.rs` has already
//! reduced to the sign of the other particle's coordinate.
//!
//! It is not yet a proof of single crossing. It removes the shear from the
//! obstruction by showing the propagator cannot invert a sign; what remains is
//! the behaviour of the drive along the path.
//!
//! Falsifier: at `|cos theta| >= 0.1` and `t >= 0.25`, any sampled point where
//! `sign(dv_1/dz2)` differs from `sign(-cos theta)` while the magnitude
//! exceeds the eligibility floor below, or the same for `dv_2/dz1`, or any
//! point at which the two off-diagonal entries disagree in sign.
//!
//! # The first criterion was ill-formed, and is corrected
//!
//! The first version used a central difference at `h = 1e-6` and an
//! eligibility floor of `1e-9`. It reported 352 disagreements of 16,633, all
//! at magnitudes of `1.776e-9` and `1.421e-8` against a largest off-diagonal
//! of `60.26`, that is at a relative size of `3e-11`.
//!
//! Audited against the four checks before the model. **The scale check fails,
//! and the criterion is ill-formed.** The noise of a central difference is
//! about `eps |v| / h`, and with `eps = 2.2e-16`, `|v|` of order 10 and
//! `h = 1e-6` that is `2e-9`: the eligibility floor was set *at* the noise
//! level of the estimator producing the quantity. What was computed
//! beforehand was the scale of the derivative, not the scale of the error in
//! measuring it. The reported disagreements are that noise and carry no
//! information about the sign.
//!
//! The correction is a better computation rather than a weaker bar. The step is raised to `h = 1e-4`,
//! putting the noise at about `2e-11`, and the eligibility floor is set at
//! `1e-6`, roughly `5e4` times that noise and still `1e-7` of the signal
//! scale. Truncation error of the central difference is `O(h^2 f''')`, so
//! `1e-8` times a third derivative of order the field, which is far below the
//! floor. Both figures are computed from the estimator, not chosen to fit.
//! The sign requirement itself is unchanged: exact agreement, no tolerance.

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

#[test]
fn off_diagonal_jacobian_sign_is_minus_cos_theta() {
    let pi = std::f64::consts::PI;
    // Step and floor justified in the docstring: noise ~ eps |v| / h ~ 2e-11,
    // floor 5e4 times that, truncation O(h^2) far below it.
    let h = 1e-4;
    const FLOOR: f64 = 1e-6;
    let mut checked = 0usize;
    let mut agree = 0usize;
    let mut cross_agree = 0usize;
    let mut cross_checked = 0usize;
    let mut worst = 0.0f64;
    let mut bad = Vec::new();
    let coords: Vec<f64> = (-10..=10).map(|i| i as f64 * 0.3).collect();

    println!(" theta/pi   -cos theta   points   sign agreement");
    for k in 1..16 {
        let th = k as f64 * pi / 16.0;
        let pred = -th.cos();
        if pred.abs() < 0.1 {
            println!(
                "  {:.4}     {pred:+.4}      skipped (derivative vanishes here)",
                k as f64 / 16.0
            );
            continue;
        }
        let (mut n, mut ok) = (0usize, 0usize);
        for &t in &[0.25f64, 0.75, 1.5] {
            for &z1 in &coords {
                for &z2 in &coords {
                    let d12 = (v(th, z1, z2 + h, t).0 - v(th, z1, z2 - h, t).0) / (2.0 * h);
                    let d21 = (v(th, z1 + h, z2, t).1 - v(th, z1 - h, z2, t).1) / (2.0 * h);
                    for (d, tag) in [(d12, "dv1/dz2"), (d21, "dv2/dz1")] {
                        if d.abs() > FLOOR {
                            n += 1;
                            checked += 1;
                            worst = worst.max(d.abs());
                            if (d > 0.0) == (pred > 0.0) {
                                ok += 1;
                                agree += 1
                            } else if bad.len() < 6 {
                                bad.push((th, z1, z2, t, d, tag))
                            }
                        }
                    }
                    if d12.abs() > FLOOR && d21.abs() > FLOOR {
                        cross_checked += 1;
                        if (d12 > 0.0) == (d21 > 0.0) {
                            cross_agree += 1
                        }
                    }
                }
            }
        }
        println!(
            "  {:.4}     {pred:+.4}      {n:6}   {:.6}",
            k as f64 / 16.0,
            ok as f64 / n as f64
        );
    }
    println!("\ntotal points checked            : {checked}");
    println!(
        "agreeing with sign(-cos theta)  : {agree}   ({:.6})",
        agree as f64 / checked as f64
    );
    println!("the two off-diagonals agreeing  : {cross_agree} of {cross_checked}");
    println!("largest |off-diagonal| seen     : {worst:.4}");
    println!("null reading if unrelated       : 0.5");
    for b in bad.iter() {
        println!(
            "  DISAGREE theta={:.4} z=({:+.2},{:+.2}) t={:.2} {} = {:+.3e}",
            b.0, b.1, b.2, b.3, b.5, b.4
        );
    }
    assert_eq!(
        agree,
        checked,
        "{} of {checked} off-diagonal entries have the wrong sign",
        checked - agree
    );
    assert_eq!(
        cross_agree, cross_checked,
        "the two off-diagonal entries disagree in sign somewhere"
    );
}
