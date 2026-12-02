//! Does the guidance field depend on the settings only through
//! `tau = tan^2(theta/2)`, and Moebius-linearly in it?
//!
//! # The derivation this checks
//!
//! The spin states of the two wings are orthonormal in the product eigenbasis
//! of the two measured directions, so the branch cross terms vanish in
//! `psi^dagger psi`, and both the guidance numerator and its denominator are
//! sums over the four branches weighted by `|c_{s1 s2}|^2`:
//!
//! ```text
//!     v_j = sum_{s1 s2} |c|^2 G_{s1 s2} m_{s1 s2}^{(j)}
//!           / sum_{s1 s2} |c|^2 G_{s1 s2}
//! ```
//!
//! with `G` the branch Gaussians and `m` the per-branch velocities, neither
//! depending on the settings. The four squared amplitudes take two values,
//! `|c_++|^2 = |c_--|^2 = sin^2(theta/2)/2 = beta^2` and
//! `|c_+-|^2 = |c_-+|^2 = cos^2(theta/2)/2 = alpha^2`. Grouping the four terms
//! into those two classes and dividing numerator and denominator by
//! `alpha^2`,
//!
//! ```text
//!     v_j(z, t; theta) = (tau A_j + B_j) / (tau C + D),
//!     tau = beta^2 / alpha^2 = tan^2(theta/2),
//! ```
//!
//! where `A_j, B_j, C, D` are functions of `(z, t)` alone. Two consequences.
//! The settings enter the guidance field only through `tau`, which is
//! strictly increasing on `[0, pi)`; and at each point the field is a Moebius
//! function of `tau`. `D = G_+- + G_-+ > 0` everywhere, a sum of Gaussians, so
//! the map is never degenerate.
//!
//! A Moebius map has three free parameters. The field at three values of
//! `tau` therefore determines it at every other value, and that is a sharp
//! falsifiable consequence of the derivation rather than a restatement of it.
//! This test fits `(A, B, C)` with `D = 1` from three values of `tau` and
//! predicts a fourth.
//!
//! # The bounded quantity, before the thresholds
//!
//! **Scale.** A velocity. The branch momenta are `+/- k = +/- 10` and the
//! spreading drift adds `O(1)` over the window, so `|v|` is of order 10. An
//! absolute error of `1e-9` is nine orders below that.
//!
//! **Exact values.** If the derivation holds the prediction is exact, limited
//! only by floating-point arithmetic in the 3-by-3 solve. Expected residual
//! is a few units in the last place of the velocity scale, so of order
//! `1e-14`.
//!
//! **Null reading.** Were the field to depend on `theta` in any way not
//! captured by a Moebius function of `tau` -- an extra `cos theta` anywhere,
//! a surviving cross term, a setting-dependent branch centre -- the
//! three-point fit would not extrapolate. The scale of that failure is the
//! scale of the field itself, order 10, since the discarded dependence is not
//! small. Null and prediction are separated by fourteen orders of magnitude.
//!
//! **Inference.** If the prediction holds, the settings enter the guidance
//! field only through `tau`; single crossing in `|theta|` is then equivalent
//! to single crossing in `tau`, a monotone reparametrisation, and the
//! question of nesting is reduced to the behaviour of one scalar parameter.
//! It does not by itself establish single crossing: the flow map is not
//! Moebius merely because the field is, and the sign of a final coordinate is
//! a functional of the whole trajectory.
//!
//! Falsifier: worst absolute error of the predicted velocity component
//! exceeding `1e-9`, against a field of order 10.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const K: f64 = 10.0;

fn field(theta: f64, z1: f64, z2: f64, t: f64) -> (f64, f64) {
    let st = State {
        sigma: SIGMA,
        k: K,
        c: amplitudes(Settings { a: theta, b: 0.0 }),
        drive: Drive::Impulse,
    };
    st.velocity(z1, z2, t)
}

/// Solve `v = (A tau + B) / (C tau + 1)` for (A, B, C) from three samples.
fn fit(s: [(f64, f64); 3]) -> (f64, f64, f64) {
    // A*tau + B - v*C*tau = v
    let mut m = [[0.0f64; 4]; 3];
    for (r, (tau, v)) in s.iter().enumerate() {
        m[r] = [*tau, 1.0, -v * tau, *v];
    }
    for col in 0..3 {
        let piv = (col..3)
            .max_by(|&x, &y| m[x][col].abs().total_cmp(&m[y][col].abs()))
            .unwrap();
        m.swap(col, piv);
        let d = m[col][col];
        for k in col..4 {
            m[col][k] /= d;
        }
        for r in 0..3 {
            if r != col {
                let f = m[r][col];
                for k in col..4 {
                    m[r][k] -= f * m[col][k];
                }
            }
        }
    }
    (m[0][3], m[1][3], m[2][3])
}

#[test]
fn guidance_field_is_moebius_in_tan_squared_half_theta() {
    let pi = std::f64::consts::PI;
    let tau = |th: f64| (th / 2.0).tan().powi(2);
    // Three fit angles and three held-out angles, none special.
    let fit_th = [0.4, 1.1, 2.0];
    let test_th = [0.7, 1.55, 2.6];
    println!("fit angles {fit_th:?}  ->  tau {:?}", fit_th.map(tau));
    println!("test angles {test_th:?} ->  tau {:?}\n", test_th.map(tau));

    let mut worst = 0.0f64;
    let mut worst_at = (0.0, 0.0, 0.0, 0.0);
    let mut vscale = 0.0f64;
    for &t in &[0.5f64, 1.0, 2.0] {
        for &z1 in &[-2.0f64, -0.7, 0.0, 0.35, 1.6] {
            for &z2 in &[-1.8f64, -0.25, 0.0, 0.9, 2.2] {
                for comp in 0..2 {
                    let sample = |th: f64| {
                        let v = field(th, z1, z2, t);
                        if comp == 0 {
                            v.0
                        } else {
                            v.1
                        }
                    };
                    let s = [
                        (tau(fit_th[0]), sample(fit_th[0])),
                        (tau(fit_th[1]), sample(fit_th[1])),
                        (tau(fit_th[2]), sample(fit_th[2])),
                    ];
                    let (a, b, c) = fit(s);
                    for &th in &test_th {
                        let tt = tau(th);
                        let pred = (a * tt + b) / (c * tt + 1.0);
                        let got = sample(th);
                        vscale = vscale.max(got.abs());
                        let e = (pred - got).abs();
                        if e > worst {
                            worst = e;
                            worst_at = (z1, z2, t, th);
                        }
                    }
                }
            }
        }
    }
    println!("largest |v| encountered      : {vscale:.6}");
    println!("worst absolute prediction err: {worst:.3e}");
    println!("  at (z1, z2, t, theta) = {worst_at:?}");
    println!("falsifier: worst error > 1e-9");
    assert!(
        worst <= 1e-9,
        "guidance field is not Moebius in tan^2(theta/2): worst error {worst:.3e}"
    );
}
