//! Emits the field data for Figure 1 of `papers/guidance-order-structure/`,
//! and checks it against the closed forms before writing.
//!
//! Three grids over the configuration plane at `t = 1`:
//!
//! - `d v_1 / d tau`, whose sign is `sign(z2)` by
//!   `tests/tau_derivative_sign.rs`;
//! - `d v_2 / d tau`, whose sign is `sign(z1)`;
//! - `d v_1 / d z2` at two settings either side of `theta = pi/2`, whose sign
//!   is `sign(-cos theta)` by `tests/offdiagonal_jacobian.rs`.
//!
//! # The bounded quantity, before the thresholds
//!
//! **Scale.** Velocities of order `k = 10`; parametric derivatives reaching
//! about 85 and off-diagonal gradients about 60, as measured in the two tests
//! above.
//!
//! **Noise of the estimator, computed before the floor.** Central differences
//! at `h = 1e-4` on a field of order 10 carry roundoff `eps |v| / h` of about
//! `2e-11`. The eligibility floor for a sign check is `1e-6`, five orders
//! above it. This is the check whose omission produced a phantom
//! falsification in `tests/offdiagonal_jacobian.rs`.
//!
//! **Exact values.** The signs are exact, by the closed forms
//! `A_1 D - B_1 C = f_+ f_- (P_+ - P_-)(g_+^2 - g_-^2)` and
//! `X'Y - XY' = f_+ f_- (beta^4 - alpha^4) g_+ g_- (2 k t / d)`.
//!
//! **Null reading.** Sign agreement near one half if the structure were
//! absent.
//!
//! **Inference.** Agreement means the emitted grids show the derived
//! structure rather than a plotting artefact, so the figure carries the claim
//! its caption makes.
//!
//! Falsifier: any eligible cell whose sign disagrees with the closed form.
//! This is a figure-data emitter, so a disagreement means the figure would
//! misrepresent the result and the data are not written.

use bohm_chsh::*;
use std::io::Write;

const SIGMA: f64 = 1.0;
const K: f64 = 10.0;
// Branch centres sit at +/- k t. At t = 0.25 with k = 10 they are at +/- 2.5,
// so a window of half-width 6 contains both packets and the overlap region
// between them, which is where the sign structure lives. At t = 1 the centres
// are at +/- 10 and a window of half-width 4 shows only the far tails.
const T: f64 = 0.25;
const N: usize = 201;
const HALF: f64 = 6.0;
const FLOOR: f64 = 1e-6;

fn field(theta: f64, z1: f64, z2: f64) -> (f64, f64) {
    State {
        sigma: SIGMA,
        k: K,
        c: amplitudes(Settings { a: theta, b: 0.0 }),
        drive: Drive::Impulse,
    }
    .velocity(z1, z2, T)
}

fn main_grid() -> Vec<f64> {
    (0..N)
        .map(|i| -HALF + 2.0 * HALF * i as f64 / (N - 1) as f64)
        .collect()
}

#[test]
fn emit_sign_structure_grids() {
    let pi = std::f64::consts::PI;
    let g = main_grid();
    let dir = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../../papers/guidance-order-structure"
    );
    let h = 1e-4;
    let th_of = |tau: f64| 2.0 * tau.sqrt().atan();
    let tau0 = 1.0_f64;

    let mut checked = 0usize;
    let mut agree = 0usize;

    // Panels (a) and (b): the parametric drive at tau = 1.
    let mut a = String::new();
    let mut b = String::new();
    for &z1 in &g {
        let mut ra = Vec::new();
        let mut rb = Vec::new();
        for &z2 in &g {
            let p = field(th_of(tau0 + h), z1, z2);
            let m = field(th_of(tau0 - h), z1, z2);
            let (d1, d2) = ((p.0 - m.0) / (2.0 * h), (p.1 - m.1) / (2.0 * h));
            if z2.abs() >= 0.1 && d1.abs() > FLOOR {
                checked += 1;
                if (d1 > 0.0) == (z2 > 0.0) {
                    agree += 1
                }
            }
            if z1.abs() >= 0.1 && d2.abs() > FLOOR {
                checked += 1;
                if (d2 > 0.0) == (z1 > 0.0) {
                    agree += 1
                }
            }
            ra.push(format!("{d1:.6}"));
            rb.push(format!("{d2:.6}"));
        }
        a.push_str(&ra.join(","));
        a.push('\n');
        b.push_str(&rb.join(","));
        b.push('\n');
    }

    // Panel (c): the off-diagonal either side of theta = pi/2.
    let mut c = Vec::new();
    for &theta in &[pi / 3.0, 2.0 * pi / 3.0] {
        let pred = -theta.cos();
        let mut body = String::new();
        for &z1 in &g {
            let mut row = Vec::new();
            for &z2 in &g {
                let d12 = (field(theta, z1, z2 + h).0 - field(theta, z1, z2 - h).0) / (2.0 * h);
                if d12.abs() > FLOOR {
                    checked += 1;
                    if (d12 > 0.0) == (pred > 0.0) {
                        agree += 1
                    }
                }
                row.push(format!("{d12:.6}"));
            }
            body.push_str(&row.join(","));
            body.push('\n');
        }
        c.push(body);
    }

    println!(
        "grid {N} by {N} on [{:.1}, {:.1}]^2 at t = {T}",
        -HALF, HALF
    );
    println!("sign checks: {agree} of {checked}   (null 0.5)");
    println!("falsifier: any disagreement");
    assert_eq!(
        agree,
        checked,
        "{} sign disagreements; figure data not written",
        checked - agree
    );

    for (name, body) in [
        ("fig1-dv1dtau.csv", &a),
        ("fig1-dv2dtau.csv", &b),
        ("fig1-offdiag-lo.csv", &c[0]),
        ("fig1-offdiag-hi.csv", &c[1]),
    ] {
        let path = format!("{dir}/{name}");
        let mut f = std::fs::File::create(&path).unwrap();
        f.write_all(body.as_bytes()).unwrap();
        println!("wrote {name}");
    }
}
