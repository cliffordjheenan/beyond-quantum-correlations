//! Where is the branch density parity-even?
//!
//! # The condition, derived
//!
//! State `cos(e) |+-> - sin(e) |-+>`, settings `a`, `b` in a plane, amplitudes from `amplitudes_partial`. Expanding,
//!
//! ```text
//!     c_++ - c_--  proportional to  (cos e - sin e) sin((a + b)/2)
//!     c_++ + c_--  proportional to  (cos e + sin e) sin((b - a)/2)
//!     c_+- + c_-+  proportional to  (cos e - sin e) cos((a + b)/2)
//!     c_+- - c_-+  proportional to  (cos e + sin e) cos((a - b)/2)
//! ```
//!
//! The density is parity-even when both `|c_++|^2 = |c_--|^2` and `|c_+-|^2 = |c_-+|^2`, that is when one factor of
//! each pair vanishes. At `e = pi/4` that holds for every setting pair. Away from it (`cos e - sin e != 0`, and
//! `cos e + sin e > 0` on `[0, pi/2]`), the first balance needs `a + b = 0` or `a = b` and the second needs
//! `a + b = pi` or `a - b = pi` (all mod `2 pi`). Only `a = b, a + b = pi` and `a + b = 0, a - b = pi` are compatible,
//! so **away from maximal entanglement the density is parity-even exactly when `a, b` are in `{pi/2, 3pi/2}`**: both
//! magnets along the axis perpendicular to the state's quantisation axis. There every correlator is
//! `+/- sin 2e` with a local sign pattern, so the quantum CHSH value is at most `2 sin 2e <= 2`.
//!
//! # What this file asserts
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      the set of grid points (e, a, b) at which both imbalances are below 1e-12, against the derived set;
//!                  the smallest imbalance sum outside the derived set
//!   noise(params): closed-form trigonometric expressions, floating point ~1e-16
//!   inputs:        e = k pi/24, k = 0..12; a, b = i pi/12, i = 0..23 (the grid contains pi/2 and 3pi/2)
//!   independence:  derivation against evaluation of the implemented amplitudes
//!   external:      none
//!   null:          the first balance's condition alone, "e = pi/4, or sin((a+b)/2) = 0, or a = b", must disagree with the
//!                  evaluation off maximal entanglement (for instance at a = b = 0), or this test cannot tell the two apart
//!   null power:    whole regions of the grid
//!   inference:     a mismatch: the derivation or the implemented amplitudes are wrong
//! Criteria: (1) parity-even (both imbalances < 1e-12) at exactly the derived set; (2) outside it the imbalance sum
//! exceeds 1e-6; (3) the first balance's condition predicts parity at some grid point where the evaluation finds none.
//! ```

use bohm_chsh::*;

#[test]
fn branch_density_is_parity_even_exactly_where_derived() {
    let pi = std::f64::consts::PI;
    let imbalances = |e: f64, a: f64, b: f64| {
        let c = amplitudes_partial(Settings { a, b }, e);
        let pp = c[0][0] * c[0][0];
        let mm = c[1][1] * c[1][1];
        let pm = c[0][1] * c[0][1];
        let mp = c[1][0] * c[1][0];
        ((pp - mm).abs(), (pm - mp).abs())
    };
    let on_x_axis = |i: usize| i == 6 || i == 18; // pi/2 and 3pi/2 on the pi/12 grid
    let (mut mismatches, mut min_outside, mut sept_wrong, mut count_even) = (0usize, f64::INFINITY, 0usize, 0usize);
    for k in 0..=12 {
        let e = k as f64 * pi / 24.0;
        let maximal = k == 6;
        for ia in 0..24 {
            for ib in 0..24 {
                let (a, b) = (ia as f64 * pi / 12.0, ib as f64 * pi / 12.0);
                let (x, y) = imbalances(e, a, b);
                let even = x < 1e-12 && y < 1e-12;
                let derived = maximal || (on_x_axis(ia) && on_x_axis(ib));
                if even {
                    count_even += 1;
                }
                if even != derived {
                    mismatches += 1;
                }
                if !derived {
                    min_outside = min_outside.min(x + y);
                }
                let first_balance = maximal || ((a + b) / 2.0).sin().abs() < 1e-12 || ia == ib;
                if first_balance && !even {
                    sept_wrong += 1;
                }
            }
        }
    }
    println!("grid: 13 entanglements x 576 setting pairs; parity-even points {count_even}");
    println!("(1) points where evaluation and derived condition disagree: {mismatches}");
    println!("(2) smallest imbalance sum outside the derived set: {min_outside:.3e}");
    println!("(3) null: points where the first balance's condition predicts parity and the evaluation finds none: {sept_wrong}");
    let (x, y) = imbalances(pi / 12.0, 0.0, 0.0);
    println!("    for instance e = pi/12, a = b = 0: imbalances {x:.3e}, {y:.3e}");
    assert_eq!(mismatches, 0, "parity-even set differs from the derived condition");
    assert!(min_outside > 1e-6, "an imbalance outside the derived set is too small to call: {min_outside:.3e}");
    assert!(sept_wrong > 0, "the null cannot separate the derived condition from the first balance's alone");
}
