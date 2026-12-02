//! Does the outcome product depend only on the setting difference?
//!
//! `tests/pattern_structure.rs` finds only three sign patterns populated at
//! every quadruple scanned, not nine. At the CHSH-optimal quadruple the three
//! are `(-,-,-,+)`, `(+,+,+,+)` and `(-,-,-,-)`, which requires
//! `p00 = p01 = p10` at every configuration. Those three pairings all have
//! `|a - b| = pi/4`. The candidate explanation is that the product field
//! `p(a, b) = A B` is a function of the difference `a - b` alone.
//!
//! # The bounded quantity, before the threshold
//!
//! **Scale.** The comparison is between two fields of signs on 160000 cells;
//! the natural measure is the Born mass on which they disagree, in [0, 1],
//! resolved to about 0.007 at this grid.
//!
//! **Exact value.** If the product depends only on the difference, two
//! pairings with equal `a - b` disagree on measure zero.
//!
//! **Null reading.** Two unrelated pairings disagree on about half the Born
//! mass, since each product is `+1` with probability `(1 - cos theta) / 2`.
//!
//! **Inference.** If pairings with equal difference agree to within the grid
//! resolution while pairings with equal `|difference|` but opposite sign do
//! not, the field depends on the signed difference. If both agree, it depends
//! on the magnitude. If neither, the explanation fails and the three-pattern
//! structure has another cause.
//!
//! Falsifier: pairings with identical `a - b` disagreeing on more than 0.01 of
//! the Born mass.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const N: usize = 400;

fn build(a: f64, b: f64) -> OutcomeMap {
    let st = State {
        sigma: SIGMA,
        k: 10.0,
        c: amplitudes(Settings { a, b }),
        drive: Drive::Impulse,
    };
    OutcomeMap::build_equivariant(st, HALF, N, 2.0, 1e-10, 1e-12)
}

#[test]
fn product_field_is_a_function_of_the_setting_difference() {
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (N as f64);
    let mut p = vec![0.0; N * N];
    for i1 in 0..N {
        let z1 = coord(i1);
        for i2 in 0..N {
            p[i1 * N + i2] = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
        }
    }
    let pz: f64 = p.iter().sum();
    let pi = std::f64::consts::PI;

    let disagree = |m1: &OutcomeMap, m2: &OutcomeMap| -> f64 {
        let mut acc = 0.0;
        for c in 0..N * N {
            let q1 = m1.a[c] * m1.b[c];
            let q2 = m2.a[c] * m2.b[c];
            if q1 != q2 {
                acc += p[c];
            }
        }
        acc / pz
    };

    println!("pairs with identical signed difference a - b");
    let mut worst_same = 0.0_f64;
    for &(a1, b1, a2, b2) in &[
        (0.0, pi / 4.0, pi / 4.0, pi / 2.0),
        (0.0, pi / 4.0, pi / 2.0, 3.0 * pi / 4.0),
        (pi / 8.0, 3.0 * pi / 8.0, pi / 2.0, 3.0 * pi / 4.0),
        (0.0, pi / 2.0, pi / 4.0, 3.0 * pi / 4.0),
    ] {
        let d = disagree(&build(a1, b1), &build(a2, b2));
        worst_same = worst_same.max(d);
        println!(
            "  (a={a1:.4}, b={b1:.4}) vs (a={a2:.4}, b={b2:.4})   diff = {:.4}   disagreement = {d:.6}",
            a1 - b1
        );
    }

    println!("\npairs with equal |difference| but opposite sign");
    for &(a1, b1, a2, b2) in &[
        (0.0, pi / 4.0, pi / 4.0, 0.0),
        (0.0, pi / 2.0, pi / 2.0, 0.0),
    ] {
        let d = disagree(&build(a1, b1), &build(a2, b2));
        println!(
            "  (a={a1:.4}, b={b1:.4}) vs (a={a2:.4}, b={b2:.4})   diffs {:.4} and {:.4}   disagreement = {d:.6}",
            a1 - b1,
            a2 - b2
        );
    }

    println!("\nunrelated pair, for the null");
    let d = disagree(&build(0.0, pi / 4.0), &build(0.0, 3.0 * pi / 4.0));
    println!("  (0, pi/4) vs (0, 3pi/4)   disagreement = {d:.6}");

    println!("\nworst disagreement among identical-difference pairs: {worst_same:.6}   (falsifier > 0.01)");
    assert!(
        worst_same <= 0.01,
        "identical differences disagree on {worst_same:.6} of the Born mass"
    );
}
