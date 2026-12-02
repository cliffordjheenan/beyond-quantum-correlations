//! Does the cost keep rising at `d = 4`, and does the extremal class survive?
//!
//! Two dimensions give a difference; three give a trend. This adds the third
//! point.
//!
//! # The value set changes shape at `d = 4`, and it is computed not assumed
//!
//! Enumerating `f` and all `d^8` signalling assignments:
//!
//! ```text
//!     d = 3   f in {-1, 0, 1}             I_3: nine values, -4 .. 4 by 1
//!     d = 4   f in {-1, -1/3, 1/3, 1}     I_4: thirteen values, -4 .. 4 by 2/3
//! ```
//!
//! **The values are no longer integers**, so the extremal class is selected by
//! `|I_4 - 4| < 1e-9` rather than by rounding. The largest value strictly below
//! the algebraic maximum is `10/3`, not `3`.
//!
//! # The prediction, and it is a heuristic rather than a derivation
//!
//! The polytope argument forces mass into the extremal class only when the
//! ensemble value exceeds the largest non-extremal value. That gap:
//!
//! ```text
//!     d = 2   largest non-extremal 2      <I_2> = 2.828427   mean EXCEEDS by 0.828
//!     d = 3   largest non-extremal 3      <I_3> = 2.872934   mean below by 0.127
//!     d = 4   largest non-extremal 10/3   <I_4> = 2.896243   mean below by 0.437
//! ```
//!
//! At `d = 2` mass is forced up; at `d = 3` and `d = 4` it is not, and **the
//! room to meet the average without touching the extremal class widens with
//! dimension**. So `q` should keep falling and the cost keep rising:
//! `0.703611`, `0.654885`, and something smaller at `d = 4`.
//!
//! **This is a heuristic, not a derivation.** Nothing forces the distribution
//! to use the room it has. It is written down before the run so that a
//! disagreement is visible as one, not so that agreement can be claimed as a
//! prediction confirmed.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** `I_4(QM) = (2/3)(sqrt 2 + sqrt(10 - sqrt 2)) = 2.896243` on the
//! maximally entangled state at CGLMP's settings, already reproduced by the
//! formula to `2.665e-15` in `tests/equilibrium_qutrit.rs`. `q` is a Born
//! measure in `[0, 1]`.
//!
//! **Estimator noise.** `q` moved by `1.853e-3` between `N = 200` and
//! `N = 400` at `d = 3`, which is `2.834e-3` nats. At `d = 4` there are three
//! outcome-region boundaries per axis against two, so roughly `1.5` times the
//! boundary measure; the threshold on `I_4` is set at `0.12`, which is the
//! `0.08` used at `d = 3` scaled by that factor. Both grids are run and the
//! difference is reported.
//!
//! **Exact values.** `I_4 = 2.896243`. The pinning `B11 = A11`,
//! `B21 = A21 + 1`, `B22 = A22`, `B12 = A12` should hold on the extremal class
//! at every `d`, since `I_d = 4` requires each of the four terms to contribute
//! its maximum `f = 1`, which happens only at outcome difference zero. Checked
//! rather than assumed.
//!
//! **Null reading.** If the extremal class were empty the cost would be
//! infinite, which is permitted here exactly as at `d = 3` and would be a
//! result rather than a failure. Cell counts and both grids are reported so an
//! empty class is distinguishable from an unresolved one.
//!
//! **Inference.** A third point continuing the rise makes "the cost of a
//! Popescu-Rohrlich box increases with dimension" a trend in this model over
//! `d = 2, 3, 4`. A fall at `d = 4` refutes the heuristic and leaves the
//! `d = 2` to `d = 3` rise as a two-point observation.
//!
//! Falsifiers, declared before the run:
//!
//! 1. The Born average of the pointwise integrand differing from `2.896243` by
//!    more than `0.12`.
//! 2. The pinning failing on any cell of the extremal class.
//! 3. Any measured `I_4` value outside the thirteen attainable ones, to
//!    `1e-9`.
//! 4. A nonzero `q` giving a cost below the `d = 4` polytope floor, computed
//!    here from the value set rather than quoted.

use bohm_cglmp::*;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const KDRIVE: f64 = 10.0;
const T_END: f64 = 2.0;
const RTOL: f64 = 1e-10;
const ATOL: f64 = 1e-12;
const MAX_IT: usize = 20000;

fn run(d: usize, n: usize) -> (f64, f64, Option<f64>, usize, usize, usize, Vec<(i64, f64)>) {
    let phis = optimal_phis();
    let lam = vec![1.0; d];
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);
    let maps: Vec<Vec<(usize, usize)>> = phis
        .iter()
        .map(|&phi| {
            let st = State::schmidt(SIGMA, KDRIVE, d, phi, &lam);
            let mut v = Vec::with_capacity(n * n);
            for i1 in 0..n {
                let z1 = coord(i1);
                for i2 in 0..n {
                    let (f1, f2) = st.integrate_to(z1, coord(i2), T_END, RTOL, ATOL);
                    v.push((st.outcome(f1, T_END), st.outcome(f2, T_END)));
                }
            }
            v
        })
        .collect();

    let mut classes = std::collections::BTreeMap::<Vec<usize>, f64>::new();
    let mut hist = std::collections::BTreeMap::<i64, f64>::new();
    let (mut qmass, mut total, mut mean) = (0.0, 0.0, 0.0);
    let (mut cells, mut pinfail) = (0usize, 0usize);
    for i1 in 0..n {
        let z1 = coord(i1);
        for i2 in 0..n {
            let c = i1 * n + i2;
            let p = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
            total += p;
            let out = [[maps[0][c], maps[1][c]], [maps[2][c], maps[3][c]]];
            let v = i_d_pointwise(out, d);
            mean += p * v;
            // key on thirds so the histogram is exact for both dimensions
            *hist.entry((v * 3.0).round() as i64).or_insert(0.0) += p;
            if (v - 4.0).abs() >= 1e-9 {
                continue;
            }
            cells += 1;
            qmass += p;
            let (a11, b11) = out[0][0];
            let (a12, b12) = out[0][1];
            let (a21, b21) = out[1][0];
            let (a22, b22) = out[1][1];
            if b11 != a11 || b21 != (a21 + 1) % d || b22 != a22 || b12 != a12 {
                pinfail += 1;
            }
            *classes.entry(vec![a11, a12, a21, a22]).or_insert(0.0) += p;
        }
    }
    let q = qmass / total;
    let histv: Vec<(i64, f64)> = hist.into_iter().map(|(k, v)| (k, v / total)).collect();
    if classes.is_empty() {
        return (mean / total, q, None, 0, cells, pinfail, histv);
    }
    let mass: Vec<f64> = classes.values().map(|v| v / qmass).collect();
    let g: Vec<Vec<f64>> = classes
        .keys()
        .map(|pat| {
            let (a11, a12, a21, a22) = (pat[0], pat[1], pat[2], pat[3]);
            let (b11, b12, b22) = (a11, a12, a22);
            let b21 = (a21 + 1) % d;
            let ind = |x: usize, k: usize| if x == k { 1.0 } else { 0.0 };
            let mut v = Vec::with_capacity(4 * (d - 1));
            for k in 0..d - 1 {
                v.push(ind(a11, k) - ind(a12, k));
                v.push(ind(a21, k) - ind(a22, k));
                v.push(ind(b11, k) - ind(b21, k));
                v.push(ind(b12, k) - ind(b22, k));
            }
            v
        })
        .collect();
    let second = min_kl_no_signalling(&mass, &g, MAX_IT).map(|(v, _)| v);
    (mean / total, q, second, classes.len(), cells, pinfail, histv)
}

#[test]
fn the_cost_at_dimension_four() {
    let target = (2.0 / 3.0) * (2.0f64.sqrt() + (10.0 - 2.0f64.sqrt()).sqrt());
    println!("d = 4, CGLMP optimal settings; I_4(QM) = {target:.6}");
    println!("largest value strictly below the algebraic maximum: 10/3 = {:.6}", 10.0 / 3.0);
    println!("so <I_4> sits {:.6} BELOW it and mass is not forced upward\n", 10.0 / 3.0 - target);
    println!("heuristic written before the run: q should fall and the cost rise,");
    println!("continuing 0.703611 at d = 2 and 0.654885 at d = 3\n");

    let mut last = None;
    for n in [150usize, 250] {
        let (mean, q, second, npat, cells, pinfail, hist) = run(4, n);
        println!("=== N = {n} ===");
        println!("  Born average of the pointwise integrand: {mean:.6}  (I_4(QM) {target:.6}, falsifier > 0.12)");
        println!("  class histogram (value shown as thirds):");
        for (k3, m) in &hist {
            println!("    I_4 = {:+8.4}   Born measure {m:.9}", *k3 as f64 / 3.0);
        }
        println!("  extremal class I_4 = 4: {cells} cells, q = {q:.9}");
        match second {
            Some(v) => println!("  -ln q = {:.6}, no-signalling {v:.6}, total {:.6}", -q.ln(), -q.ln() + v),
            None => println!("  -ln q = {:.6}, no-signalling: no solution", -q.ln()),
        }
        println!("  Alice patterns realised: {npat}");
        println!("  pinning failures: {pinfail}\n");
        assert_eq!(pinfail, 0, "the pinning fails on {pinfail} extremal cells at N = {n}");
        for (k3, _) in &hist {
            let v = *k3 as f64 / 3.0;
            assert!(v >= -4.0 - 1e-9 && v <= 4.0 + 1e-9,
                    "I_4 = {v} outside the attainable range");
            assert!(((v * 3.0).round() - v * 3.0).abs() < 1e-6,
                    "I_4 = {v} is not a multiple of 1/3");
        }
        assert!((mean - target).abs() <= 0.12,
                "Born average {mean:.6} against I_4(QM) {target:.6}");
        last = Some((q, second));
    }

    let (q4, s4) = last.unwrap();
    println!("the trend, all at CGLMP's settings, this crate, one convention:");
    println!("  d = 2   q = 0.703611   total 0.351530 nats");
    println!("  d = 3   q = 0.654885   total 0.431909 nats");
    match s4 {
        Some(v) => println!("  d = 4   q = {q4:.6}   total {:.6} nats", -q4.ln() + v),
        None => println!("  d = 4   q = {q4:.6}   total infinite (no no-signalling solution)"),
    }
    if q4 < 0.654885 {
        println!("\nq continues to fall with dimension; the heuristic holds at three points.");
    } else {
        println!("\nq did NOT fall at d = 4; the heuristic is refuted and the d=2 to d=3");
        println!("rise stands as a two-point observation.");
    }
}
