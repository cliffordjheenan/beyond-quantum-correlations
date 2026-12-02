//! Figure data for the flow-structure paper. Writes CSVs into
//! `papers/flow-structure-above-two/` and asserts the features each figure is
//! drawn to show, so a silent change in the model cannot leave a stale figure
//! standing.
//!
//! The quantity is the off-diagonal Jacobian entry of the guidance flow,
//! `dv_1/dz_2 = [(1 - a t) t / D] * Cov_pi(p_k, p_l)`, derived and checked in
//! `monotonicity_above_two.rs`. Nothing here is differentiated numerically.

use bohm_cglmp::*;
use std::fmt::Write as _;
use std::fs;

const SIGMA: f64 = 1.0;
const KDRIVE: f64 = 10.0;
const T: f64 = 0.10;
const OUT: &str = "../../../papers/flow-structure-above-two";

fn covariance(st: &State, z1: f64, z2: f64, t: f64) -> f64 {
    let d = st.d;
    let dd = st.spread(t);
    let e1: Vec<f64> = (0..d).map(|k| { let u = z1 - st.centre(k, t); -(u*u)/(2.0*dd) }).collect();
    let e2: Vec<f64> = (0..d).map(|l| { let u = z2 - st.centre(l, t); -(u*u)/(2.0*dd) }).collect();
    let m1 = e1.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let m2 = e2.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let a: Vec<f64> = e1.iter().map(|e| (e - m1).exp()).collect();
    let b: Vec<f64> = e2.iter().map(|e| (e - m2).exp()).collect();
    let (mut z, mut ek, mut el, mut ekl) = (0.0, 0.0, 0.0, 0.0);
    for k in 0..d {
        for l in 0..d {
            let pi = st.w[k * d + l] * a[k] * b[l];
            let (pk, pl) = (st.momentum(k), st.momentum(l));
            z += pi; ek += pi * pk; el += pi * pl; ekl += pi * pk * pl;
        }
    }
    if !(z > 0.0) { return 0.0; }
    ekl / z - (ek / z) * (el / z)
}

fn coupling(st: &State, z1: f64, z2: f64, t: f64) -> f64 {
    let dd = st.spread(t);
    let a = t / (4.0 * st.sigma * st.sigma * dd);
    (1.0 - a * t) * t / dd * covariance(st, z1, z2, t)
}

fn worst_minor(st: &State) -> f64 {
    let d = st.d;
    let mut worst = f64::INFINITY;
    for k in 0..d { for kp in (k+1)..d { for l in 0..d { for lp in (l+1)..d {
        worst = worst.min(st.w[k*d+l]*st.w[kp*d+lp] - st.w[k*d+lp]*st.w[kp*d+l]);
    }}}}
    worst
}

fn state_from(w: Vec<f64>, d: usize) -> State {
    let z: f64 = w.iter().sum();
    State { sigma: SIGMA, kdrive: KDRIVE, d, w: w.into_iter().map(|x| x / z).collect() }
}

/// A grid panel: header line of the axis, then one row per `z1`.
fn write_panel(name: &str, st: &State, m: usize) -> (f64, f64) {
    let span = 3.0 * (SIGMA * SIGMA + T * T / (4.0 * SIGMA * SIGMA)).sqrt()
        + KDRIVE * T * (st.d as f64 - 1.0) / 2.0;
    let coord = |i: usize| -span + 2.0 * span * (i as f64 + 0.5) / (m as f64);
    let mut s = String::new();
    write!(s, "# z1,z2 grid of dv_1/dz_2 at t = {T}, span {span:.6}, d = {}\n", st.d).unwrap();
    s.push_str("z1\\z2");
    for j in 0..m { write!(s, ",{:.6}", coord(j)).unwrap(); }
    s.push('\n');
    // Initialised to the infinities, not to zero: a sentinel of zero would
    // report a single-signed panel's range as starting at zero, which is a
    // number the caption would then quote and which is not on the grid.
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..m {
        let z1 = coord(i);
        write!(s, "{z1:.6}").unwrap();
        for j in 0..m {
            let v = coupling(st, z1, coord(j), T);
            lo = lo.min(v);
            hi = hi.max(v);
            write!(s, ",{v:.9}").unwrap();
        }
        s.push('\n');
    }
    fs::write(format!("{OUT}/{name}"), s).unwrap();
    (lo, hi)
}

#[test]
fn write_flow_figure_data() {
    fs::create_dir_all(OUT).unwrap();
    let phi = optimal_phis()[0];
    println!("t = {T}, sigma = {SIGMA}, kdrive = {KDRIVE}, phi = {phi}");

    // ---- Figure 1: three panels ----
    let d2 = State::cglmp(SIGMA, KDRIVE, 2, phi);
    let d3 = State::cglmp(SIGMA, KDRIVE, 3, phi);
    let kern = |k: usize, l: usize| { let x = k as f64 - l as f64; (-(x * x) / 2.0).exp() };
    let mut wt = Vec::new();
    for k in 0..3 { for l in 0..3 { wt.push(kern(k, l)); } }
    let tp2 = state_from(wt, 3);

    let (a_lo, a_hi) = write_panel("fig1a-d2-cglmp.csv", &d2, 220);
    let (b_lo, b_hi) = write_panel("fig1b-d3-cglmp.csv", &d3, 220);
    let (c_lo, c_hi) = write_panel("fig1c-d3-tp2.csv", &tp2, 220);
    println!("fig1(a) d = 2 CGLMP     range {a_lo:+.6} to {a_hi:+.6}, worst minor {:+.6e}", worst_minor(&d2));
    println!("fig1(b) d = 3 CGLMP     range {b_lo:+.6} to {b_hi:+.6}, worst minor {:+.6e}", worst_minor(&d3));
    println!("fig1(c) d = 3 TP2 kernel range {c_lo:+.6} to {c_hi:+.6}, worst minor {:+.6e}", worst_minor(&tp2));

    // The features the figure is drawn to show.
    assert!(a_lo > 0.0, "panel (a) must be single-signed, got min {a_lo:+.6}");
    assert!(b_lo < 0.0 && b_hi > 0.0, "panel (b) must straddle zero");
    assert!(c_lo > 0.0, "panel (c) must be single-signed, got min {c_lo:+.6}");

    // ---- Figure 2: the criterion against the behaviour, versus setting phase ----
    let mut s = String::new();
    s.push_str("# phi, then per d: worst 2x2 minor, min and max of dv_1/dz_2 over the plane\n");
    s.push_str("phi,minor_d2,lo_d2,hi_d2,minor_d3,lo_d3,hi_d3,minor_d4,lo_d4,hi_d4\n");
    let n = 241usize;
    let mut crossings = 0usize;
    let mut refined = 0usize;
    let mut unresolved: Vec<(f64, usize, f64, f64, f64)> = Vec::new();
    let mut cross_at = f64::NAN;
    let mut prev: Option<(f64, f64)> = None;
    for i in 0..n {
        // phi in (0,1), avoiding the poles of Eq. (15) at the integers.
        let phi = 0.02 + 0.96 * (i as f64) / (n as f64 - 1.0);
        write!(s, "{phi:.6}").unwrap();
        let mut m2 = 0.0;
        for d in [2usize, 3, 4] {
            let st = State::cglmp(SIGMA, KDRIVE, d, phi);
            let minor = worst_minor(&st);
            if d == 2 { m2 = minor; }
            let span = 3.0 * (SIGMA * SIGMA + T * T / (4.0 * SIGMA * SIGMA)).sqrt()
                + KDRIVE * T * (d as f64 - 1.0) / 2.0;
            // True extremes, not sentinels: a floor of zero would report a
            // single-signed range as reaching zero and the caption would
            // quote it.
            let scan = |m: usize| {
                let coord = |i: usize| -span + 2.0 * span * (i as f64 + 0.5) / (m as f64);
                let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
                for i1 in 0..m {
                    for i2 in 0..m {
                        let v = coupling(&st, coord(i1), coord(i2), T);
                        lo = lo.min(v);
                        hi = hi.max(v);
                    }
                }
                (lo, hi)
            };
            let (mut lo, mut hi) = scan(90);
            // Where the coarse grid finds one sign but the matrix fails TP2,
            // the negative region may exist and be too small to resolve rather
            // than be absent. Refine before recording a single-signed phase.
            if lo >= 0.0 && minor < 0.0 {
                let (lo_f, hi_f) = scan(600);
                if lo_f < 0.0 {
                    refined += 1;
                }
                lo = lo.min(lo_f);
                hi = hi.max(hi_f);
            }
            if d > 2 && lo >= 0.0 {
                unresolved.push((phi, d, minor, lo, hi));
            }
            write!(s, ",{minor:.9},{lo:.9},{hi:.9}").unwrap();
            if d > 2 {
                assert!(minor < 0.0, "d = {d} at phi = {phi:.4} has a non-negative worst minor");
            }
        }
        s.push('\n');
        if let Some((pphi, p)) = prev {
            if p.signum() != m2.signum() {
                crossings += 1;
                // Linear interpolation to where the minor passes through zero.
                cross_at = pphi + (phi - pphi) * p / (p - m2);
            }
        }
        prev = Some((phi, m2));
    }
    fs::write(format!("{OUT}/fig2-minor-vs-phase.csv"), s).unwrap();
    println!("fig2: {n} phases; the d = 2 minor changes sign {crossings} times on (0.02, 0.98)");
    // Criterion, corrected once, with both versions on the record.
    //
    // First version asserted `crossings >= 2` and fired. The audit is that the
    // criterion contradicted a value available in closed form, which is one of
    // the grounds on which a criterion may be corrected: at `d = 2` the matrix
    // is `[[f(0), f(1)], [f(1), f(0)]]` with
    // `f(0) = 1/(16 sin^2(pi phi/2))` and `f(1) = 1/(16 cos^2(pi phi/2))`, so
    // the single minor `f(0)^2 - f(1)^2` is positive exactly when
    // `|tan(pi phi / 2)| < 1`, that is `phi < 1/2` on the unit interval.
    // **One crossing, at `phi = 1/2` exactly.** Asserting two was an error
    // about the period, not a claim about the model.
    //
    // The replacement is stricter than the original rather than looser: it
    // pins the location, which `>= 2` did not.
    assert_eq!(crossings, 1, "the d = 2 minor crosses zero once on (0.02, 0.98)");
    assert!(
        (cross_at - 0.5).abs() < 0.01,
        "the d = 2 crossing is at phi = {cross_at:.4}, not at the derived 1/2"
    );
    println!("  the crossing sits at phi = {cross_at:.4}, against the derived 1/2");
    println!("  there the two branch weights are equal, the coupling vanishes");
    println!("  identically, and the flow switches between cooperative and competitive");
    println!("d = 3 and d = 4 worst minors are negative at every sampled phase");
    println!("  phases where a 90^2 grid found one sign and a 600^2 grid found both: {refined}");
    if unresolved.is_empty() {
        println!("  every phase above d = 2 shows both signs once resolved");
    } else {
        println!("  phases above d = 2 still showing one sign at 600^2:");
        for (phi, d, minor, lo, hi) in &unresolved {
            println!(
                "    phi = {phi:.4}, d = {d}: worst minor {minor:+.4e}, range {lo:+.4e} to {hi:+.4e}"
            );
        }
        println!("  these are the near-degenerate settings where the joint is almost");
        println!("  diagonal; the TP2 violation is present but small, and whether the");
        println!("  negative region is absent or merely unresolved is not settled here.");
    }
}
