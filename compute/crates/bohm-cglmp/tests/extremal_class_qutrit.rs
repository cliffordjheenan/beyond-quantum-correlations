//! Is a Popescu-Rohrlich box attainable at finite kinematic cost at `d = 3`?
//!
//! This is the question task E exists to ask, and **it is a test of
//! attainability rather than a measurement of a cost known to exist.** Both
//! outcomes are permitted by everything derived so far and neither is a defect.
//!
//! # Why the answer is not forced, unlike at `d = 2`
//!
//! `bohm-chsh/tests/polytope_window.rs` derives, from `sum_w P(w) = 1` and
//! `S = sum_w w P(w)` alone, that mass is forced into the extremal class
//! whenever the ensemble value exceeds the largest non-extremal value. At
//! `d = 2` the integrand takes only even values, so the largest value below
//! the algebraic maximum is `2`, and `<I_2> = 2.828427` exceeds it: `q` is
//! bounded below and the cost is bounded above.
//!
//! At `d = 3` the value `3` exists and `<I_3> = 2.872934 < 3`. **The Born
//! measure is under no algebraic obligation to populate the extremal class at
//! all**, since the ensemble average is reachable using only the non-extremal
//! values. The lower bound on `q` is vacuous and the ceiling on the cost
//! vanishes, which `bohm-chsh/tests/polytope_window_qutrit.rs` already
//! computed without dynamics.
//!
//! So `q = 0` and an infinite cost is a permitted outcome here, and it would
//! be the sharp form of the vanishing ceiling rather than a numerical failure.
//! **It would not, however, be established by a single grid.** A class of
//! small but positive measure is indistinguishable from an empty one at finite
//! resolution, which is why cell counts and two grids are reported below and
//! why no claim of emptiness is made from one run.
//!
//! # The integrand, and the sign convention which is not `bohm-chsh`'s
//!
//! Enumerating all `d^4` local deterministic assignments gives the
//! pointwise-attainable values `{-2, +2}` at `d = 2` and `{-4, -1, +2}` at
//! `d = 3`; the maximum is `2` at both, which is CGLMP's local bound. At
//! `d = 2` neither `+4` nor `-4` is locally attainable, so `bohm-chsh`
//! reaching `-4` signals its nonlocality and the sign is an accident of its
//! setting convention. **At `d = 3` the value `-4` IS locally attainable**, by
//! three of eighty-one assignments, so a class defined there would price
//! nothing. The extremal class here is `I_3 = +4`, the algebraic maximum, which
//! no local assignment reaches at any `d`.
//!
//! With all eight outcomes free -- which is what a signalling assignment
//! allows, and what the per-setting-pair outcome maps produce -- the value set
//! is the five even integers at `d = 2` and all nine integers at `d = 3`, and
//! `I_3 = +4` is reached by `81` of the `6561` assignments. It is therefore not
//! excluded a priori.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** `I_3` is integer-valued on `[-4, 4]` pointwise. Its Born average
//! must be the ensemble value `4/(6 sqrt 3 - 9) = 2.872934`, already
//! reproduced to `6.23e-4` by `tests/equilibrium_qutrit.rs` at this grid. `q`
//! is a Born measure in `[0, 1]`.
//!
//! **Estimator noise.** Measured in `tests/equilibrium_qutrit.rs`: the
//! two-grid difference in `I_3` between `N = 200` and `N = 400` is
//! `1.183e-3`. The threshold on the average here is `0.08`, transferred from
//! that file by the same argument and far above the noise. For `q` the
//! relevant resolution is one grid cell of Born weight; the smallest
//! representable nonzero `q` at `N = 400` is reported in the output so a
//! measured `q` can be compared against it rather than against zero.
//!
//! **Exact values.** `<I_3> = 2.872934` by CGLMP. The polytope floor on the
//! cost at `d = 3` is `0.151850` nats, equivalently `q <= 0.859164`, from
//! `bohm-chsh/tests/polytope_window_qutrit.rs`. There is **no** upper bound on
//! the cost and therefore no lower bound on `q`.
//!
//! **Null reading.** If the outcome maps were setting-independent -- if
//! Alice's outcome did not depend on Bob's setting -- the assignment would be
//! local, the value set would collapse to `{-4, -1, +2}`, and `I_3 = +4` would
//! be unreachable by construction rather than by dynamics. The measured value
//! set is printed in full so that collapse is visible rather than inferred,
//! and the fraction of cells whose outcome depends on the far setting is
//! reported as the direct null test.
//!
//! **Inference.** A nonzero `q` respecting the polytope floor gives the first
//! kinematic cost of a Popescu-Rohrlich box at `d = 3`. A `q` at or below the
//! single-cell resolution establishes nothing on its own and sets up a
//! convergence study, exactly as the `d = 2` boundary sets required.
//!
//! Falsifiers, declared before the run:
//!
//! 1. The Born average of the pointwise integrand differing from `2.872934` by
//!    more than `0.08`. This is the consistency check that the pointwise
//!    integrand is the same object as the ensemble expression already
//!    verified.
//! 2. Any value outside the nine integers `-4..4` appearing in the histogram.
//! 3. A nonzero `q` exceeding `0.859164`, which would violate the polytope
//!    floor derived without dynamics.
//! 4. The far-setting dependence being absent everywhere, which would mean the
//!    model is local and the extremal class empty by construction.

use bohm_cglmp::*;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const KDRIVE: f64 = 10.0;
const T_END: f64 = 2.0;
const RTOL: f64 = 1e-10;
const ATOL: f64 = 1e-12;
const D: usize = 3;

fn outcomes(phi: f64, n: usize) -> Vec<(usize, usize)> {
    let st = State::cglmp(SIGMA, KDRIVE, D, phi);
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);
    let mut v = Vec::with_capacity(n * n);
    for i1 in 0..n {
        let z1 = coord(i1);
        for i2 in 0..n {
            let (f1, f2) = st.integrate_to(z1, coord(i2), T_END, RTOL, ATOL);
            v.push((st.outcome(f1, T_END), st.outcome(f2, T_END)));
        }
    }
    v
}

fn run(n: usize) -> (f64, std::collections::BTreeMap<i64, f64>, usize, f64, f64, usize) {
    let phis = optimal_phis();
    let maps: Vec<Vec<(usize, usize)>> = phis.iter().map(|&p| outcomes(p, n)).collect();
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);

    let mut hist = std::collections::BTreeMap::<i64, f64>::new();
    let mut total = 0.0;
    let mut mean = 0.0;
    let mut extremal_cells = 0usize;
    let mut extremal_mass = 0.0;
    let mut context_cells = 0usize;
    let mut min_weight = f64::INFINITY;

    for i1 in 0..n {
        let z1 = coord(i1);
        for i2 in 0..n {
            let c = i1 * n + i2;
            let z2 = coord(i2);
            let p = (-(z1 * z1 + z2 * z2) / (2.0 * SIGMA * SIGMA)).exp();
            // maps are indexed (a1b1, a1b2, a2b1, a2b2) as optimal_phis orders them
            let out = [[maps[0][c], maps[1][c]], [maps[2][c], maps[3][c]]];
            // does Alice's or Bob's outcome depend on the far setting here?
            if out[0][0].0 != out[0][1].0
                || out[1][0].0 != out[1][1].0
                || out[0][0].1 != out[1][0].1
                || out[0][1].1 != out[1][1].1
            {
                context_cells += 1;
            }
            let v = i_d_pointwise(out, D);
            let key = v.round() as i64;
            *hist.entry(key).or_insert(0.0) += p;
            mean += p * v;
            total += p;
            if key == 4 {
                extremal_cells += 1;
                extremal_mass += p;
            }
            if p < min_weight {
                min_weight = p;
            }
        }
    }
    for v in hist.values_mut() {
        *v /= total;
    }
    (
        mean / total,
        hist,
        extremal_cells,
        extremal_mass / total,
        min_weight / total,
        context_cells,
    )
}

#[test]
fn is_a_pr_box_attainable_at_finite_cost_at_d_three() {
    let target = 4.0 / (6.0 * 3.0f64.sqrt() - 9.0);
    let floor_cost = 0.151850_f64;
    let q_ceiling = (-floor_cost).exp();
    println!("d = 3, CGLMP optimal settings, N = 400 and 200");
    println!("ensemble I_3 = {target:.6}; polytope floor on the cost {floor_cost:.6} nats,");
    println!("equivalently q <= {q_ceiling:.6}. No upper bound on the cost exists at d = 3.\n");

    let mut results = Vec::new();
    for n in [200usize, 400] {
        let (mean, hist, cells, q, min_w, ctx) = run(n);
        println!("=== N = {n} ===");
        println!("  Born average of the pointwise integrand: {mean:.6}   (ensemble {target:.6}, falsifier > 0.08)");
        println!("  class histogram:");
        for (v, m) in &hist {
            println!("    I_3 = {v:+2}   Born measure {m:.9}");
        }
        println!("  extremal class I_3 = +4: {cells} cells, Born measure {q:.9}");
        println!("  smallest single-cell Born weight on this grid: {min_w:.3e}");
        if q > 0.0 {
            println!("  cost -ln q = {:.6} nats   (polytope floor {floor_cost:.6})", -q.ln());
        } else {
            println!("  cost -ln q = infinite on this grid");
        }
        println!("  cells whose outcome depends on the far setting: {} of {}   ({:.4} of cells)\n",
                 ctx, n * n, ctx as f64 / (n * n) as f64);
        results.push((n, mean, hist, cells, q, ctx));
    }

    let (_, mean400, hist400, cells400, q400, ctx400) = &results[1];
    for v in hist400.keys() {
        assert!((-4..=4).contains(v), "I_3 = {v} outside the nine attainable integers");
    }
    assert!((mean400 - target).abs() <= 0.08,
            "Born average {mean400:.6} against the ensemble value {target:.6}");
    if *q400 > 0.0 {
        assert!(*q400 <= q_ceiling,
                "q = {q400:.9} exceeds the polytope ceiling {q_ceiling:.6}, so the cost is below the derived floor");
    }
    assert!(*ctx400 > 0,
            "null test: no cell's outcome depends on the far setting, so the assignment is local, \
             the value set collapses to the local one, and the extremal class is empty by \
             construction rather than by dynamics");
    println!("extremal cells at N = 400: {cells400}; contextual cells: {ctx400}");
}
