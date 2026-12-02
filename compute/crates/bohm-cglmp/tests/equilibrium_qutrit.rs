//! Reduction to known physics: does the pilot-wave model reproduce CGLMP's
//! quantum value at `d = 3`?
//!
//! This is the gate on the whole crate. If the trajectories under the Born
//! distribution do not return CGLMP's published `I_3`, nothing built on this
//! model means anything, and no cost computed from it is worth running.
//!
//! Two checks, in order of increasing strength.
//!
//! **The formula.** `i_d` implements CGLMP Eq. (6) from the joint
//! probabilities of their Eq. (15). Evaluated on the maximally entangled state
//! at their optimal settings it must return the published values at three
//! dimensions. This uses no dynamics and is a check on the transcription.
//!
//! **The dynamics.** Sample the configuration plane under the Born density at
//! `t = 0`, integrate every trajectory under the guidance law for each of the
//! four setting pairs, read each outcome as the nearest branch centre, and
//! accumulate the joint frequencies. Equivariance says these must reproduce
//! Eq. (15), and hence `I_3`. This is a check on the model.
//!
//! # Why the initial distribution is the same for all four setting pairs
//!
//! At `t = 0` every branch centre is at the origin, so
//! `|psi|^2 = (sum_{kl} |c_{kl}|^2) G(z)` and the sum is one. **The initial
//! Born density is a single Gaussian of width `sigma`, independent of the
//! settings**, exactly as at `d = 2`. So one grid of initial conditions serves
//! all four setting pairs, and any difference between them is dynamics rather
//! than sampling.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** `I_3` lies in `[-4, 4]` with local bound 2 and quantum value
//! `4 / (6 sqrt 3 - 9) = 2.872934`. Each joint probability lies in `[0, 1]`;
//! at these settings the nine entries range over roughly `0.02` to `0.28`.
//!
//! **Estimator noise, and where the threshold comes from.** The error is
//! dominated by grid cells straddling an outcome-region boundary, and falls as
//! the cell spacing, order `1.0`, measured for the `d = 2` crate in
//! `bohm-chsh/tests/convergence.rs`. That crate bounds `|S|` at `0.04` from
//! `2 sqrt 2` on the identical grid -- `HALF = 5`, `N = 400`, `sigma = 1`.
//! `I_3` is the same kind of functional of an outcome map on the same
//! configuration space, but at `d = 3` there are **two** region boundaries per
//! axis instead of one, so roughly twice the boundary measure and twice the
//! error. **The threshold is therefore `0.08`, and it is transferred from a
//! measured precedent by a stated argument rather than chosen.** The
//! trajectory integrator contributes nothing at this scale: `rtol = 1e-10`,
//! `atol = 1e-12`.
//!
//! The two-grid difference is measured and printed so the claim is checkable.
//!
//! **Exact values.** `I_2 = 2 sqrt 2 = 2.828427`,
//! `I_3 = 4/(6 sqrt 3 - 9) = 2.872934`,
//! `I_4 = (2/3)(sqrt 2 + sqrt(10 - sqrt 2)) = 2.896243`. The joint
//! probabilities sum to one at every `d`.
//!
//! **Null reading.** If the outcome map returned a constant, or if the
//! trajectories never left their starting cell, the joint table would be a
//! product and `I_3` would fall to its local value of at most 2, well below
//! `2.872934` and separated from it by eleven threshold widths. The joint
//! table is printed so a degenerate one is visible rather than inferred.
//!
//! **Inference.** Agreement establishes that the guidance law, the branch
//! construction and the nearest-centre outcome rule together reproduce the
//! quantum predictions this model is supposed to reproduce, which is the
//! precondition for pricing anything with it. Disagreement means the model is
//! wired wrongly and the cost work does not start.
//!
//! Falsifiers, declared before the run:
//!
//! 1. `i_d` differing from any of the three published values by more than
//!    `1e-6`, which is a transcription check and needs no tolerance beyond
//!    floating point.
//! 2. The joint probabilities failing to sum to one at any `d` to `1e-12`.
//! 3. `I_3` from the trajectories differing from `2.872934` by more than
//!    `0.08` at `N = 400`.
//! 4. Any entry of the measured joint table differing from Eq. (15) by more
//!    than `0.02`, which is the `d = 2` crate's single-correlator resolution
//!    of `0.007` scaled by the same factor of two, rounded up.

use bohm_cglmp::*;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const KDRIVE: f64 = 10.0;
const T_END: f64 = 2.0;
const RTOL: f64 = 1e-10;
const ATOL: f64 = 1e-12;

/// Measured joint table for one setting pair, and the Born-weighted totals.
fn measured_joint(phi: f64, d: usize, n: usize) -> Vec<f64> {
    let st = State::cglmp(SIGMA, KDRIVE, d, phi);
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);
    let mut table = vec![0.0; d * d];
    let mut total = 0.0;
    for i1 in 0..n {
        let z1 = coord(i1);
        for i2 in 0..n {
            let z2 = coord(i2);
            let p = (-(z1 * z1 + z2 * z2) / (2.0 * SIGMA * SIGMA)).exp();
            let (f1, f2) = st.integrate_to(z1, z2, T_END, RTOL, ATOL);
            let k = st.outcome(f1, T_END);
            let l = st.outcome(f2, T_END);
            table[k * d + l] += p;
            total += p;
        }
    }
    for v in table.iter_mut() {
        *v /= total;
    }
    table
}

/// `I_d` assembled from four measured joint tables.
fn i_d_measured(tables: &[Vec<f64>; 4], d: usize) -> f64 {
    // P(A_a = B_b + c) from a measured table.
    let shift = |t: &Vec<f64>, c: i64| -> f64 {
        (0..d)
            .map(|j| t[(((j as i64 + c).rem_euclid(d as i64)) as usize) * d + j])
            .sum()
    };
    let (t11, t12, t21, t22) = (&tables[0], &tables[1], &tables[2], &tables[3]);
    let mut total = 0.0;
    for k in 0..d / 2 {
        let w = 1.0 - 2.0 * k as f64 / (d as f64 - 1.0);
        let ki = k as i64;
        let plus = shift(t11, ki) + shift(t21, -(ki + 1)) + shift(t22, ki) + shift(t12, -ki);
        let minus =
            shift(t11, -(ki + 1)) + shift(t21, ki) + shift(t22, -(ki + 1)) + shift(t12, ki + 1);
        total += w * (plus - minus);
    }
    total
}

#[test]
fn the_formula_reproduces_the_published_quantum_values() {
    let phis = optimal_phis();
    let want = [
        (2usize, 2.0 * 2.0f64.sqrt()),
        (3, 4.0 / (6.0 * 3.0f64.sqrt() - 9.0)),
        (4, (2.0 / 3.0) * (2.0f64.sqrt() + (10.0 - 2.0f64.sqrt()).sqrt())),
    ];
    println!("CGLMP optimal settings alpha = {ALPHA:?}, beta = {BETA:?}");
    println!("setting phases phi = {phis:?}\n");
    for (d, target) in want {
        let got = i_d(phis, d);
        let mass: f64 = (0..d).flat_map(|k| (0..d).map(move |l| (k, l)))
            .map(|(k, l)| joint(k, l, phis[0], d)).sum();
        println!("d = {d}: I_d = {got:.6}   published {target:.6}   difference {:.3e}",
                 (got - target).abs());
        println!("        joint probabilities sum to {mass:.12}");
        assert!((got - target).abs() <= 1e-6,
                "d = {d}: I_d = {got:.9} against the published {target:.9}");
        assert!((mass - 1.0).abs() <= 1e-12,
                "d = {d}: joint probabilities sum to {mass:.12}, not 1");
    }
}

#[test]
fn the_trajectories_reproduce_the_quantum_value_at_d_three() {
    let d = 3usize;
    let phis = optimal_phis();
    let target = 4.0 / (6.0 * 3.0f64.sqrt() - 9.0);
    println!("d = 3, sigma = {SIGMA}, kdrive = {KDRIVE}, t_end = {T_END}, half = {HALF}");
    println!("branch centres at t_end: {:?}",
             (0..d).map(|k| State::cglmp(SIGMA, KDRIVE, d, 0.25).centre(k, T_END))
                   .collect::<Vec<_>>());
    println!("outcome-region boundaries at +/- {}\n", KDRIVE * T_END / 2.0);

    let mut results = Vec::new();
    for n in [200usize, 400] {
        let tables: [Vec<f64>; 4] = std::array::from_fn(|i| measured_joint(phis[i], d, n));
        let got = i_d_measured(&tables, d);
        println!("=== N = {n} ===");
        println!("measured joint table for phi = {:.4} (first setting pair):", phis[0]);
        let mut worst = 0.0f64;
        for k in 0..d {
            let row: Vec<String> = (0..d).map(|l| format!("{:.6}", tables[0][k * d + l])).collect();
            let pred: Vec<String> = (0..d).map(|l| format!("{:.6}", joint(k, l, phis[0], d))).collect();
            println!("  k = {k}: measured [{}]", row.join(", "));
            println!("           Eq.(15) [{}]", pred.join(", "));
            for l in 0..d {
                worst = worst.max((tables[0][k * d + l] - joint(k, l, phis[0], d)).abs());
            }
        }
        println!("worst entry deviation {worst:.6}   (falsifier > 0.02)");
        println!("I_3 measured {got:.6}   published {target:.6}   difference {:.6}",
                 (got - target).abs());
        println!("local bound 2, algebraic maximum 4\n");
        results.push((n, got, worst));
    }

    let (_, i200, _) = results[0];
    let (_, i400, worst400) = results[1];
    println!("two-grid difference in I_3: {:.6}  (the estimator noise, reported not bounded)",
             (i200 - i400).abs());
    println!("threshold 0.08, transferred from the d = 2 crate's 0.04 on |S| at the same grid,");
    println!("doubled for the second outcome-region boundary per axis");

    assert!((i400 - target).abs() <= 0.08,
            "I_3 = {i400:.6} against the published {target:.6}");
    assert!(worst400 <= 0.02,
            "worst joint-table entry deviation {worst400:.6}");
    assert!(i400 > 2.0,
            "I_3 = {i400:.6} does not exceed the local bound of 2; the model shows no nonlocality");
}
