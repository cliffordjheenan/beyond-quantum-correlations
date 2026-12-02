//! Does the second paper's monotonicity survive above two outcomes per wing?
//!
//! The second paper obtains that the two-particle guidance flow on the
//! configuration plane is monotone at `d = 2`, because the off-diagonal
//! entries of its Jacobian carry a single sign over the whole plane. The
//! Moebius reduction that exhibited that sign is specific to two outcomes.
//! The configuration space is still the plane at `d = 3`, so the Jacobian is
//! still `2 x 2` and the question is still well posed.
//!
//! # The identity this file rests on
//!
//! The outcome states are orthogonal and each branch Gaussian separates, so
//! branch `(k,l)` contributes `w_kl A_k(z1) B_l(z2)` to the density with
//! `A_k = exp(-(z1 - p_k t)^2 / 2D)` and `B_l = exp(-(z2 - p_l t)^2 / 2D)`.
//! With `M_k(z2) = sum_l w_kl B_l(z2)` the first guidance velocity is a
//! weighted average of branch velocities `u_k(z1) = p_k + a (z1 - p_k t)`
//! under `pi_k proportional to A_k M_k`, so
//!
//! ```text
//!     v_1 = (1 - a t) <p_k> + a z1,   v_2 = (1 - a t) <p_l> + a z2
//!
//!     dv_1/dz_2 = dv_2/dz_1 = [ (1 - a t) t / D ] * Cov_pi( p_k , p_l )
//! ```
//!
//! with every average over the **joint** local branch weight
//! `pi_kl proportional to w_kl A_k(z1) B_l(z2)`, and `1 - a t =
//! 4 sigma^4/(4 sigma^4 + t^2) > 0`. **The sign of the nonlocal coupling is the
//! sign of the local covariance between the two wings' branch momenta.**
//! Nothing is differentiated numerically to obtain it.
//!
//! A covariance is symmetric, so **the two off-diagonal Jacobian entries are
//! the same number**: the flow is curl-free and monotonicity is one condition
//! rather than two. An earlier version of this file computed the second entry
//! by transposing `w` while leaving the coordinates alone, which is not the
//! transposed problem, and printed two numbers that differed by 1.2 per cent
//! where the truth is that they are equal. The check below differences the
//! other velocity component in the other coordinate.
//!
//! By the tower property `Cov_pi(p_k, p_l) = Cov_k(p_k, <p>_k)` with
//! `<p>_k = sum_l w_kl B_l p_l / sum_l w_kl B_l` the conditional mean of the
//! far wing's momentum, which is the form the Chebyshev argument uses.
//!
//! Since `p_k` is increasing in `k` by construction, Chebyshev's sum
//! inequality makes the covariance non-negative under *any* weights whenever
//! `<p>_k` is non-decreasing in `k`, which holds for every `z2` when `w` is
//! totally positive of order 2. At `d = 2` that is the single minor
//! `w_00 w_11 - w_01 w_10`, which is the second paper's condition reached by
//! another route.
//!
//! `joint(k,l,phi,d)` depends only on `(k - l) mod d`, so `w` is a circulant.
//! At `d = 3` three of its minors are `f(0)^2 - f(1)f(2)`, `f(2)^2 - f(0)f(1)`
//! and `f(1)^2 - f(0)f(2)`, and the product of the three subtracted terms
//! equals the product of the three leading terms, so all three are
//! non-negative only if all three vanish, forcing `f(0) = f(1) = f(2)`. **A
//! circulant of unequal entries is never TP2 above `d = 2`**, by arithmetic.
//! TP2 is sufficient and not necessary, so that does not settle the sign; the
//! search below does.
//!
//! # The bounded quantity, before the threshold
//!
//! **Where the signal lives, computed before the sampling region is chosen.**
//! The coupling can only be seen where more than one branch has amplitude. At
//! time `t` the centres sit at `(k - (d-1)/2) K t` with width
//! `sqrt(sigma^2 + t^2/4 sigma^2)`. At `t = 1` and `K = 10` the separation is
//! `10` against a width of `1.12`, so a region near the origin holds one
//! branch and the coupling is zero for a trivial reason. Sampling is therefore
//! at `t = 0.02` and `t = 0.10`, where separations are `0.2` and
//! `1.0` against a width near `1`. Section 0 prints the scale actually found.
//!
//! **Noise.** The covariance form is a finite sum of exponentials in double
//! precision, so its own error is at roundoff. Section 2 measures the residual
//! between it and a central difference of `State::velocity`, and **the
//! eligibility floor for a sign witness is one hundred times that measured
//! residual** rather than a round number chosen in advance.
//!
//! **Null reading of the quantity.** For a product state `w_kl = r_k s_l` the
//! conditional mean `<p>_k` does not depend on `k`, so the covariance is
//! identically zero. Section 3 checks it.
//!
//! **Null reading of the check.** A sign change is manufacturable by sampling
//! where the covariance is numerically zero, since the sign of a rounding
//! error is arbitrary; the floor is what guards that. It is also
//! manufacturable by searching so wide a region that only tails are involved,
//! so witness positions are printed relative to the branch centres. **And the
//! identical search is run at `d = 2`, where the answer is known: a sign
//! change there would convict the search, not the model.**
//!
//! **Inference.** If both signs occur above the floor at `d = 3`, then no
//! reversal of one coordinate makes the Jacobian Metzler, so the second
//! paper's conclusion does not extend, and the obstruction is identified
//! rather than merely observed. The third paper measured the *absolute value*
//! `<|dv_1/dz_2|>` and so carries no information about the sign.
//!
//! Falsifier, declared before the run: **the claim that the flow fails
//! monotonicity at `d = 3` is falsified if the covariance keeps one sign over
//! the searched region**, that is, if no pair of eligible points of opposite
//! sign is found.

use bohm_cglmp::*;

const SIGMA: f64 = 1.0;
const KDRIVE: f64 = 10.0;
const H: f64 = 1e-4;
const TIMES: [f64; 2] = [0.02, 0.10];

/// `Cov_pi(p_k, p_l)`, exactly, with no numerical differentiation, where
/// `pi_kl` is proportional to `w_kl A_k(z1) B_l(z2)` -- the local weight on
/// the joint branch index.
///
/// This is symmetric in the two wings by construction, which is the content of
/// the identity below: **both off-diagonal Jacobian entries are this same
/// number**, so the flow is curl-free and monotonicity is one condition rather
/// than two. By the tower property it equals `Cov_k(p_k, <p>_k)` with `<p>_k`
/// the conditional mean of the far wing's momentum, which is the form the
/// Chebyshev argument uses.
fn covariance(st: &State, z1: f64, z2: f64, t: f64) -> f64 {
    let d = st.d;
    let dd = st.spread(t);
    // Exponents are shifted by their maxima before exponentiating. A common
    // shift multiplies every A_k, or every B_l, by one factor, which cancels
    // in pi_kl, so the shift changes nothing but the exponent range. Without
    // it the far branches underflow at moderate K t.
    let e1: Vec<f64> = (0..d)
        .map(|k| {
            let u = z1 - st.centre(k, t);
            -(u * u) / (2.0 * dd)
        })
        .collect();
    let e2: Vec<f64> = (0..d)
        .map(|l| {
            let u = z2 - st.centre(l, t);
            -(u * u) / (2.0 * dd)
        })
        .collect();
    let m1 = e1.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let m2 = e2.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let a: Vec<f64> = e1.iter().map(|e| (e - m1).exp()).collect();
    let b: Vec<f64> = e2.iter().map(|e| (e - m2).exp()).collect();

    let (mut z, mut ek, mut el, mut ekl) = (0.0, 0.0, 0.0, 0.0);
    for k in 0..d {
        for l in 0..d {
            let pi = st.w[k * d + l] * a[k] * b[l];
            let (pk, pl) = (st.momentum(k), st.momentum(l));
            z += pi;
            ek += pi * pk;
            el += pi * pl;
            ekl += pi * pk * pl;
        }
    }
    if !(z > 0.0) {
        return 0.0;
    }
    ekl / z - (ek / z) * (el / z)
}

/// The off-diagonal Jacobian entry from the closed form.
fn dv1_dz2(st: &State, z1: f64, z2: f64, t: f64) -> f64 {
    let dd = st.spread(t);
    let a = t / (4.0 * SIGMA * SIGMA * dd);
    (1.0 - a * t) * t / dd * covariance(st, z1, z2, t)
}

fn span_at(t: f64, d: usize) -> f64 {
    3.0 * (SIGMA * SIGMA + t * t / (4.0 * SIGMA * SIGMA)).sqrt()
        + KDRIVE * t * (d as f64 - 1.0) / 2.0
}

/// All `2 x 2` minors of `w`; returns the most negative and where it sits.
fn worst_minor(st: &State) -> (f64, (usize, usize, usize, usize)) {
    let d = st.d;
    let mut worst = f64::INFINITY;
    let mut at = (0, 0, 0, 0);
    for k in 0..d {
        for kp in (k + 1)..d {
            for l in 0..d {
                for lp in (l + 1)..d {
                    let m = st.w[k * d + l] * st.w[kp * d + lp]
                        - st.w[k * d + lp] * st.w[kp * d + l];
                    if m < worst {
                        worst = m;
                        at = (k, kp, l, lp);
                    }
                }
            }
        }
    }
    (worst, at)
}

struct Witness {
    value: f64,
    z1: f64,
    z2: f64,
    t: f64,
}

/// Sweep the populated region at each declared time; return the most positive
/// and most negative value of `dv_1/dz_2` found, from the closed form.
fn extremes(st: &State, m: usize) -> (Witness, Witness) {
    let mut hi = Witness { value: 0.0, z1: 0.0, z2: 0.0, t: 0.0 };
    let mut lo = Witness { value: 0.0, z1: 0.0, z2: 0.0, t: 0.0 };
    for &t in TIMES.iter() {
        let span = span_at(t, st.d);
        let coord = |i: usize| -span + 2.0 * span * (i as f64 + 0.5) / (m as f64);
        for i1 in 0..m {
            let z1 = coord(i1);
            for i2 in 0..m {
                let z2 = coord(i2);
                let v = dv1_dz2(st, z1, z2, t);
                if v > hi.value {
                    hi = Witness { value: v, z1, z2, t };
                }
                if v < lo.value {
                    lo = Witness { value: v, z1, z2, t };
                }
            }
        }
    }
    (hi, lo)
}

#[test]
fn does_monotonicity_survive_above_two_outcomes() {
    let phis = optimal_phis();
    println!("CGLMP setting phases phi = {:?}", phis);
    println!("sigma = {SIGMA}, kdrive = {KDRIVE}, sampling times {TIMES:?}");
    println!();

    // ---- Section 0: the scale, before any threshold ----
    println!("=== 0. where the coupling has support ===");
    for &t in TIMES.iter() {
        let width = (SIGMA * SIGMA + t * t / (4.0 * SIGMA * SIGMA)).sqrt();
        println!(
            "  t = {:.2}: neighbour separation {:.3}, packet width {:.3}, ratio {:.3}",
            t,
            KDRIVE * t,
            width,
            KDRIVE * t / width
        );
    }
    let st3 = State::cglmp(SIGMA, KDRIVE, 3, phis[0]);
    let (hi0, lo0) = extremes(&st3, 80);
    println!(
        "  d = 3 range of dv_1/dz_2 over the sampled region: {:.6e} to {:.6e}",
        lo0.value, hi0.value
    );
    println!();

    // ---- Section 1: total positivity of the circulant ----
    println!("=== 1. TP2 minors of the squared-amplitude matrix ===");
    println!("  a matrix is TP2 when every 2x2 minor is non-negative");
    for d in 2..=4usize {
        for (i, &phi) in phis.iter().enumerate() {
            let st = State::cglmp(SIGMA, KDRIVE, d, phi);
            let (m, at) = worst_minor(&st);
            println!(
                "  d = {d}, phi[{i}] = {:+.4}: worst minor {:+.6e} at rows ({},{}) cols ({},{})  -> {}",
                phi,
                m,
                at.0,
                at.1,
                at.2,
                at.3,
                if m >= 0.0 { "TP2" } else { "not TP2" }
            );
        }
    }
    println!();
    println!("  the derivation says: never TP2 above d = 2 for unequal entries.");
    println!("  check of the product identity at d = 3, phi = 1/4:");
    {
        let f: Vec<f64> = (0..3).map(|m| joint(m, 0, phis[0], 3)).collect();
        println!("    f(0) = {:.9}, f(1) = {:.9}, f(2) = {:.9}", f[0], f[1], f[2]);
        let lhs = f[0] * f[0] * f[2] * f[2] * f[1] * f[1];
        let rhs = (f[1] * f[2]) * (f[0] * f[1]) * (f[0] * f[2]);
        println!("    product of leading terms   {:.12e}", lhs);
        println!("    product of subtracted terms {:.12e}", rhs);
        println!("    difference {:.3e}  (zero forces all three minors to vanish)", lhs - rhs);
    }
    println!();

    // ---- Section 2: the identity against a finite difference ----
    println!("=== 2. closed form against a central difference of State::velocity ===");
    let mut worst_rel: f64 = 0.0;
    let mut worst_abs: f64 = 0.0;
    let mut n_checked = 0usize;
    for d in 2..=4usize {
        let st = State::cglmp(SIGMA, KDRIVE, d, phis[0]);
        for &t in TIMES.iter() {
            let span = span_at(t, d);
            let m = 12usize;
            for i1 in 0..m {
                let z1 = -span + 2.0 * span * (i1 as f64 + 0.5) / (m as f64);
                for i2 in 0..m {
                    let z2 = -span + 2.0 * span * (i2 as f64 + 0.5) / (m as f64);
                    let (vp, _) = st.velocity(z1, z2 + H, t);
                    let (vm, _) = st.velocity(z1, z2 - H, t);
                    let fd = (vp - vm) / (2.0 * H);
                    let exact = dv1_dz2(&st, z1, z2, t);
                    let abs = (fd - exact).abs();
                    worst_abs = worst_abs.max(abs);
                    if exact.abs() > 1e-3 {
                        worst_rel = worst_rel.max(abs / exact.abs());
                    }
                    n_checked += 1;
                }
            }
        }
    }
    println!("  points checked {n_checked}");
    println!("  worst absolute residual {:.4e}", worst_abs);
    println!("  worst relative residual {:.4e}  (prediction: better than 1e-6)", worst_rel);
    assert!(
        worst_rel < 1e-6,
        "closed form disagrees with the finite difference at relative {worst_rel:.3e}"
    );

    let floor = 100.0 * worst_abs;
    println!("  eligibility floor for a sign witness = 100 x residual = {:.4e}", floor);
    println!();

    // ---- Section 3: the null, a product state ----
    println!("=== 3. null reading: a product state must give zero identically ===");
    {
        let r = [0.5, 0.3, 0.2];
        let s = [0.2, 0.5, 0.3];
        let mut w = Vec::with_capacity(9);
        for k in 0..3 {
            for l in 0..3 {
                w.push(r[k] * s[l]);
            }
        }
        let st = State { sigma: SIGMA, kdrive: KDRIVE, d: 3, w };
        let (hi, lo) = extremes(&st, 60);
        println!("  product state extremes: {:.3e} and {:.3e}", lo.value, hi.value);
        assert!(
            hi.value.abs() < 1e-12 && lo.value.abs() < 1e-12,
            "the estimator is not zero on a product state"
        );
        println!("  zero to roundoff: the estimator measures the coupling and not the mixture");
    }
    println!();

    // ---- Section 4: the control at d = 2, where the answer is known ----
    println!("=== 4. control: the identical search at d = 2 ===");
    let st2 = State::cglmp(SIGMA, KDRIVE, 2, phis[0]);
    let (m2, _) = worst_minor(&st2);
    let (hi2, lo2) = extremes(&st2, 120);
    println!("  single minor {:+.6e}  ({})", m2, if m2 >= 0.0 { "TP2" } else { "not TP2" });
    println!("  most positive {:+.6e} at z = ({:+.3}, {:+.3}), t = {:.2}", hi2.value, hi2.z1, hi2.z2, hi2.t);
    println!("  most negative {:+.6e} at z = ({:+.3}, {:+.3}), t = {:.2}", lo2.value, lo2.z1, lo2.z2, lo2.t);
    let d2_both = hi2.value > floor && -lo2.value > floor;
    println!(
        "  sign change above the floor at d = 2: {}",
        if d2_both { "YES -- the search is convicted" } else { "no" }
    );
    assert!(
        !d2_both,
        "the search reports a sign change at d = 2, where the second paper derived none"
    );
    println!();

    // ---- Section 5: the question ----
    println!("=== 5. d = 3 and d = 4 ===");
    for d in 3..=4usize {
        let st = State::cglmp(SIGMA, KDRIVE, d, phis[0]);
        let (hi, lo) = extremes(&st, 120);
        let span_hi = span_at(hi.t, d);
        let span_lo = span_at(lo.t, d);
        println!("  d = {d}:");
        println!(
            "    most positive dv_1/dz_2 {:+.6e} at z = ({:+.4}, {:+.4}), t = {:.2}, |z|/span = ({:.2}, {:.2})",
            hi.value, hi.z1, hi.z2, hi.t, hi.z1.abs() / span_hi, hi.z2.abs() / span_hi
        );
        println!(
            "    most negative dv_1/dz_2 {:+.6e} at z = ({:+.4}, {:+.4}), t = {:.2}, |z|/span = ({:.2}, {:.2})",
            lo.value, lo.z1, lo.z2, lo.t, lo.z1.abs() / span_lo, lo.z2.abs() / span_lo
        );
        let eligible = hi.value > floor && -lo.value > floor;
        println!(
            "    both witnesses above the floor {:.3e}: {}",
            floor,
            if eligible { "yes" } else { "NO" }
        );
        if eligible {
            // Confirm each witness against the finite difference directly.
            for (name, wit) in [("positive", &hi), ("negative", &lo)] {
                let (vp, _) = st.velocity(wit.z1, wit.z2 + H, wit.t);
                let (vm, _) = st.velocity(wit.z1, wit.z2 - H, wit.t);
                let fd = (vp - vm) / (2.0 * H);
                println!(
                    "      {name} witness: closed form {:+.6e}, finite difference {:+.6e}",
                    wit.value, fd
                );
                assert!(
                    fd.signum() == wit.value.signum(),
                    "witness sign disagrees between closed form and finite difference"
                );
            }
            println!("    -> dv_1/dz_2 takes both signs; the Jacobian is not Metzler");
            println!("       under either orientation, so the flow is not monotone at d = {d}");
        } else {
            println!("    -> one sign only over the searched region");
        }
        // The Jacobian's two off-diagonal entries are the same number: the
        // covariance is symmetric in the wings. Checked against the finite
        // difference of the *other* velocity component in the *other*
        // coordinate, which shares no code with the closed form.
        for (name, wit) in [("positive", &hi), ("negative", &lo)] {
            let (_, w2p) = st.velocity(wit.z1 + H, wit.z2, wit.t);
            let (_, w2m) = st.velocity(wit.z1 - H, wit.z2, wit.t);
            let fd21 = (w2p - w2m) / (2.0 * H);
            println!(
                "      {name} witness: dv_1/dz_2 {:+.6e}, dv_2/dz_1 {:+.6e}, curl {:+.3e}",
                wit.value,
                fd21,
                fd21 - wit.value
            );
            assert!(
                (fd21 - wit.value).abs() < floor,
                "the two off-diagonal entries differ by more than the floor: the flow \
                 is not curl-free and the symmetric form is wrong"
            );
        }
    }
}
