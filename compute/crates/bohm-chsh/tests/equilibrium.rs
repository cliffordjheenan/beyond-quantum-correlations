//! Equilibrium tests: the model must reproduce standard quantum mechanics
//! exactly when the distribution of initial configurations is the Born
//! distribution. These run before any non-equilibrium result is computed. If
//! any of them fails, no non-equilibrium number produced by this crate means
//! anything.
//!
//! Shared parameters, fixed here and not adjusted after seeing output:
//! packet width `sigma = 1`, Stern-Gerlach impulse `k = 10`, integration to
//! `t_end = 2`, grid half-width 5 (five initial widths), 400 points per axis,
//! adaptive tolerances `rtol = 1e-10`, `atol = 1e-12`. At `t_end` the branch
//! separation is `k * t_end = 20` against a spread of `sqrt(D) = sqrt(2)`, so
//! the four branches are separated by roughly fourteen standard deviations and
//! the sign of each final coordinate is unambiguous.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const K: f64 = 10.0;
const T_END: f64 = 2.0;
const HALF: f64 = 5.0;
const N: usize = 400;
const RTOL: f64 = 1e-10;
const ATOL: f64 = 1e-12;

fn map_for(a: f64, b: f64) -> OutcomeMap {
    let s = Settings { a, b };
    let state = State {
        sigma: SIGMA,
        k: K,
        c: amplitudes(s),
        drive: Drive::Impulse,
    };
    OutcomeMap::build(state, HALF, N, T_END, RTOL, ATOL)
}

/// Equivariance. Under the Born distribution of initial configurations,
/// `rho = |psi(z1,z2,0)|^2`, which for this state is a product Gaussian of
/// variance `sigma^2`, the correlator must equal the singlet prediction
/// `E(a,b) = -cos(a - b)`.
///
/// Falsifier, declared before the first run and unchanged since: any of the
/// four correlators deviating from `-cos(a - b)` by more than 0.02 in absolute
/// value. The outcome field is piecewise constant on regions separated by
/// curves, so midpoint quadrature of it converges at first order in the grid
/// spacing; `tests/convergence.rs` measures that order as 1.0000 over a
/// four-point refinement sequence and identifies the error as the row of cells
/// straddling the outcome boundary. At 200 points per axis the worst case
/// (`a = b`, where the exact correlator is -1 and every misassigned cell costs
/// 2) came to 0.028 and failed this threshold; the resolution was raised to
/// 400 rather than the threshold lowered, which the measured first-order
/// convergence predicts brings it to 0.014.
#[test]
fn born_distribution_reproduces_singlet_correlation() {
    let rho = gaussian(SIGMA * SIGMA);
    let angles = [
        (0.0, std::f64::consts::FRAC_PI_4),
        (0.0, -std::f64::consts::FRAC_PI_4),
        (std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_4),
        (std::f64::consts::FRAC_PI_2, -std::f64::consts::FRAC_PI_4),
        (0.0, 0.0),
        (0.0, std::f64::consts::PI),
    ];
    let mut worst = 0.0_f64;
    for (a, b) in angles {
        let m = map_for(a, b);
        let e = m.correlator(&rho);
        let want = -(a - b).cos();
        let err = (e - want).abs();
        println!(
            "a = {a:+.4}  b = {b:+.4}   E = {e:+.6}   -cos(a-b) = {want:+.6}   \
             err = {err:.6}   underflow = {:.3e}",
            m.underflow_fraction()
        );
        worst = worst.max(err);
    }
    println!("worst correlator error = {worst:.6}");
    assert!(
        worst <= 0.02,
        "equivariance failed: worst correlator error {worst:.6} exceeds 0.02"
    );
}

/// CHSH at the settings that maximise the singlet value. With
/// `a = 0, a' = pi/2, b = pi/4, b' = -pi/4` and `E = -cos(a-b)`, the
/// combination `E(a,b) + E(a,b') + E(a',b) - E(a',b')` equals `-2 sqrt 2`.
///
/// Falsifier: `|S|` deviating from `2 sqrt 2 = 2.828427` by more than 0.04,
/// which is twice the per-correlator threshold above since four correlators
/// enter and their errors may add.
#[test]
fn born_distribution_reaches_tsirelson_value() {
    let rho = gaussian(SIGMA * SIGMA);
    let a = 0.0;
    let ap = std::f64::consts::FRAC_PI_2;
    let b = std::f64::consts::FRAC_PI_4;
    let bp = -std::f64::consts::FRAC_PI_4;
    let e_ab = map_for(a, b).correlator(&rho);
    let e_abp = map_for(a, bp).correlator(&rho);
    let e_apb = map_for(ap, b).correlator(&rho);
    let e_apbp = map_for(ap, bp).correlator(&rho);
    let s = chsh(e_ab, e_abp, e_apb, e_apbp);
    let want = 2.0 * std::f64::consts::SQRT_2;
    println!("E(a,b) = {e_ab:+.6}  E(a,b') = {e_abp:+.6}  E(a',b) = {e_apb:+.6}  E(a',b') = {e_apbp:+.6}");
    println!("S = {s:+.6}   |S| = {:.6}   2 sqrt 2 = {want:.6}", s.abs());
    assert!(
        (s.abs() - want).abs() <= 0.04,
        "|S| = {:.6} differs from 2 sqrt 2 = {want:.6} by more than 0.04",
        s.abs()
    );
}

/// No signalling in equilibrium. Under the Born distribution, Alice's marginal
/// must not depend on Bob's setting, nor Bob's on Alice's.
///
/// Falsifier: signalling capacity above 0.02, the same threshold as the
/// correlator test and for the same reason -- the marginal is a quadrature of
/// a step function on the same grid.
#[test]
fn born_distribution_does_not_signal() {
    let rho = gaussian(SIGMA * SIGMA);
    let a = [0.0, std::f64::consts::FRAC_PI_2];
    let b = [std::f64::consts::FRAC_PI_4, -std::f64::consts::FRAC_PI_4];
    let mut alice = [[0.0; 2]; 2];
    let mut bob = [[0.0; 2]; 2];
    for i in 0..2 {
        for j in 0..2 {
            let m = map_for(a[i], b[j]);
            alice[i][j] = m.marginal_a(&rho);
            bob[i][j] = m.marginal_b(&rho);
        }
    }
    println!("P(A=+1): {alice:?}");
    println!("P(B=+1): {bob:?}");
    let c = signalling(alice, bob);
    println!("signalling capacity C = {c:.6}");
    assert!(
        c <= 0.02,
        "equilibrium signalling capacity {c:.6} exceeds 0.02"
    );
}
