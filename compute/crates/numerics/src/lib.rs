//! Generic numerical methods: ODE integrators and scalar root finding.
//!
//! Scope: fixed-step classical Runge-Kutta (RK4), fixed-step velocity Verlet
//! for second-order systems q'' = a(t, q), an adaptive Dormand-Prince 5(4)
//! embedded pair, and bisection / Newton root finders. All methods are
//! dimension-generic over `&[f64]` state slices and allocation-light.
//!
//! Verification lives in `tests/`: convergence orders are measured against
//! the theoretical orders on a problem with a solution verified by direct
//! differentiation, and the Dormand-Prince tableau is checked against its
//! own consistency conditions.
//!
//! References:
//!   - Dormand-Prince 5(4) embedded pair: J. R. Dormand and P. J. Prince,
//!     "A family of embedded Runge-Kutta formulae," Journal of
//!     Computational and Applied Mathematics 6 (1), 19-26 (1980),
//!     DOI 10.1016/0771-050X(80)90013-3. The tableau coded here was
//!     cross-checked against the consistency conditions (row sums equal
//!     the nodes; weights sum to one) in `tests/tableau.rs`, and its
//!     convergence order is measured in `tests/convergence.rs`.
//!   - Velocity Verlet (position-velocity form): W. C. Swope,
//!     H. C. Andersen, P. H. Berens, and K. R. Wilson, "A computer
//!     simulation method for the calculation of equilibrium constants
//!     for the formation of physical clusters of molecules: Application
//!     to small water clusters," Journal of Chemical Physics 76 (1),
//!     637-649 (1982), DOI 10.1063/1.442716.

pub mod ode;
pub mod root;

pub use ode::{DormandPrince54, OdeSystem, SecondOrderSystem, StepOutcome};
pub use root::{bisect, newton, newton_bracketed, RootError};

/// Eigen-decomposition of a real symmetric matrix by cyclic Jacobi rotations.
///
/// `a` is `n x n` row-major and is consumed. Returns `(eigenvalues, v)` with
/// `v` row-major and column `j` of `v` the eigenvector of eigenvalue `j`, so
/// `a = v diag(w) v^T`. Sweeps until the off-diagonal Frobenius norm is below
/// `1e-14` times the initial norm or 100 sweeps have run. For the matrices
/// this crate meets (a few hundred rows at most) the cost is irrelevant and
/// the accuracy is that of the rotations themselves, `O(eps)` per element.
pub fn jacobi_eigen(mut a: Vec<f64>, n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    let off = |a: &Vec<f64>| -> f64 {
        let mut s = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    s += a[i * n + j] * a[i * n + j];
                }
            }
        }
        s.sqrt()
    };
    let target = 1e-14 * off(&a).max(1e-300);
    for _sweep in 0..100 {
        if off(&a) <= target {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let app = a[p * n + p];
                let aqq = a[q * n + q];
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let akp = a[k * n + p];
                    let akq = a[k * n + q];
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let apk = a[p * n + k];
                    let aqk = a[q * n + k];
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let vkp = v[k * n + p];
                    let vkq = v[k * n + q];
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let w: Vec<f64> = (0..n).map(|i| a[i * n + i]).collect();
    (w, v)
}
