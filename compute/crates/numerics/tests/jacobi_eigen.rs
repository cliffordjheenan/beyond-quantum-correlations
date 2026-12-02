//! `jacobi_eigen` against exact values: a 3 x 3 matrix with known spectrum
//! and the reconstruction `v diag(w) v^T`. Exact-value criteria; the
//! residual is compared against `eps` times the matrix norm, which is the
//! rotation arithmetic's own floor and not an estimated scale.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      max |(v diag(w) v^T - a)_ij| and max |w_sorted - exact|
//!   noise(params): n^2 rotations each O(eps) on entries of size |a| ~ 4:
//!                  9 * 2.2e-16 * 4 ~ 1e-14.
//!   inputs:        integer matrix entries, exact; eigenvalues 1, 2, 5 of
//!                  diag-plus-rank-one construction below, exact.
//!   independence:  evaluation against a hand-constructed spectrum.
//!   external:      none.
//!   null:          zero, one-sided.
//!   null power:    a wrong rotation leaves the residual O(1).
//!   inference:     failing means the solver is wrong and everything built
//!                  on it (crates/cosmology coupled modes) is void.
//! ```
use numerics::jacobi_eigen;

#[test]
fn three_by_three_with_known_spectrum() {
    // a = Q diag(1,2,5) Q^T with Q an exact orthogonal matrix (a rotation by
    // the (3,4,5) triangle in the xy plane), so entries are rational.
    let (c, s) = (0.6, 0.8);
    let q = [[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]];
    let d = [1.0, 2.0, 5.0];
    let mut a = vec![0.0; 9];
    for i in 0..3 {
        for j in 0..3 {
            let mut acc = 0.0;
            for k in 0..3 {
                acc += q[i][k] * d[k] * q[j][k];
            }
            a[i * 3 + j] = acc;
        }
    }
    let (w, v) = jacobi_eigen(a.clone(), 3);
    let mut ws = w.clone();
    ws.sort_by(|x, y| x.partial_cmp(y).unwrap());
    let mut worst_w = 0.0_f64;
    for i in 0..3 {
        worst_w = worst_w.max((ws[i] - d[i]).abs());
    }
    let mut worst_r = 0.0_f64;
    for i in 0..3 {
        for j in 0..3 {
            let mut acc = 0.0;
            for k in 0..3 {
                acc += v[i * 3 + k] * w[k] * v[j * 3 + k];
            }
            worst_r = worst_r.max((acc - a[i * 3 + j]).abs());
        }
    }
    println!("eigenvalues {ws:?} exact {d:?}  max |dw| = {worst_w:.3e}  max reconstruction residual = {worst_r:.3e}  (floor ~1e-14)");
    assert!(worst_w < 1e-13 && worst_r < 1e-13);
}
