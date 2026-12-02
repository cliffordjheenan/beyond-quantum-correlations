//! Oddness of the guidance field on an absolute scale, and the cost of
//! imposing the symmetry rather than hoping the integrator preserves it.
//!
//! A relative test of oddness is misdeclared here, and gives a spurious
//! violation of order 1e-3. For the singlet the velocity vanishes identically at `t = 0` -- the four branch
//! terms carry weights summing to the marginal `P(s1 = +1) - P(s1 = -1) = 0`
//! and cancel -- so both `v(x)` and `v(-x)` there are cancellation roundoff of
//! order 1e-15, and dividing by a floor of 1e-12 turns machine noise into a
//! ratio of 1e-3. The quantity to bound is absolute, against the natural scale
//! of the field, which is the impulse momentum `k = 10`.
//!
//! Test 1. Falsifier: `|v(-x) + v(x)|` exceeding 1e-11 anywhere sampled, that
//! is 1e-12 of the field scale `k`.
//!
//! Test 2. `OutcomeMap::build_equivariant` imposes `A(-c) = -A(c)` by
//! integrating one half of the grid. Falsifier: any reported quantity moving
//! by more than the quadrature threshold of 0.02 between the two
//! constructions -- specifically the equilibrium CHSH value, the minimum of
//! the per-cell integrand, and the PR-box cost `-ln q`. If imposing the
//! symmetry changed a result, the symmetry would not be a property of the
//! model.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const K: f64 = 10.0;
const T_END: f64 = 2.0;
const HALF: f64 = 5.0;
const N: usize = 400;
const NA: usize = 8;

#[test]
fn guidance_field_is_odd_to_machine_precision() {
    let ang: Vec<f64> = (0..NA)
        .map(|k| k as f64 * std::f64::consts::PI / NA as f64)
        .collect();
    let mut worst = 0.0_f64;
    let mut worst_at = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for &a in &ang {
        for &b in &ang {
            let st = State {
                sigma: SIGMA,
                k: K,
                c: amplitudes(Settings { a, b }),
                drive: Drive::Impulse,
            };
            for ti in 0..5 {
                let t = T_END * ti as f64 / 4.0;
                for i in 0..61 {
                    for j in 0..61 {
                        let z1 = -3.0 + 0.1 * i as f64;
                        let z2 = -3.0 + 0.1 * j as f64;
                        let (v1, v2) = st.velocity(z1, z2, t);
                        let (m1, m2) = st.velocity(-z1, -z2, t);
                        let err = ((v1 + m1).powi(2) + (v2 + m2).powi(2)).sqrt();
                        if err > worst {
                            worst = err;
                            worst_at = (a, b, t, z1, z2, (v1 * v1 + v2 * v2).sqrt());
                        }
                    }
                }
            }
        }
    }
    println!("field scale k = {K}");
    println!(
        "worst |v(-x) + v(x)| = {worst:.3e}   at a = {:.4}, b = {:.4}, t = {:.3}, z = ({:.2}, {:.2}), |v| there = {:.3e}",
        worst_at.0, worst_at.1, worst_at.2, worst_at.3, worst_at.4, worst_at.5
    );
    println!("falsifier: > 1e-11, that is 1e-12 of the field scale");
    assert!(worst <= 1e-11, "guidance field is not odd: {worst:.3e}");
}

#[test]
fn imposing_equivariance_changes_no_result() {
    let a = [0.0, std::f64::consts::FRAC_PI_2];
    let b = [std::f64::consts::FRAC_PI_4, -std::f64::consts::FRAC_PI_4];
    let mk = |eq: bool, aa: f64, bb: f64| {
        let st = State {
            sigma: SIGMA,
            k: K,
            c: amplitudes(Settings { a: aa, b: bb }),
            drive: Drive::Impulse,
        };
        if eq {
            OutcomeMap::build_equivariant(st, HALF, N, T_END, 1e-10, 1e-12)
        } else {
            OutcomeMap::build(st, HALF, N, T_END, 1e-10, 1e-12)
        }
    };
    let mut p = vec![0.0; N * N];
    {
        let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (N as f64);
        for i1 in 0..N {
            let z1 = coord(i1);
            for i2 in 0..N {
                p[i1 * N + i2] = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
            }
        }
    }
    let pz: f64 = p.iter().sum();

    let mut out = Vec::new();
    for eq in [false, true] {
        let m = [
            [mk(eq, a[0], b[0]), mk(eq, a[0], b[1])],
            [mk(eq, a[1], b[0]), mk(eq, a[1], b[1])],
        ];
        let w = w_field(&m);
        let violations = (0..N * N)
            .filter(|&c| w[c] != w[m[0][0].reflected(c)])
            .count();
        let e = |i: usize, j: usize| m[i][j].correlator_cells(&p);
        let s_eq = chsh(e(0, 0), e(0, 1), e(1, 0), e(1, 1));
        let wmin = *w.iter().min().unwrap();
        let q: f64 = (0..N * N)
            .filter(|&c| w[c] == wmin)
            .map(|c| p[c])
            .sum::<f64>()
            / pz;
        println!(
            "{:12}  parity violations in w = {violations:5}   equilibrium S = {s_eq:+.6}   min w = {wmin}   -ln q = {:.6}",
            if eq { "equivariant" } else { "independent" },
            -q.ln()
        );
        out.push((s_eq, wmin, -q.ln()));
    }
    let ds = (out[0].0 - out[1].0).abs();
    let dh = (out[0].2 - out[1].2).abs();
    println!("difference: equilibrium S {ds:.6}, PR-box cost {dh:.6} nats  (falsifier > 0.02)");
    assert_eq!(out[0].1, out[1].1, "minimum of w changed");
    assert!(ds <= 0.02, "equilibrium S moved by {ds:.6}");
    assert!(dh <= 0.02, "PR-box cost moved by {dh:.6} nats");
}
