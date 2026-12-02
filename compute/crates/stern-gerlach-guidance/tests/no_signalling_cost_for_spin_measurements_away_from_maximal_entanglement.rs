//! The relative-entropy cost of staying non-signalling at `|S| = 4`, away from maximal entanglement, for spin
//! measurements along directions in a plane. The criteria below were declared before the run.
//! The CGLMP test, `cglmp-guidance/tests/no_signalling_cost_away_from_maximal_entanglement.rs`, found that CGLMP's
//! Fourier bases keep every d = 2 Schmidt state parity-even, so `T2 = 0` there identically. This file uses
//! `papers/pr-box-cost`'s measurement, where parity fails off the singlet (`claims.md` C25).
//!
//! # The state, the measurement and the weights
//!
//! `|psi> = cos a |+z, -z> - sin a |-z, +z>`; `a = pi/4` is the singlet. Spin along the direction at angle `t` in the
//! x-z plane has eigenvectors `|+_t> = cos(t/2)|+z> + sin(t/2)|-z>`, `|-_t> = -sin(t/2)|+z> + cos(t/2)|-z>`. With Alice
//! at `A` and Bob at `B`,
//!
//! ```text
//!     c_{s1 s2} = cos a <s1_A|+z> <s2_B|-z>  -  sin a <s1_A|-z> <s2_B|+z>,
//! ```
//!
//! all real. At `a = pi/4`, `c_{++} = sin((B - A)/2)/sqrt 2`, so `|c_{++}|^2 = sin^2(Delta/2)/2`: the singlet's weights
//! of `pr-box-cost` Eq. (1)-type, depending on the difference only. The guidance velocity is the four-branch average with
//! weights `|c_{s1 s2}|^2` (`stern_gerlach_guidance::Model::velocity_with_weights`), the outcome is the sign of each
//! coordinate at `T`, and `p_xy = A_xy B_xy`, `w = p00 + p01 + p10 - p11` (`pr-box-cost` Eq. 2). Settings: `A_0 = 0`,
//! `A_1 = pi/2`, `B_0 = pi/4`, `B_1 = -pi/4`.
//!
//! # The no-signalling term
//!
//! On `E = {w = -4}`: `p00 = p01 = p10 = -1`, `p11 = +1`, so Bob's outcomes are fixed by Alice's, `B_xy = p_xy A_xy`.
//! A pattern is Alice's four outcomes `(A00, A01, A10, A11)`. No-signalling: `A_x0 ~ A_x1` (x = 0, 1) and
//! `B_0y ~ B_1y` (y = 0, 1), four linear constraints with features `1[X = +1] - 1[Y = +1]`. The minimum of
//! `KL(sigma || p_E)` over them is `-min_lambda log sum_p w_p exp(lambda . g_p)` (convex duality), solved here by damped
//! Newton. The same construction as `cglmp_guidance::no_signalling_projection`, written again in this file because
//! this crate has no such function.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (K) |sum |c|^2 - 1|; at a = pi/4 |weights - sin^2, cos^2 forms|; <w>_trajectories - <w>_weights
//!                  (Z) T2, q at a = pi/4. (P) T2(a) against F = max(T2(pi/4), half-split spread at pi/4), at each a
//!                  with non-zero parity violation |c_{++}|^2 - |c_{--}|^2 (printed). (N) extremal count at a = 0.
//!   noise(params): (K) eps. SE(<w>) = std / sqrt M. (Z, P) plug-in T2 bias ~ (number of constraints) / (2 q M) ~ 3e-5
//!                  at M = 80000; the half-split spread is measured
//!   inputs:        sigma = 1, k = 10, T = 2, RK4 2000 steps (pr-box-cost's values); M = 80000; a in {pi/4, 0.7, 0.6,
//!                  0.5, 0.4, 0.3, 0.2}; settings 0, pi/2, pi/4, -pi/4
//!   independence:  T2 = 0 at the singlet is proved (Lean, given premises); this run measures it
//!   external:      pr-box-cost's Scope: "signalling capacity rising to 0.366 at intermediate entanglement", a different
//!                  quantity, compared in words only
//!   null:          a = 0, product state: q = 0 exactly
//!   null power:    0 against ~ 0.7 M
//!   inference:     (P) fails at a state with non-zero parity violation: parity is not what pins the marginals there
//! Criteria: (K) 1e-12, 1e-12, 4 SE. (Z) T2 < 1e-3, |q - 1/sqrt 2| < 4 SE. (P) T2 > 10 F. (N) count 0.
//! ```
//!
//! # Outcome, 2026-11-27 (`runs/2026-11-27-no-signalling-cost-for-spin-measurements-full.log`)
//!
//! All criteria `pass`. (K) the trajectories reproduce the quantum `<w>` within 1.9 SE at every `a`. (Z) at the singlet
//! `T2 = 9e-7`, `q = 0.70806 +/- 0.0016`; floor `F = 1.5e-5`. (P) the parity violation of the weights is non-zero at
//! every `a < pi/4` (up to `0.33` and `0.79`), and `T2` exceeds `10 F` at every one. (N) 0 configurations with `|w| = 4`
//! at `a = 0`.
//!
//! | a | q | -ln q | T2 (nats) | T2 / cost | signalling before projection | cost |
//! |---|---|---|---|---|---|---|
//! | pi/4 | 0.7081 | 0.3452 | 9e-7 | 0 | 0.001 | 0.3452 |
//! | 0.7 | 0.6567 | 0.4205 | 0.0280 | 6% | 0.049 | 0.4486 |
//! | 0.6 | 0.5825 | 0.5404 | 0.0763 | 12% | 0.102 | 0.6167 |
//! | 0.5 | 0.4907 | 0.7119 | 0.1404 | 16% | 0.159 | 0.8524 |
//! | 0.4 | 0.3853 | 0.9539 | 0.2391 | 20% | 0.224 | 1.1929 |
//! | 0.3 | 0.2705 | 1.3076 | 0.4240 | 24% | 0.304 | 1.7316 |
//! | 0.2 | 0.1662 | 1.7946 | 1.0070 | 36% | 0.380 | 2.8016 |
//!
//! The class `{w = +4}` is empty at every `a`. The signalling before projection reaches `0.38` at `a = 0.2`, close in
//! size to `pr-box-cost`'s Scope figure of `0.366`, a different quantity (that paper's signalling capacity); no
//! comparison is made beyond that.

use stern_gerlach_guidance::*;

const K: f64 = 10.0;
const T_END: f64 = 2.0;
const STEPS: usize = 2000;
const M: usize = 80_000;
const THREADS: usize = 10;
const SETTINGS_A: [f64; 2] = [0.0, std::f64::consts::FRAC_PI_2];
const SETTINGS_B: [f64; 2] = [std::f64::consts::FRAC_PI_4, -std::f64::consts::FRAC_PI_4];

/// `<s|+z>` and `<s|-z>` for the eigenvector `s` of spin along angle `t`.
fn overlaps(s: f64, t: f64) -> (f64, f64) {
    if s > 0.0 { ((t / 2.0).cos(), (t / 2.0).sin()) } else { (-(t / 2.0).sin(), (t / 2.0).cos()) }
}

/// Squared amplitudes `|c_{s1 s2}|^2` in the order of `BRANCHES`.
fn weights(a: f64, ta: f64, tb: f64) -> [f64; 4] {
    let mut w = [0.0; 4];
    for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
        let (a_up, a_dn) = overlaps(s1, ta);
        let (b_up, b_dn) = overlaps(s2, tb);
        let c = a.cos() * a_up * b_dn - a.sin() * a_dn * b_up;
        w[i] = c * c;
    }
    w
}

fn weight_of(w: &[f64; 4], s1: f64, s2: f64) -> f64 {
    let i = BRANCHES.iter().position(|&(x, y)| x == s1 && y == s2).unwrap();
    w[i]
}

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
}

/// Outcomes `[A_xy, B_xy]` (signs) at the four setting pairs, index `2x + y`.
type Signs = [[f64; 2]; 4];

fn sign_table(model: &Model, ws: &[[f64; 4]; 4], zs: &[[f64; 2]]) -> Vec<Signs> {
    let chunk = (zs.len() + THREADS - 1) / THREADS;
    std::thread::scope(|s| {
        let hs: Vec<_> = zs
            .chunks(chunk)
            .map(|c| {
                s.spawn(move || {
                    c.iter()
                        .map(|&z0| {
                            let mut o = [[0.0; 2]; 4];
                            for (i, w) in ws.iter().enumerate() {
                                let zt = integrate_rk4(|z, t| model.velocity_with_weights(z, t, |s1, s2| weight_of(w, s1, s2)), z0, T_END, STEPS, |_, _| {});
                                o[i] = [zt[0].signum(), zt[1].signum()];
                            }
                            o
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

fn w_value(o: &Signs) -> f64 {
    let p = |i: usize| o[i][0] * o[i][1];
    p(0) + p(1) + p(2) - p(3)
}

/// Minimum KL from the empirical pattern distribution to the no-signalling set, by the convex dual and damped Newton.
fn projection(patterns: &[([f64; 4], f64)]) -> (f64, f64) {
    let total: f64 = patterns.iter().map(|p| p.1).sum();
    let w: Vec<f64> = patterns.iter().map(|p| p.1 / total).collect();
    let sgn = [-1.0, -1.0, -1.0, 1.0];
    let ind = |x: f64| if x > 0.0 { 1.0 } else { 0.0 };
    let g: Vec<[f64; 4]> = patterns
        .iter()
        .map(|(a, _)| {
            let b: Vec<f64> = (0..4).map(|i| sgn[i] * a[i]).collect();
            [ind(a[0]) - ind(a[1]), ind(a[2]) - ind(a[3]), ind(b[0]) - ind(b[2]), ind(b[1]) - ind(b[3])]
        })
        .collect();
    let eval = |lam: &[f64; 4]| -> (f64, [f64; 4], Vec<f64>) {
        let e: Vec<f64> = g.iter().map(|gp| (0..4).map(|j| gp[j] * lam[j]).sum()).collect();
        let mx = e.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let q: Vec<f64> = w.iter().zip(&e).map(|(wi, ei)| wi * (ei - mx).exp()).collect();
        let z: f64 = q.iter().sum();
        let qn: Vec<f64> = q.iter().map(|x| x / z).collect();
        let mut grad = [0.0; 4];
        for (qi, gp) in qn.iter().zip(&g) {
            for j in 0..4 {
                grad[j] += qi * gp[j];
            }
        }
        (z.ln() + mx, grad, qn)
    };
    let mut lam = [0.0; 4];
    for _ in 0..500 {
        let (f, grad, qn) = eval(&lam);
        if grad.iter().map(|x| x.abs()).fold(0.0, f64::max) < 1e-13 {
            break;
        }
        let mut h = [[0.0; 4]; 4];
        for (qi, gp) in qn.iter().zip(&g) {
            for i in 0..4 {
                for j in 0..4 {
                    h[i][j] += qi * (gp[i] - grad[i]) * (gp[j] - grad[j]);
                }
            }
        }
        for i in 0..4 {
            h[i][i] += 1e-12;
        }
        // Solve h step = -grad by Gaussian elimination.
        let mut a = h;
        let mut b = [-grad[0], -grad[1], -grad[2], -grad[3]];
        for c in 0..4 {
            let piv = (c..4).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap()).unwrap();
            a.swap(c, piv);
            b.swap(c, piv);
            for r in c + 1..4 {
                let m = a[r][c] / a[c][c];
                for k in c..4 {
                    a[r][k] -= m * a[c][k];
                }
                b[r] -= m * b[c];
            }
        }
        let mut step = [0.0; 4];
        for c in (0..4).rev() {
            let mut s = b[c];
            for k in c + 1..4 {
                s -= a[c][k] * step[k];
            }
            step[c] = s / a[c][c];
        }
        let dec: f64 = (0..4).map(|j| -grad[j] * step[j]).sum();
        let mut alpha = 1.0;
        loop {
            let trial = [lam[0] + alpha * step[0], lam[1] + alpha * step[1], lam[2] + alpha * step[2], lam[3] + alpha * step[3]];
            if eval(&trial).0 <= f - 1e-4 * alpha * dec || alpha < 1e-10 {
                lam = trial;
                break;
            }
            alpha *= 0.5;
        }
    }
    let (f, grad, _) = eval(&lam);
    (-f, grad.iter().map(|x| x.abs()).fold(0.0, f64::max))
}

/// `(T2, residual, signalling before projection)` on `{w = -4}`.
fn no_signalling_term(table: &[Signs]) -> (f64, f64, f64) {
    let ext: Vec<&Signs> = table.iter().filter(|o| w_value(o) == -4.0).collect();
    let mut counts: std::collections::BTreeMap<[i8; 4], f64> = Default::default();
    for o in &ext {
        *counts.entry([o[0][0] as i8, o[1][0] as i8, o[2][0] as i8, o[3][0] as i8]).or_insert(0.0) += 1.0;
    }
    let pats: Vec<([f64; 4], f64)> = counts.into_iter().map(|(k, v)| ([k[0] as f64, k[1] as f64, k[2] as f64, k[3] as f64], v)).collect();
    let (t2, res) = projection(&pats);
    let n = ext.len() as f64;
    let frac = |f: &dyn Fn(&Signs) -> bool| ext.iter().filter(|o| f(o)).count() as f64 / n;
    let sig = [
        (frac(&|o| o[0][0] > 0.0) - frac(&|o| o[1][0] > 0.0)).abs(),
        (frac(&|o| o[2][0] > 0.0) - frac(&|o| o[3][0] > 0.0)).abs(),
        (frac(&|o| o[0][1] > 0.0) - frac(&|o| o[2][1] > 0.0)).abs(),
        (frac(&|o| o[1][1] > 0.0) - frac(&|o| o[3][1] > 0.0)).abs(),
    ]
    .iter()
    .cloned()
    .fold(0.0, f64::max);
    (t2, res, sig)
}

#[test]
fn no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement() {
    let model = Model { sigma: 1.0, k: K };
    let mut rng = Rng(0x5_2026_1127_0D2);
    let zs: Vec<[f64; 2]> = (0..M)
        .map(|_| {
            let (u, v) = (rng.u(), rng.u());
            let r = (-2.0 * u.ln()).sqrt();
            [r * (6.283185307179586 * v).cos(), r * (6.283185307179586 * v).sin()]
        })
        .collect();
    let mut failures: Vec<String> = Vec::new();
    let mut floor = f64::NAN;
    let family = [std::f64::consts::FRAC_PI_4, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2];

    // Weights and their parity violation, derived before any trajectory runs.
    println!("parity violation max_xy | |c_++|^2 - |c_--|^2 |, and |c_+-|^2 - |c_-+|^2, per state:");
    for &a in &family {
        let (mut v1, mut v2) = (0.0f64, 0.0f64);
        for x in 0..2 {
            for y in 0..2 {
                let w = weights(a, SETTINGS_A[x], SETTINGS_B[y]);
                v1 = v1.max((weight_of(&w, 1.0, 1.0) - weight_of(&w, -1.0, -1.0)).abs());
                v2 = v2.max((weight_of(&w, 1.0, -1.0) - weight_of(&w, -1.0, 1.0)).abs());
            }
        }
        println!("  a = {a:.4}: {v1:.4e}  {v2:.4e}");
    }

    println!("  a          q        SE(q)    -ln q     T2        T2 halves            signal   cost      q(w=+4)  <w>_traj  SE      <w>_P");
    for &a in &family {
        let ws: [[f64; 4]; 4] = [
            weights(a, SETTINGS_A[0], SETTINGS_B[0]),
            weights(a, SETTINGS_A[0], SETTINGS_B[1]),
            weights(a, SETTINGS_A[1], SETTINGS_B[0]),
            weights(a, SETTINGS_A[1], SETTINGS_B[1]),
        ];
        let norm = ws.iter().map(|w| (w.iter().sum::<f64>() - 1.0).abs()).fold(0.0, f64::max);
        if norm > 1e-12 {
            failures.push(format!("(K) normalisation at a = {a}"));
        }
        let singlet = (a - std::f64::consts::FRAC_PI_4).abs() < 1e-12;
        if singlet {
            for x in 0..2 {
                for y in 0..2 {
                    let delta = SETTINGS_A[x] - SETTINGS_B[y];
                    let w = weights(a, SETTINGS_A[x], SETTINGS_B[y]);
                    let dev = (weight_of(&w, 1.0, 1.0) - (delta / 2.0).sin().powi(2) / 2.0).abs()
                        .max((weight_of(&w, 1.0, -1.0) - (delta / 2.0).cos().powi(2) / 2.0).abs());
                    if dev > 1e-12 {
                        failures.push("(K) singlet weights".into());
                    }
                }
            }
        }
        let corr = |w: &[f64; 4]| BRANCHES.iter().zip(w).map(|(&(s1, s2), wi)| s1 * s2 * wi).sum::<f64>();
        let wp = corr(&ws[0]) + corr(&ws[1]) + corr(&ws[2]) - corr(&ws[3]);
        let table = sign_table(&model, &ws, &zs);
        let vals: Vec<f64> = table.iter().map(w_value).collect();
        let mean = vals.iter().sum::<f64>() / M as f64;
        let se = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (M as f64 - 1.0) / M as f64).sqrt();
        if (mean - wp).abs() > 4.0 * se {
            failures.push(format!("(K) trajectories off the quantum value at a = {a}"));
        }
        let q = vals.iter().filter(|v| **v == -4.0).count() as f64 / M as f64;
        let q_plus = vals.iter().filter(|v| **v == 4.0).count() as f64 / M as f64;
        let se_q = (q * (1.0 - q) / M as f64).sqrt();
        let (t2, res, sig) = no_signalling_term(&table);
        let (t2a, _, _) = no_signalling_term(&table[..M / 2]);
        let (t2b, _, _) = no_signalling_term(&table[M / 2..]);
        println!(
            "  {a:<9.4} {q:.6} {se_q:.6} {:.6} {t2:.3e} ({t2a:.2e}, {t2b:.2e}) {sig:.4}   {:.6}  {q_plus:.5}  {mean:+.4}  {se:.4}  {wp:+.4}  (residual {res:.1e})",
            -q.ln(),
            -q.ln() + t2
        );
        if singlet {
            floor = t2.max((t2a - t2b).abs());
            if t2 >= 1e-3 {
                failures.push("(Z) T2 not zero at the singlet".into());
            }
            if (q - std::f64::consts::FRAC_1_SQRT_2).abs() > 4.0 * se_q {
                failures.push("(Z) q off 1/sqrt 2 at the singlet".into());
            }
        } else if !(t2 > 10.0 * floor) {
            failures.push(format!("(P) T2 within the floor at a = {a}: {t2:.3e} against {floor:.3e}"));
        }
    }
    println!("  floor F = {floor:.3e}");

    // (N) product state.
    let ws: [[f64; 4]; 4] = [weights(0.0, SETTINGS_A[0], SETTINGS_B[0]), weights(0.0, SETTINGS_A[0], SETTINGS_B[1]), weights(0.0, SETTINGS_A[1], SETTINGS_B[0]), weights(0.0, SETTINGS_A[1], SETTINGS_B[1])];
    let tn = sign_table(&model, &ws, &zs[..20_000]);
    let count = tn.iter().filter(|o| w_value(o).abs() == 4.0).count();
    println!("  (N) product state a = 0: configurations with |w| = 4: {count} of 20000");
    if count != 0 {
        failures.push("(N) product state produced |w| = 4".into());
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
