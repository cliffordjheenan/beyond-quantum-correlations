//! De Broglie-Bohm guidance flow for the CGLMP measurement with `d` outcomes per wing, and the relative-entropy cost
//! of attaining the algebraic maximum `I_d = 4`: the model of `papers/cost-across-dimension`.
//!
//! Written independently of the crates `bohm-cglmp` and `numerics`, so its results are an independent recomputation.
//! Source: Collins, Gisin, Linden, Massar and Popescu, PRL 88, 040404 (2002), arXiv:quant-ph/0106024v2.
//!
//! # The measurement (CGLMP Eqs. 13-15)
//!
//! Settings `alpha_1 = 0`, `alpha_2 = 1/2` (Alice), `beta_1 = 1/4`, `beta_2 = -1/4` (Bob). On the maximally
//! entangled state, the joint probabilities are (CGLMP Eq. 15)
//!
//! ```text
//!     P(A_a = k, B_b = l) = 1 / ( 2 d^3 sin^2[ pi (k - l + alpha_a + beta_b) / d ] ).
//! ```
//!
//! # The Bell expression (CGLMP Eqs. 6, 10, 11)
//!
//! For one deterministic assignment of outcomes, with differences reduced modulo `d` into
//! `[-floor(d/2), floor((d-1)/2)]`,
//!
//! ```text
//!     r = A_1 - B_1,  s = B_1 - A_2 - 1,  t = A_2 - B_2,  u = B_2 - A_1,
//!     I_d = f(r) + f(s) + f(t) + f(u),
//!     f(x) = 1 - 2x/(d-1)                 for x >= 0,
//!     f(x) = -2x/(d-1) - (d+1)/(d-1)      for x < 0.
//! ```
//!
//! In the pilot-wave model each configuration has its own outcomes at each setting pair `(a, b)`; `A_1` in `r` is
//! Alice's outcome at pair `(1, 1)`, in `u` at pair `(1, 2)`, and so on: `r` from pair `(1,1)`, `s` from `(2,1)`,
//! `t` from `(2,2)`, `u` from `(1,2)`. `I_d = 4` exactly when `r = s = t = u = 0`.
//!
//! # The guidance flow (`papers/cost-across-dimension`, paragraph "The model, and why ...")
//!
//! Outcome `k` is carried by an impulse to mean momentum `p_k = (k - (d-1)/2) K`; each branch is a free Gaussian of
//! initial width `sigma`. Orthogonal outcome states give no cross terms, so at setting pair `(a, b)`
//!
//! ```text
//!     v_1 = sum_{kl} pi_kl m_k(z_1, t),   m_k(z, t) = p_k (1 - a(t) t) + a(t) z,
//!     pi_kl ∝ P(A_a = k, B_b = l) exp{-[(z_1 - p_k t)^2 + (z_2 - p_l t)^2] / (2 D(t))},
//! ```
//!
//! with `D = sigma^2 + t^2/(4 sigma^2)`, `a = t/(4 sigma^2 D)`, `hbar = m = 1`, and `v_2` the same with `m_l(z_2)`.
//! At `t = 0` every packet sits at the origin, so the Born distribution of initial configurations is the Gaussian
//! of variance `sigma^2` per coordinate for every setting. The outcome is the index of the nearest packet centre at
//! `t_end`.

/// CGLMP's settings: `alpha_a` for Alice (index 0, 1), `beta_b` for Bob.
pub const ALPHA: [f64; 2] = [0.0, 0.5];
pub const BETA: [f64; 2] = [0.25, -0.25];

/// Joint probability matrix `P[k][l]` at setting pair `(a, b)`, CGLMP Eq. (15), row-major `d x d`.
pub fn joint_probabilities(d: usize, a: usize, b: usize) -> Vec<f64> {
    let df = d as f64;
    let mut p = vec![0.0; d * d];
    for k in 0..d {
        for l in 0..d {
            let x = std::f64::consts::PI * (k as f64 - l as f64 + ALPHA[a] + BETA[b]) / df;
            p[k * d + l] = 1.0 / (2.0 * df.powi(3) * x.sin().powi(2));
        }
    }
    p
}

/// CGLMP's `f` (Eq. 11).
pub fn f_weight(x: i64, d: usize) -> f64 {
    let df = d as f64;
    if x >= 0 {
        1.0 - 2.0 * x as f64 / (df - 1.0)
    } else {
        -2.0 * x as f64 / (df - 1.0) - (df + 1.0) / (df - 1.0)
    }
}

/// Reduce `x` modulo `d` into `[-floor(d/2), floor((d-1)/2)]`.
pub fn reduce(x: i64, d: usize) -> i64 {
    let d = d as i64;
    let mut r = x.rem_euclid(d);
    if r > (d - 1) / 2 {
        r -= d;
    }
    r
}

/// Outcomes of one configuration at the four setting pairs, indexed `[a][b] = (A, B)`.
pub type Outcomes = [[(usize, usize); 2]; 2];

/// The Bell expression `I_d` for one configuration (CGLMP Eqs. 6, 10, 11).
pub fn bell_value(o: &Outcomes, d: usize) -> f64 {
    let (a11, b11) = o[0][0];
    let (a21, b21) = o[1][0];
    let (a22, b22) = o[1][1];
    let (a12, b12) = o[0][1];
    let r = reduce(a11 as i64 - b11 as i64, d);
    let s = reduce(b21 as i64 - a21 as i64 - 1, d);
    let t = reduce(a22 as i64 - b22 as i64, d);
    let u = reduce(b12 as i64 - a12 as i64, d);
    f_weight(r, d) + f_weight(s, d) + f_weight(t, d) + f_weight(u, d)
}

/// The quantum expectation of `I_d`, computed from the joint probabilities alone.
pub fn quantum_bell_value(d: usize) -> f64 {
    let mut total = 0.0;
    // (pair, sign convention): r from (1,1): A - B; s from (2,1): B - A - 1; t from (2,2): A - B; u from (1,2): B - A.
    for &(a, b, alice_minus_bob, shift) in &[(0usize, 0usize, true, 0i64), (1, 0, false, -1), (1, 1, true, 0), (0, 1, false, 0)] {
        let p = joint_probabilities(d, a, b);
        for k in 0..d {
            for l in 0..d {
                let diff = if alice_minus_bob { k as i64 - l as i64 } else { l as i64 - k as i64 } + shift;
                total += p[k * d + l] * f_weight(reduce(diff, d), d);
            }
        }
    }
    total
}

/// Parameters of the guidance flow.
#[derive(Clone, Copy, Debug)]
pub struct Apparatus {
    pub sigma: f64,
    pub impulse: f64,
    pub t_end: f64,
}

impl Apparatus {
    pub fn momentum(&self, k: usize, d: usize) -> f64 {
        (k as f64 - (d as f64 - 1.0) / 2.0) * self.impulse
    }

    /// Guidance velocity at setting pair whose joint probabilities are `p` (`d x d`).
    pub fn velocity(&self, z: [f64; 2], t: f64, p: &[f64], d: usize, logp: &[f64]) -> [f64; 2] {
        let s2 = self.sigma * self.sigma;
        let dd = s2 + t * t / (4.0 * s2);
        let a = t / (4.0 * s2 * dd);
        let mut e1 = [0.0f64; 16];
        let mut e2 = [0.0f64; 16];
        for k in 0..d {
            let c = self.momentum(k, d) * t;
            e1[k] = -(z[0] - c) * (z[0] - c) / (2.0 * dd);
            e2[k] = -(z[1] - c) * (z[1] - c) / (2.0 * dd);
        }
        let mut mx = f64::NEG_INFINITY;
        for k in 0..d {
            for l in 0..d {
                if p[k * d + l] > 0.0 {
                    mx = mx.max(logp[k * d + l] + e1[k] + e2[l]);
                }
            }
        }
        let (mut den, mut n1, mut n2) = (0.0, 0.0, 0.0);
        for k in 0..d {
            for l in 0..d {
                if p[k * d + l] > 0.0 {
                    let w = (logp[k * d + l] + e1[k] + e2[l] - mx).exp();
                    den += w;
                    n1 += w * self.momentum(k, d);
                    n2 += w * self.momentum(l, d);
                }
            }
        }
        let damp = 1.0 - a * t;
        [damp * n1 / den + a * z[0], damp * n2 / den + a * z[1]]
    }

    /// Integrate by fixed-step RK4 from `z0` at `t = 0` to `t_end` and return the nearest-packet outcomes.
    pub fn outcomes(&self, z0: [f64; 2], p: &[f64], d: usize, steps: usize) -> (usize, usize) {
        let id: Vec<usize> = (0..d).collect();
        self.outcomes_with_placement(z0, p, d, steps, &id)
    }

    /// As [`Apparatus::outcomes`], with the apparatus sending outcome `k` (of either wing) to the packet position of
    /// index `place[k]`, i.e. mean momentum `p_{place[k]}`. The read-out inverts the placement. `place` a permutation.
    pub fn outcomes_with_placement(&self, z0: [f64; 2], p: &[f64], d: usize, steps: usize, place: &[usize]) -> (usize, usize) {
        let mut q = vec![0.0; d * d];
        for k in 0..d {
            for l in 0..d {
                q[place[k] * d + place[l]] = p[k * d + l];
            }
        }
        let (i, j) = self.outcomes_by_position(z0, &q, d, steps);
        let inv = |pos: usize| place.iter().position(|&x| x == pos).unwrap();
        (inv(i), inv(j))
    }

    /// Outcomes as packet-position indices, for joint probabilities `p` indexed by position.
    fn outcomes_by_position(&self, z0: [f64; 2], p: &[f64], d: usize, steps: usize) -> (usize, usize) {
        let logp: Vec<f64> = p.iter().map(|x| if *x > 0.0 { x.ln() } else { f64::NEG_INFINITY }).collect();
        let h = self.t_end / steps as f64;
        let mut z = z0;
        let add = |z: [f64; 2], k: [f64; 2], s: f64| [z[0] + s * k[0], z[1] + s * k[1]];
        for n in 0..steps {
            let t = n as f64 * h;
            let k1 = self.velocity(z, t, p, d, &logp);
            let k2 = self.velocity(add(z, k1, h / 2.0), t + h / 2.0, p, d, &logp);
            let k3 = self.velocity(add(z, k2, h / 2.0), t + h / 2.0, p, d, &logp);
            let k4 = self.velocity(add(z, k3, h), t + h, p, d, &logp);
            for i in 0..2 {
                z[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
            }
        }
        let idx = |x: f64| {
            let r = (x / (self.impulse * self.t_end) + (d as f64 - 1.0) / 2.0).round();
            r.max(0.0).min(d as f64 - 1.0) as usize
        };
        (idx(z[0]), idx(z[1]))
    }
}

/// Minimum of `KL(sigma || w)` over distributions `sigma` on the patterns of `w`'s support satisfying the
/// no-signalling equalities, where each pattern is Alice's four outcomes `(A_11, A_12, A_21, A_22)` on the extremal
/// class and Bob's are fixed by `r = s = t = u = 0`: `B_11 = A_11`, `B_12 = A_12`, `B_21 = A_21 + 1`,
/// `B_22 = A_22` (mod d). No-signalling: `A_11 ~ A_12`, `A_21 ~ A_22` (Alice's marginal does not depend on Bob's
/// setting), `B_11 ~ B_21`, `B_12 ~ B_22` (Bob's does not depend on Alice's).
///
/// By convex duality, `min KL = -min_lambda log sum_p w_p exp(lambda . g_p)` with `g_p` the constraint features
/// `1[X = k] - 1[Y = k]`, `k = 0..d-2`, for each of the four pairs `(X, Y)`. Solved by damped Newton. Returns
/// `(kl, max constraint residual at the optimum)`; an infeasible problem shows as a residual that does not fall.
pub fn no_signalling_projection(patterns: &[([usize; 4], f64)], d: usize) -> (f64, f64) {
    let nf = 4 * (d - 1);
    let feat = |pat: &[usize; 4]| -> Vec<f64> {
        let [a11, a12, a21, a22] = *pat;
        let b11 = a11;
        let b12 = a12;
        let b21 = (a21 + 1) % d;
        let b22 = a22;
        let pairs = [(a11, a12), (a21, a22), (b11, b21), (b12, b22)];
        let mut g = vec![0.0; nf];
        for (j, &(x, y)) in pairs.iter().enumerate() {
            for k in 0..d - 1 {
                g[j * (d - 1) + k] = (x == k) as i32 as f64 - (y == k) as i32 as f64;
            }
        }
        g
    };
    let total: f64 = patterns.iter().map(|p| p.1).sum();
    let w: Vec<f64> = patterns.iter().map(|p| p.1 / total).collect();
    let g: Vec<Vec<f64>> = patterns.iter().map(|p| feat(&p.0)).collect();
    let objective = |lam: &[f64]| -> (f64, Vec<f64>, Vec<f64>) {
        let ex: Vec<f64> = g.iter().map(|gp| gp.iter().zip(lam).map(|(a, b)| a * b).sum::<f64>()).collect();
        let mx = ex.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let q: Vec<f64> = w.iter().zip(&ex).map(|(wi, e)| wi * (e - mx).exp()).collect();
        let zq: f64 = q.iter().sum();
        let qn: Vec<f64> = q.iter().map(|x| x / zq).collect();
        let mut grad = vec![0.0; nf];
        for (qi, gp) in qn.iter().zip(&g) {
            for j in 0..nf {
                grad[j] += qi * gp[j];
            }
        }
        (zq.ln() + mx, grad, qn)
    };
    let mut lam = vec![0.0; nf];
    for _ in 0..500 {
        let (fval, grad, qn) = objective(&lam);
        let gnorm = grad.iter().map(|x| x.abs()).fold(0.0, f64::max);
        if gnorm < 1e-13 {
            break;
        }
        // Hessian = Cov_q(g), plus a small ridge for the redundant directions.
        let mut hmat = vec![0.0; nf * nf];
        for (qi, gp) in qn.iter().zip(&g) {
            for i in 0..nf {
                for j in 0..nf {
                    hmat[i * nf + j] += qi * (gp[i] - grad[i]) * (gp[j] - grad[j]);
                }
            }
        }
        for i in 0..nf {
            hmat[i * nf + i] += 1e-12;
        }
        let step = solve(&mut hmat, &grad.iter().map(|x| -x).collect::<Vec<_>>(), nf);
        let mut alpha = 1.0;
        loop {
            let trial: Vec<f64> = lam.iter().zip(&step).map(|(l, s)| l + alpha * s).collect();
            if objective(&trial).0 <= fval - 1e-4 * alpha * grad.iter().zip(&step).map(|(a, b)| -a * b).sum::<f64>() || alpha < 1e-10 {
                lam = trial;
                break;
            }
            alpha *= 0.5;
        }
    }
    let (fval, grad, _) = objective(&lam);
    (-fval, grad.iter().map(|x| x.abs()).fold(0.0, f64::max))
}

fn solve(a: &mut [f64], b: &[f64], n: usize) -> Vec<f64> {
    let mut x = b.to_vec();
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| a[i * n + c].abs().partial_cmp(&a[j * n + c].abs()).unwrap()).unwrap();
        if piv != c {
            for k in 0..n {
                a.swap(c * n + k, piv * n + k);
            }
            x.swap(c, piv);
        }
        let d = a[c * n + c];
        for r in c + 1..n {
            let m = a[r * n + c] / d;
            for k in c..n {
                a[r * n + k] -= m * a[c * n + k];
            }
            x[r] -= m * x[c];
        }
    }
    for c in (0..n).rev() {
        let mut s = x[c];
        for k in c + 1..n {
            s -= a[c * n + k] * x[k];
        }
        x[c] = s / a[c * n + c];
    }
    x
}
