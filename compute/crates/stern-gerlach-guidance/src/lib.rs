//! De Broglie-Bohm guidance flow for two spin-1/2 particles in the singlet, each measured by a Stern-Gerlach magnet,
//! with one spatial coordinate per particle: the model of `papers/pr-box-cost` and `papers/guidance-order-structure`.
//!
//! Written from the papers' equations, independently of the crates `bohm-chsh`, `bohm-cglmp` and `numerics`: the
//! guidance velocity, the integrator and the outcome map are all here, so its results are an independent recomputation.
//!
//! # The model, from `papers/guidance-order-structure/paper.tex`, Eqs. (1)-(2)
//!
//! Units `hbar = m = 1`. Configuration `(z_1, z_2)`. The magnet is an impulse giving the branch with spin eigenvalue
//! `s = +/-1` a mean momentum `s k`; each branch is then a free Gaussian packet of initial width `sigma`, so its
//! density at time `t` is centred at `s k t` with variance (the spreading variance)
//!
//! ```text
//!     D(t) = sigma^2 + t^2 / (4 sigma^2),
//! ```
//!
//! and its velocity field (the phase gradient of a free spreading Gaussian) is
//!
//! ```text
//!     m_s(z, t) = s k (1 - a t) + a z,      a(t) = t / (4 sigma^2 D(t)).
//! ```
//!
//! For the singlet measured along directions at relative angle `theta`, the squared amplitudes of the four product
//! branches are `|c_{++}|^2 = |c_{--}|^2 = sin^2(theta/2)/2` and `|c_{+-}|^2 = |c_{-+}|^2 = cos^2(theta/2)/2`
//! (paper Eq. (1)). Orthogonal spin factors kill every branch cross term, so the guidance velocity is the weighted
//! average (paper Eq. (2))
//!
//! ```text
//!     v_j = sum_{s1 s2} |c_{s1 s2}|^2 G_{s1 s2} m_{s_j}(z_j, t) / sum_{s1 s2} |c_{s1 s2}|^2 G_{s1 s2},
//!     G_{s1 s2} = exp{ -[(z_1 - s1 k t)^2 + (z_2 - s2 k t)^2] / (2 D) }.
//! ```
//!
//! [`Model::velocity`] evaluates exactly this, in the log domain so that no Gaussian underflows.
//!
//! # The same velocity as a two-spin Ising average
//!
//! Write `c = -cos theta`. The squared amplitudes are `(1 + c s1 s2)/4`. Expanding the Gaussians,
//! `G_{s1 s2} = exp[-(z_1^2 + z_2^2 + 2 k^2 t^2) / (2 D)] * exp[h_1 s1 + h_2 s2]` with the local fields
//! `h_j = k t z_j / D`; the first factor does not depend on the branch and cancels. For `|c| < 1`,
//! `1 + c s1 s2 = sqrt(1 - c^2) * exp(J s1 s2)` with `tanh J = c` (both sides agree at `s1 s2 = +/-1`). So the branch
//! weights are the Boltzmann weights of two Ising spins with coupling `J = artanh(-cos theta)` in local fields
//! `h_1, h_2`:
//!
//! ```text
//!     pi(s1, s2) = exp(J s1 s2 + h_1 s1 + h_2 s2) / Z,
//!     v_j = k (1 - a t) <s_j>_pi + a z_j.
//! ```
//!
//! [`Model::velocity_ising`] evaluates this second form. The two forms are algebraically equal; their agreement at
//! roundoff is checked in `tests/single_crossing_in_the_coupling.rs`.

/// Parameters of the Stern-Gerlach model: initial packet width `sigma` and impulse `k` (`hbar = m = 1`).
#[derive(Clone, Copy, Debug)]
pub struct Model {
    pub sigma: f64,
    pub k: f64,
}

/// The four branch labels `(s1, s2)`.
pub const BRANCHES: [(f64, f64); 4] = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)];

impl Model {
    /// Spreading variance `D(t) = sigma^2 + t^2 / (4 sigma^2)`.
    pub fn spreading_variance(&self, t: f64) -> f64 {
        self.sigma * self.sigma + t * t / (4.0 * self.sigma * self.sigma)
    }

    /// Spreading rate `a(t) = t / (4 sigma^2 D(t))`.
    pub fn spreading_rate(&self, t: f64) -> f64 {
        t / (4.0 * self.sigma * self.sigma * self.spreading_variance(t))
    }

    /// Guidance velocity from the four-branch weighted average, paper Eq. (2). `weight(s1, s2)` gives the squared
    /// amplitude of branch `(s1, s2)`; a zero weight removes the branch.
    pub fn velocity_with_weights(&self, z: [f64; 2], t: f64, weight: impl Fn(f64, f64) -> f64) -> [f64; 2] {
        let d = self.spreading_variance(t);
        let a = self.spreading_rate(t);
        let kt = self.k * t;
        let mut logw = [f64::NEG_INFINITY; 4];
        for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
            let w = weight(s1, s2);
            if w > 0.0 {
                let e1 = z[0] - s1 * kt;
                let e2 = z[1] - s2 * kt;
                logw[i] = w.ln() - (e1 * e1 + e2 * e2) / (2.0 * d);
            }
        }
        let mx = logw.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let mut den = 0.0;
        let mut num = [0.0; 2];
        for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
            if logw[i] == f64::NEG_INFINITY {
                continue;
            }
            let p = (logw[i] - mx).exp();
            den += p;
            num[0] += p * (s1 * self.k * (1.0 - a * t) + a * z[0]);
            num[1] += p * (s2 * self.k * (1.0 - a * t) + a * z[1]);
        }
        [num[0] / den, num[1] / den]
    }

    /// Guidance velocity with unequal magnets: impulse `self.k` on particle 1 and `k2` on particle 2, singlet at
    /// relative angle `theta`. Each branch is then `exp[-(z_1 - s1 k t)^2/2D - (z_2 - s2 k2 t)^2/2D]` with branch
    /// velocities `s1 k (1 - a t) + a z_1` and `s2 k2 (1 - a t) + a z_2`.
    pub fn velocity_unequal_magnets(&self, z: [f64; 2], t: f64, theta: f64, k2: f64) -> [f64; 2] {
        let d = self.spreading_variance(t);
        let a = self.spreading_rate(t);
        let sn = (theta / 2.0).sin().powi(2) / 2.0;
        let cs = (theta / 2.0).cos().powi(2) / 2.0;
        let mut logw = [f64::NEG_INFINITY; 4];
        for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
            let w = if s1 == s2 { sn } else { cs };
            if w > 0.0 {
                let e1 = z[0] - s1 * self.k * t;
                let e2 = z[1] - s2 * k2 * t;
                logw[i] = w.ln() - (e1 * e1 + e2 * e2) / (2.0 * d);
            }
        }
        let mx = logw.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let (mut den, mut n1, mut n2) = (0.0, 0.0, 0.0);
        for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
            if logw[i] == f64::NEG_INFINITY {
                continue;
            }
            let p = (logw[i] - mx).exp();
            den += p;
            n1 += p * (s1 * self.k * (1.0 - a * t) + a * z[0]);
            n2 += p * (s2 * k2 * (1.0 - a * t) + a * z[1]);
        }
        [n1 / den, n2 / den]
    }

    /// Guidance velocity at relative setting angle `theta`, from the singlet amplitudes of paper Eq. (1).
    pub fn velocity(&self, z: [f64; 2], t: f64, theta: f64) -> [f64; 2] {
        let sn = (theta / 2.0).sin().powi(2) / 2.0;
        let cs = (theta / 2.0).cos().powi(2) / 2.0;
        self.velocity_with_weights(z, t, |s1, s2| if s1 == s2 { sn } else { cs })
    }

    /// Guidance velocity from the two-spin Ising form, coupling `j_coupling = artanh(-cos theta)`, fields
    /// `h = k t z / D`. Finite `j_coupling` only (`|cos theta| < 1`).
    pub fn velocity_ising(&self, z: [f64; 2], t: f64, j_coupling: f64) -> [f64; 2] {
        let d = self.spreading_variance(t);
        let a = self.spreading_rate(t);
        let h = [self.k * t * z[0] / d, self.k * t * z[1] / d];
        let mut e = [0.0; 4];
        for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
            e[i] = j_coupling * s1 * s2 + h[0] * s1 + h[1] * s2;
        }
        let mx = e.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let (mut zsum, mut m1, mut m2) = (0.0, 0.0, 0.0);
        for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
            let p = (e[i] - mx).exp();
            zsum += p;
            m1 += p * s1;
            m2 += p * s2;
        }
        let kk = self.k * (1.0 - a * t);
        [kk * m1 / zsum + a * z[0], kk * m2 / zsum + a * z[1]]
    }
}

/// Classical fourth-order Runge-Kutta with fixed step, from `(z, t = 0)` to `t_end` in `steps` steps.
/// `observe(t, z)` is called after every step.
pub fn integrate_rk4(
    field: impl Fn([f64; 2], f64) -> [f64; 2],
    z0: [f64; 2],
    t_end: f64,
    steps: usize,
    mut observe: impl FnMut(f64, [f64; 2]),
) -> [f64; 2] {
    let h = t_end / steps as f64;
    let mut z = z0;
    let add = |z: [f64; 2], k: [f64; 2], s: f64| [z[0] + s * k[0], z[1] + s * k[1]];
    for n in 0..steps {
        let t = n as f64 * h;
        let k1 = field(z, t);
        let k2 = field(add(z, k1, h / 2.0), t + h / 2.0);
        let k3 = field(add(z, k2, h / 2.0), t + h / 2.0);
        let k4 = field(add(z, k3, h), t + h);
        for i in 0..2 {
            z[i] += h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        }
        observe(t + h, z);
    }
    z
}
