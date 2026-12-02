//! A pilot-wave model of the Collins-Gisin-Linden-Massar-Popescu measurement
//! in `d` dimensions.
//!
//! This crate is the `d >= 3` counterpart of `bohm-chsh`. The cost framework
//! it feeds -- extremal class, Born measure `q`, the relative entropy `-ln q`
//! -- transfers to every dimension by CGLMP's own theorem, since their `I_d`
//! has local bound 2 and algebraic maximum 4 at all `d`. What does not
//! transfer, and is rebuilt here, is the pilot-wave half.
//!
//! # Frame
//!
//! **The apparatus is not a Stern-Gerlach magnet, and cannot be.** At `d = 2`
//! CGLMP's optimal measurement coincides with spin projections along
//! directions in a plane. At `d = 3` their measurement is a Fourier-type basis with phases and is not
//! a spin-component measurement, so a spin-1 magnet would implement a
//! different observable.
//!
//! What the pilot-wave model actually requires is weaker than a magnet: an
//! apparatus that separates `d` orthogonal outcome states into `d` spatially
//! distinct wave packets. This crate models that directly. The **amplitudes**
//! come from CGLMP; the **branch centres** are the apparatus, idealised as an
//! impulse that gives outcome `k` a mean momentum `(k - (d-1)/2) K`, so the
//! packets separate linearly and symmetrically about the origin. At `d = 2`
//! that reduces to `+/- K/2`, which is `bohm-chsh`'s magnet up to the scale of
//! `K`.
//!
//! The cost framework, which is what transfers, needs only orthogonal outcomes
//! and spatial separation, so nothing it uses is lost by leaving the magnet.
//!
//! # Why the branch phases do not enter
//!
//! The state is `psi = sum_{k,l} c_{kl} |k_a> |l_b> G_{kl}(z_1, z_2)`, with the
//! outcome states orthogonal. Hence
//!
//! ```text
//!     |psi|^2 = sum_{k,l} |c_{kl}|^2 |G_{kl}|^2
//! ```
//!
//! **exactly**, with no cross terms, and the guidance velocity is the
//! `|c|^2 |G|^2`-weighted mean of the per-branch velocities. The phases of
//! `c_{kl}` therefore drop out of both the density and the velocity, and
//! taking `c_{kl} = sqrt(P_{kl})` from CGLMP's joint probabilities is exact
//! rather than an approximation. This is the same structure `bohm-chsh` uses
//! at `d = 2`, where it is easy to miss because the spin amplitudes happen to
//! be real anyway.

/// Settings for one wing pair, in CGLMP's convention where the phases enter
/// only through `alpha_a + beta_b`.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub alpha: f64,
    pub beta: f64,
}

/// CGLMP's optimal settings, Phys. Rev. Lett. **88**, 040404 (2002): the same
/// four numbers at every dimension.
pub const ALPHA: [f64; 2] = [0.0, 0.5];
pub const BETA: [f64; 2] = [0.25, -0.25];

/// Joint probability `P(A_a = k, B_b = l)` for the maximally entangled state,
/// CGLMP Eq. (15):
///
/// ```text
///     P(A_a = k, B_b = l) = 1 / ( 2 d^3 sin^2[ pi (k - l + phi) / d ] ),
///     phi = alpha_a + beta_b.
/// ```
///
/// # This is NOT a probability distribution at arbitrary settings
///
/// Summing over `k` and `l` and using
/// `sum_{n=0}^{d-1} 1 / sin^2(pi (n + phi) / d) = d^2 / sin^2(pi phi)` gives
///
/// ```text
///     sum_{k,l} P = 1 / ( 2 sin^2(pi phi) ),
/// ```
///
/// which equals one **only when `sin^2(pi phi) = 1/2`, that is `phi = 1/4` or
/// `3/4` modulo 1**. CGLMP's optimal settings give exactly
/// `phi in {1/4, -1/4, 3/4, 1/4}`, so the expression is a distribution there
/// and nowhere else. Verified: at `d = 3` the sum is `5.236068` at
/// `phi = 0.10` and `0.552786` at `phi = 0.40`.
///
/// **Consequences.** [`p_shift`] and [`i_d`], which sum this directly, are
/// valid only at those settings; `i_d` at `phi = 0.45` returns `40.57`, far
/// above its algebraic maximum of `4`, which is how this was found. Use
/// [`joint_schmidt`] for any setting sweep: it comes from the measurement
/// operators and sums to one everywhere.
///
/// [`State::cglmp`] is unaffected because it normalises, and normalising this
/// expression reproduces [`joint_schmidt`] to machine precision at every
/// `phi` -- the shape is right at all settings and only the scale is wrong.
pub fn joint(k: usize, l: usize, phi: f64, d: usize) -> f64 {
    let diff = ((k as i64 - l as i64).rem_euclid(d as i64)) as f64;
    let x = std::f64::consts::PI * (diff + phi) / d as f64;
    1.0 / (2.0 * (d as f64).powi(3) * x.sin().powi(2))
}

/// `P(A_a = B_b + c)`, summed over the `d` ways it can happen.
pub fn p_shift(phi: f64, c: i64, d: usize) -> f64 {
    (0..d)
        .map(|j| joint(((j as i64 + c).rem_euclid(d as i64)) as usize, j, phi, d))
        .sum()
}

/// The CGLMP expression `I_d`, their Eq. (6), from the four setting phases in
/// the order `(a1,b1), (a1,b2), (a2,b1), (a2,b2)`.
///
/// Local bound 2 at every `d`; algebraic maximum 4. Reproduces `2 sqrt 2` at
/// `d = 2`, `4/(6 sqrt 3 - 9)` at `d = 3` and
/// `(2/3)(sqrt 2 + sqrt(10 - sqrt 2))` at `d = 4` on the maximally entangled
/// state at [`ALPHA`] and [`BETA`].
pub fn i_d(phi: [f64; 4], d: usize) -> f64 {
    // Eq. (15) is a distribution only where sin^2(pi phi) = 1/2; see [`joint`].
    for p in phi {
        let s2 = (std::f64::consts::PI * p).sin().powi(2);
        assert!(
            (s2 - 0.5).abs() < 1e-9,
            "i_d called at phi = {p}, where CGLMP Eq. (15) is not normalised \
             (sum = {:.6}); use i_d_schmidt for a setting sweep",
            1.0 / (2.0 * s2)
        );
    }
    let (p11, p12, p21, p22) = (phi[0], phi[1], phi[2], phi[3]);
    let mut total = 0.0;
    for k in 0..d / 2 {
        let w = 1.0 - 2.0 * k as f64 / (d as f64 - 1.0);
        let ki = k as i64;
        let plus = p_shift(p11, ki, d)
            + p_shift(p21, -(ki + 1), d)
            + p_shift(p22, ki, d)
            + p_shift(p12, -ki, d);
        let minus = p_shift(p11, -(ki + 1), d)
            + p_shift(p21, ki, d)
            + p_shift(p22, -(ki + 1), d)
            + p_shift(p12, ki + 1, d);
        total += w * (plus - minus);
    }
    total
}

/// The four setting phases at CGLMP's optimal settings.
pub fn optimal_phis() -> [f64; 4] {
    [
        ALPHA[0] + BETA[0],
        ALPHA[0] + BETA[1],
        ALPHA[1] + BETA[0],
        ALPHA[1] + BETA[1],
    ]
}

/// A `d`-outcome pilot-wave state on the configuration plane.
///
/// `d^2` branch packets, one per outcome pair, each a Gaussian of initial
/// width `sigma` whose centre moves at `(k - (d-1)/2) * kdrive`.
#[derive(Clone, Debug)]
pub struct State {
    pub sigma: f64,
    pub kdrive: f64,
    pub d: usize,
    /// Squared amplitudes `|c_{kl}|^2`, row-major in `k` then `l`, normalised.
    pub w: Vec<f64>,
}

impl State {
    /// Build from CGLMP's joint probabilities at setting phase `phi`.
    pub fn cglmp(sigma: f64, kdrive: f64, d: usize, phi: f64) -> Self {
        let mut w = Vec::with_capacity(d * d);
        for k in 0..d {
            for l in 0..d {
                w.push(joint(k, l, phi, d));
            }
        }
        let z: f64 = w.iter().sum();
        for v in w.iter_mut() {
            *v /= z;
        }
        State { sigma, kdrive, d, w }
    }

    /// Mean momentum of the packet for outcome `k`, symmetric about zero.
    #[inline]
    pub fn momentum(&self, k: usize) -> f64 {
        (k as f64 - (self.d as f64 - 1.0) / 2.0) * self.kdrive
    }

    /// Centre of the packet for outcome `k` at time `t` (impulse drive).
    #[inline]
    pub fn centre(&self, k: usize, t: f64) -> f64 {
        self.momentum(k) * t
    }

    /// Spreading variance `D(t) = sigma^2 + t^2 / (4 sigma^2)`.
    #[inline]
    pub fn spread(&self, t: f64) -> f64 {
        self.sigma * self.sigma + t * t / (4.0 * self.sigma * self.sigma)
    }

    /// Unnormalised `|psi|^2`. Exact: the outcome states are orthogonal, so
    /// there are no cross terms.
    pub fn density(&self, z1: f64, z2: f64, t: f64) -> f64 {
        let dd = self.spread(t);
        let mut acc = 0.0;
        for k in 0..self.d {
            for l in 0..self.d {
                let u1 = z1 - self.centre(k, t);
                let u2 = z2 - self.centre(l, t);
                acc += self.w[k * self.d + l] * (-(u1 * u1 + u2 * u2) / (2.0 * dd)).exp();
            }
        }
        acc
    }

    /// Guidance velocities `(v1, v2)`.
    pub fn velocity(&self, z1: f64, z2: f64, t: f64) -> (f64, f64) {
        let dd = self.spread(t);
        let drift = t / (4.0 * self.sigma * self.sigma * dd);
        let (mut norm, mut n1, mut n2) = (0.0, 0.0, 0.0);
        for k in 0..self.d {
            for l in 0..self.d {
                let u1 = z1 - self.centre(k, t);
                let u2 = z2 - self.centre(l, t);
                let g = self.w[k * self.d + l] * (-(u1 * u1 + u2 * u2) / (2.0 * dd)).exp();
                norm += g;
                n1 += g * (self.momentum(k) + u1 * drift);
                n2 += g * (self.momentum(l) + u2 * drift);
            }
        }
        if norm <= f64::MIN_POSITIVE {
            // Outside the support of every branch the guidance law does not
            // define a velocity. Zero is recorded as a deliberate choice; no
            // reported trajectory may start in such a region.
            return (0.0, 0.0);
        }
        (n1 / norm, n2 / norm)
    }

    /// Dormand-Prince 5(4) from `t = 0` to `t_end`.
    pub fn integrate_to(&self, z1: f64, z2: f64, t_end: f64, rtol: f64, atol: f64) -> (f64, f64) {
        let (mut y1, mut y2, mut t) = (z1, z2, 0.0);
        let mut h = (t_end / 100.0).max(1e-6);
        const C: [f64; 7] = [0.0, 0.2, 0.3, 0.8, 8.0 / 9.0, 1.0, 1.0];
        const A: [[f64; 6]; 7] = [
            [0.0; 6],
            [0.2, 0.0, 0.0, 0.0, 0.0, 0.0],
            [3.0 / 40.0, 9.0 / 40.0, 0.0, 0.0, 0.0, 0.0],
            [44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0, 0.0, 0.0, 0.0],
            [19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0, 0.0, 0.0],
            [9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0, 0.0],
            [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0],
        ];
        const B5: [f64; 7] = [35.0 / 384.0, 0.0, 500.0 / 1113.0, 125.0 / 192.0,
                              -2187.0 / 6784.0, 11.0 / 84.0, 0.0];
        const B4: [f64; 7] = [5179.0 / 57600.0, 0.0, 7571.0 / 16695.0, 393.0 / 640.0,
                              -92097.0 / 339200.0, 187.0 / 2100.0, 1.0 / 40.0];
        while t < t_end {
            if t + h > t_end {
                h = t_end - t;
            }
            let mut k1 = [0.0f64; 7];
            let mut k2 = [0.0f64; 7];
            for s in 0..7 {
                let mut a1 = y1;
                let mut a2 = y2;
                for j in 0..s {
                    a1 += h * A[s][j] * k1[j];
                    a2 += h * A[s][j] * k2[j];
                }
                let (v1, v2) = self.velocity(a1, a2, t + C[s] * h);
                k1[s] = v1;
                k2[s] = v2;
            }
            let (mut h5a, mut h5b, mut h4a, mut h4b) = (y1, y2, y1, y2);
            for s in 0..7 {
                h5a += h * B5[s] * k1[s];
                h5b += h * B5[s] * k2[s];
                h4a += h * B4[s] * k1[s];
                h4b += h * B4[s] * k2[s];
            }
            let e1 = (h5a - h4a).abs();
            let e2 = (h5b - h4b).abs();
            let s1 = atol + rtol * h5a.abs().max(y1.abs());
            let s2 = atol + rtol * h5b.abs().max(y2.abs());
            let err = (e1 / s1).max(e2 / s2);
            if err <= 1.0 || h <= 1e-12 {
                t += h;
                y1 = h5a;
                y2 = h5b;
            }
            let fac = if err > 0.0 { 0.9 * err.powf(-0.2) } else { 5.0 };
            h *= fac.clamp(0.2, 5.0);
        }
        (y1, y2)
    }

    /// Outcome index for a final coordinate: the nearest branch centre.
    ///
    /// At `d = 2` the centres are `+/- kdrive t / 2` and this is `sign(z)`,
    /// which is `bohm-chsh`'s rule. At `d = 3` the centres are
    /// `-kdrive t, 0, +kdrive t` and the boundaries fall at
    /// `+/- kdrive t / 2`. **The rule has no free parameter**: it is fixed by
    /// the branch centres, which are fixed by the apparatus.
    pub fn outcome(&self, z: f64, t: f64) -> usize {
        let mut best = 0usize;
        let mut bd = f64::INFINITY;
        for k in 0..self.d {
            let dist = (z - self.centre(k, t)).abs();
            if dist < bd {
                bd = dist;
                best = k;
            }
        }
        best
    }
}

/// The pointwise integrand: `I_d` evaluated at a single configuration.
///
/// CGLMP's Eq. (6) is a sum of probabilities `P(A_a = B_b + c)`. At one
/// configuration the outcomes are definite, so each probability becomes the
/// indicator that the realised outcome difference equals `c` modulo `d`, and
/// `I_d` becomes an integer-valued field on the plane. Its Born average is the
/// ensemble `I_d`, which is the consistency check on this function.
///
/// `out[i][j]` holds `(k, l)`, the outcomes under setting pair `(a_i, b_j)`.
///
/// # The sign convention, and why it is not inherited from `bohm-chsh`
///
/// `bohm-chsh` finds its extremal class at `w = -4`. That is **not** the
/// direction to look at `d = 3`, and taking it over would price a class local
/// models can already reach.
///
/// Enumerating all `d^4` local deterministic assignments gives the
/// pointwise-attainable values:
///
/// ```text
///     d = 2:  {-2, +2}
///     d = 3:  {-4, -1, +2}
///     d = 4:  {-10/3, -2/3, +2}
/// ```
///
/// The maximum is `2` at every `d`, which is CGLMP's local bound. At `d = 2`
/// neither `+4` nor `-4` is locally attainable, so `bohm-chsh` reaching `-4`
/// is a signature of its nonlocality and the sign is an accident of its
/// setting convention. **At `d = 3` the value `-4` is locally attainable**, by
/// three of the eighty-one assignments, so it prices nothing. The nonlocal
/// extreme at every `d` is `I_d = +4`, the algebraic maximum, and that is the
/// extremal class this crate uses.
///
/// A configuration can exceed the local bound here because the outcome maps
/// are built per setting pair: `A` under `(a, b)` need not equal `A` under
/// `(a, b')`. The four-outcome parametrisation CGLMP's bound rests on does not
/// apply to a signalling assignment, which is exactly what the pilot-wave
/// dynamics produces.
pub fn i_d_pointwise(out: [[(usize, usize); 2]; 2], d: usize) -> f64 {
    let di = d as i64;
    // Indicator that x - y == c (mod d).
    let ind = |x: usize, y: usize, c: i64| -> f64 {
        if (x as i64 - y as i64 - c).rem_euclid(di) == 0 { 1.0 } else { 0.0 }
    };
    let (a11, b11) = out[0][0];
    let (a12, b12) = out[0][1];
    let (a21, b21) = out[1][0];
    let (a22, b22) = out[1][1];

    let mut total = 0.0;
    for k in 0..d / 2 {
        let w = 1.0 - 2.0 * k as f64 / (d as f64 - 1.0);
        let ki = k as i64;
        // P(A1 = B1 + k), P(B1 = A2 + k + 1), P(A2 = B2 + k), P(B2 = A1 + k)
        let plus = ind(a11, b11, ki)
            + ind(b21, a21, ki + 1)
            + ind(a22, b22, ki)
            + ind(b12, a12, ki);
        // the same four with the shifts CGLMP subtracts
        let minus = ind(a11, b11, -(ki + 1))
            + ind(b21, a21, -ki)
            + ind(a22, b22, -(ki + 1))
            + ind(b12, a12, -(ki + 1));
        total += w * (plus - minus);
    }
    total
}

/// Joint probability `P(A_a = k, B_b = l)` for a general Schmidt state
/// `sum_j lambda_j |j j>` under CGLMP's measurement.
///
/// Their bases are
///
/// ```text
///     |k>_A = (1/sqrt d) sum_j exp( i 2 pi j (k + alpha_a) / d ) |j>,
///     |l>_B = (1/sqrt d) sum_j exp( i 2 pi j (-l + beta_b) / d ) |j>,
/// ```
///
/// so `P(A = k, B = l) = |(1/d) sum_j lambda_j exp(-i 2 pi j (k - l + phi)/d)|^2`
/// with `phi = alpha_a + beta_b`.
///
/// At `lambda_j = 1 / sqrt d` this reduces to [`joint`], CGLMP Eq. (15), which
/// the tests check to `1.11e-16`.
///
/// In the expression above `k` and `l` occur only in the combination `k - l`, for
/// every `lambda`; and since `j` is an integer, replacing `k - l` by
/// `k - l + d` changes each angle by a multiple of `2 pi` and leaves every term
/// unchanged. Hence `w_kl = f((k - l) mod d)` identically, and the `d`-class
/// structure is a property of the **measurement**, not of the state.
///
/// The consequence is load-bearing elsewhere. A circulant of unequal entries is
/// never totally positive of order two at `d >= 3`, an argument stated in
/// `papers/flow-structure-above-two` for the maximally entangled state; it
/// therefore holds at **every** state in the family, so total positivity is not
/// restored anywhere inside the state space and any construction crossing it
/// deforms the kernel rather than the state.
///
/// `lambda` is normalised internally.
pub fn joint_schmidt(k: usize, l: usize, phi: f64, lambda: &[f64], d: usize) -> f64 {
    let norm: f64 = lambda.iter().map(|x| x * x).sum::<f64>().sqrt();
    let (mut re, mut im) = (0.0, 0.0);
    for (j, &lj) in lambda.iter().enumerate().take(d) {
        let ang = -2.0 * std::f64::consts::PI * j as f64
            * (k as f64 - l as f64 + phi)
            / d as f64;
        re += (lj / norm) * ang.cos();
        im += (lj / norm) * ang.sin();
    }
    (re * re + im * im) / (d * d) as f64
}

/// `P(A_a = B_b + c)` for a general Schmidt state.
pub fn p_shift_schmidt(phi: f64, c: i64, lambda: &[f64], d: usize) -> f64 {
    (0..d)
        .map(|j| {
            joint_schmidt(
                ((j as i64 + c).rem_euclid(d as i64)) as usize,
                j,
                phi,
                lambda,
                d,
            )
        })
        .sum()
}

/// The ensemble `I_d` for a general Schmidt state at the four setting phases.
pub fn i_d_schmidt(phi: [f64; 4], lambda: &[f64], d: usize) -> f64 {
    let (p11, p12, p21, p22) = (phi[0], phi[1], phi[2], phi[3]);
    let mut total = 0.0;
    for k in 0..d / 2 {
        let w = 1.0 - 2.0 * k as f64 / (d as f64 - 1.0);
        let ki = k as i64;
        let plus = p_shift_schmidt(p11, ki, lambda, d)
            + p_shift_schmidt(p21, -(ki + 1), lambda, d)
            + p_shift_schmidt(p22, ki, lambda, d)
            + p_shift_schmidt(p12, -ki, lambda, d);
        let minus = p_shift_schmidt(p11, -(ki + 1), lambda, d)
            + p_shift_schmidt(p21, ki, lambda, d)
            + p_shift_schmidt(p22, -(ki + 1), lambda, d)
            + p_shift_schmidt(p12, ki + 1, lambda, d);
        total += w * (plus - minus);
    }
    total
}

impl State {
    /// Build from a general Schmidt state rather than the maximally entangled
    /// one. `State::cglmp` is the special case `lambda_j = 1 / sqrt d`.
    pub fn schmidt(sigma: f64, kdrive: f64, d: usize, phi: f64, lambda: &[f64]) -> Self {
        let mut w = Vec::with_capacity(d * d);
        for k in 0..d {
            for l in 0..d {
                w.push(joint_schmidt(k, l, phi, lambda, d));
            }
        }
        let z: f64 = w.iter().sum();
        for v in w.iter_mut() {
            *v /= z;
        }
        State { sigma, kdrive, d, w }
    }
}

/// Minimise `KL(sigma || m)` over distributions on the pattern classes subject
/// to `sum_P sigma_P g_P = 0`, returning the divergence in nats.
///
/// # Where this is used and why it is exact
///
/// On the extremal class `I_d = +4` every indicator in CGLMP's positive group
/// fires, which pins Bob's outcome to Alice's under each setting pair -- at
/// `d = 3`, `B11 = A11`, `B21 = A21 + 1`, `B22 = A22`, `B12 = A12`. So all the
/// no-signalling functionals are functions of Alice's four-outcome pattern
/// alone, of which there are at most `d^4`. The divergence then splits as
///
/// ```text
///     KL(sigma || p_ext) = sum_P sigma_P ln(sigma_P / m_P)
///                        + sum_P sigma_P KL(sigma|_P || p_ext|_P),
/// ```
///
/// and the second sum is minimised at zero by keeping the within-pattern shape,
/// which no constraint touches. The reduction is exact, not an approximation.
///
/// # The solver, and the two failure modes it is built around
///
/// **The covariance is singular but consistent.** Some functionals are
/// identically zero on the extremal class, making their constraints redundant
/// rather than obstructive. Gaussian elimination reports no solution; the
/// correct step is a pseudo-inverse that drops null directions after checking
/// their mean components vanish, and returns `None` only when a null direction
/// carries a nonzero mean, which is genuine infeasibility.
///
/// **The optimum can sit on the boundary of the simplex.** When a constraint
/// forces some pattern's weight to zero, the exponential family reaches it only
/// as the multipliers diverge. Convergence is therefore taken on the **value**
/// `-ln Z` rather than on the multipliers, with a capped step so a boundary
/// optimum walks out rather than overshooting.
///
/// Returns `None` if a null direction carries a nonzero mean, which means no
/// no-signalling distribution exists on the given support and the cost is
/// infinite. On success returns the divergence `-ln Z` **and** the optimal
/// distribution `sigma`, so a caller can recompute the divergence directly as
/// `sum sigma ln(sigma / m)` and check the two against each other.
pub fn min_kl_no_signalling(
    mass: &[f64],
    g: &[Vec<f64>],
    max_iter: usize,
) -> Option<(f64, Vec<f64>)> {
    const EIG_TOL: f64 = 1e-9;
    let nc = g.first().map(|v| v.len()).unwrap_or(0);
    if nc == 0 || mass.is_empty() {
        return Some((0.0, mass.to_vec()));
    }
    let mut lam = vec![0.0f64; nc];
    let mut prev = f64::INFINITY;
    let mut lnz = 0.0;
    let mut mean = vec![0.0f64; nc];

    for _ in 0..max_iter {
        let ex: Vec<f64> = g
            .iter()
            .map(|gv| lam.iter().zip(gv).map(|(l, v)| l * v).sum::<f64>())
            .collect();
        let mx = ex.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let un: Vec<f64> = mass
            .iter()
            .zip(&ex)
            .map(|(&w0, &x)| w0 * (x - mx).exp())
            .collect();
        let zs: f64 = un.iter().sum();
        if !zs.is_finite() || zs <= 0.0 {
            break;
        }
        lnz = zs.ln() + mx;
        mean = vec![0.0; nc];
        for (s0, gv) in un.iter().zip(g) {
            for k in 0..nc {
                mean[k] += s0 * gv[k];
            }
        }
        for v in mean.iter_mut() {
            *v /= zs;
        }
        if (prev - lnz).abs() < 1e-15 {
            break;
        }
        prev = lnz;

        let mut cov = vec![vec![0.0f64; nc]; nc];
        for (s0, gv) in un.iter().zip(g) {
            let f = s0 / zs;
            for k in 0..nc {
                for l in 0..nc {
                    cov[k][l] += f * (gv[k] - mean[k]) * (gv[l] - mean[l]);
                }
            }
        }
        let (lv, vv) = jacobi_sym(&cov);
        let mut step = vec![0.0f64; nc];
        for k in 0..nc {
            let proj: f64 = (0..nc).map(|i| vv[i][k] * mean[i]).sum();
            if lv[k].abs() <= EIG_TOL {
                if proj.abs() > EIG_TOL {
                    return None;
                }
                continue;
            }
            let c = proj / lv[k];
            for i in 0..nc {
                step[i] += c * vv[i][k];
            }
        }
        let nrm = step.iter().fold(0.0f64, |a, v| a.max(v.abs()));
        let sc = if nrm > 1.0 { 1.0 / nrm } else { 1.0 };
        for k in 0..nc {
            lam[k] -= sc * step[k];
        }
    }
    let residual = mean.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    if residual > 1e-6 {
        return None;
    }
    // The optimal distribution at the multipliers reached.
    let ex: Vec<f64> = g
        .iter()
        .map(|gv| lam.iter().zip(gv).map(|(l, v)| l * v).sum::<f64>())
        .collect();
    let mx = ex.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let un: Vec<f64> = mass
        .iter()
        .zip(&ex)
        .map(|(&w0, &x)| w0 * (x - mx).exp())
        .collect();
    let zs: f64 = un.iter().sum();
    let sigma: Vec<f64> = un.iter().map(|v| v / zs).collect();
    Some((-lnz, sigma))
}

/// Cyclic Jacobi eigendecomposition of a symmetric matrix; eigenvectors are
/// returned as columns.
pub fn jacobi_sym(a_in: &[Vec<f64>]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n = a_in.len();
    let mut a: Vec<Vec<f64>> = a_in.to_vec();
    let mut v = vec![vec![0.0f64; n]; n];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _ in 0..200 {
        let mut off = 0.0;
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    off += a[i][j] * a[i][j];
                }
            }
        }
        if off < 1e-30 {
            break;
        }
        for p in 0..n - 1 {
            for q in p + 1..n {
                if a[p][q].abs() < 1e-30 {
                    continue;
                }
                let th = 0.5 * (a[q][q] - a[p][p]) / a[p][q];
                let t = th.signum() / (th.abs() + (th * th + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let sn = t * c;
                let mut b = a.clone();
                for k in 0..n {
                    b[p][k] = c * a[p][k] - sn * a[q][k];
                    b[q][k] = sn * a[p][k] + c * a[q][k];
                }
                let mut d = b.clone();
                for k in 0..n {
                    d[k][p] = c * b[k][p] - sn * b[k][q];
                    d[k][q] = sn * b[k][p] + c * b[k][q];
                }
                a = d;
                let mut nv = v.clone();
                for k in 0..n {
                    nv[k][p] = c * v[k][p] - sn * v[k][q];
                    nv[k][q] = sn * v[k][p] + c * v[k][q];
                }
                v = nv;
            }
        }
    }
    ((0..n).map(|i| a[i][i]).collect(), v)
}
