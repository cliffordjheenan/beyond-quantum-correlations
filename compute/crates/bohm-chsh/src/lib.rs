//! CHSH correlations from de Broglie-Bohm trajectories in a two-particle
//! Stern-Gerlach model, evaluated against an arbitrary distribution of
//! initial configurations.
//!
//! # Model
//!
//! Two spin-1/2 particles, each confined to one spatial coordinate: the
//! deflection axis of its own Stern-Gerlach magnet. Configuration space is
//! therefore two-dimensional, `(z1, z2)`, and the wave function is a
//! four-component spinor field on it. Units are hbar = m = 1.
//!
//! The spin state is the singlet
//!
//! ```text
//!     |Psi> = ( |up down> - |down up> ) / sqrt(2)
//! ```
//!
//! Alice's magnet measures spin along a direction at angle `alpha` to the
//! z-axis in the x-z plane; Bob's along `beta`. Expanding the singlet in the
//! product eigenbasis of those two directions gives four real amplitudes
//! `c[s1][s2]`, computed in [`amplitudes`].
//!
//! The Stern-Gerlach interaction is idealised as an impulse: the branch with
//! spin eigenvalue `s = +1` along the local setting axis receives mean
//! momentum `+k`, the branch with `s = -1` receives `-k`. After the impulse
//! each branch is a free Gaussian wave packet of initial width `sigma`, so
//! with hbar = m = 1 the branch spatial factors are
//!
//! ```text
//!     phi_s(z, t) = exp[ i s k z - (z - s k t)^2 / (4 sigma s_t) ],
//!     s_t = sigma + i t / (2 sigma),
//! ```
//!
//! up to a normalisation and a phase common to all four branches, both of
//! which cancel in every quantity computed here. The full state is
//!
//! ```text
//!     psi(z1, z2, t) = sum_{s1,s2} c[s1][s2] phi_{s1}(z1,t) phi_{s2}(z2,t)
//!                                  |a_{s1}> |b_{s2}> .
//! ```
//!
//! # Guidance
//!
//! For a spinor wave function the de Broglie-Bohm velocity is
//!
//! ```text
//!     v_j = (hbar/m) Im( psi^dagger d_j psi ) / ( psi^dagger psi ),
//! ```
//!
//! with the spinor inner product in both numerator and denominator. The four
//! spin basis states `|a_{s1}>|b_{s2}>` are orthonormal, so all cross terms
//! vanish and both sums run over branches only. Writing
//! `D = sigma^2 + t^2/(4 sigma^2)` for the spreading variance and
//! `G(u) = exp(-u^2 / (2 D))`, the branch modulus squared is
//! `|phi_s(z,t)|^2 = G(z - s k t)` and
//!
//! ```text
//!     Im(phi_s^* d_z phi_s) / |phi_s|^2 = s k + (z - s k t) t / (4 sigma^2 D),
//! ```
//!
//! so that
//!
//! ```text
//!     v_1(z1,z2,t) = SUM / NORM,
//!     SUM  = sum_{s1,s2} c^2 G(z1 - s1 k t) G(z2 - s2 k t)
//!                        [ s1 k + (z1 - s1 k t) t / (4 sigma^2 D) ],
//!     NORM = sum_{s1,s2} c^2 G(z1 - s1 k t) G(z2 - s2 k t),
//! ```
//!
//! and symmetrically for `v_2`. Every quantity is real; no complex arithmetic
//! is required. Note that `v_1` depends on `z2` and on both settings through
//! the amplitudes `c`: that dependence is the nonlocality of the theory, and
//! it is what allows the model to reach the quantum value in equilibrium.
//!
//! # Outcomes
//!
//! A run's outcome is the sign of each coordinate once the branches have
//! separated: `A = sgn(z1(T))`, `B = sgn(z2(T))`. Both are deterministic
//! functions of the initial configuration `(z1, z2)` and of *both* settings.
//! They are therefore not of the form `A(z1, alpha) B(z2, beta)`; a model of
//! that form is a local hidden-variable model and is bounded by 2 for every
//! distribution of initial configurations, Born or otherwise.
//!
//! # Method
//!
//! Outcomes are computed once per setting pair on a fixed grid of initial
//! configurations, giving an [`OutcomeMap`]. Correlators and marginals for any
//! distribution are then quadratures against that map. No Monte Carlo sampling
//! is used anywhere, so no sampling-noise floor enters; the error is
//! quadrature and trajectory-integration error, bounded by refinement.
//!
//! # Citations
//!
//! Bohm, D. "A suggested interpretation of the quantum theory in terms of
//! 'hidden' variables. I." Physical Review, volume 85, pages 166-179, 1952.
//! DOI 10.1103/PhysRev.85.166. Cited for the guidance equation. The scalar
//! guidance law is standard; the spinor form used here is stated in the module
//! text above and is what the code implements.
//!
//! Clauser, J. F., Horne, M. A., Shimony, A., and Holt, R. A. "Proposed
//! experiment to test local hidden-variable theories." Physical Review
//! Letters, volume 23, pages 880-884, 1969. DOI 10.1103/PhysRevLett.23.880.
//! Cited for the correlation combination, which is written out in [`chsh`];
//! the classical bound of 2 is derived rather than taken from this source.


use numerics::OdeSystem;

/// Spin-measurement directions for the two wings, as angles in radians from
/// the z-axis in the x-z plane. `a` is Alice's, `b` is Bob's.
#[derive(Clone, Copy, Debug)]
pub struct Settings {
    pub a: f64,
    pub b: f64,
}

/// Real expansion amplitudes of the spin singlet in the product eigenbasis of
/// the two setting directions, indexed `[s1][s2]` with index 0 meaning the
/// eigenvalue `+1` and index 1 meaning `-1`.
///
/// With both directions in the x-z plane the amplitudes are real:
///
/// ```text
///     c[+][+] = c[-][-] =  sin((b - a)/2) / sqrt(2),
///     c[+][-] = c[-][+] = -cos((b - a)/2) / sqrt(2) * (-1)^... ,
/// ```
///
/// computed directly below from the eigenvectors rather than from a closed
/// form, so that the sign convention is fixed by the construction. The
/// resulting probabilities reproduce the singlet correlation `-cos(a - b)`,
/// which is checked in `tests/equilibrium.rs`.
pub fn amplitudes(s: Settings) -> [[f64; 2]; 2] {
    // Eigenvectors of sigma . n for n at angle g in the x-z plane:
    //   |n,+> = ( cos(g/2),  sin(g/2) ),  |n,-> = ( -sin(g/2), cos(g/2) ).
    let ea = [
        [(s.a / 2.0).cos(), (s.a / 2.0).sin()],
        [-(s.a / 2.0).sin(), (s.a / 2.0).cos()],
    ];
    let eb = [
        [(s.b / 2.0).cos(), (s.b / 2.0).sin()],
        [-(s.b / 2.0).sin(), (s.b / 2.0).cos()],
    ];
    let inv_sqrt2 = 1.0 / std::f64::consts::SQRT_2;
    let mut c = [[0.0; 2]; 2];
    for (i, eai) in ea.iter().enumerate() {
        for (j, ebj) in eb.iter().enumerate() {
            // <a_i b_j | (|up down> - |down up>)/sqrt(2)>, real components.
            c[i][j] = inv_sqrt2 * (eai[0] * ebj[1] - eai[1] * ebj[0]);
        }
    }
    c
}

/// Amplitudes for a product (unentangled) spin state, used as the null case:
/// with these the outcome functions factorise and the CHSH combination is
/// bounded by 2 for every distribution of initial configurations.
///
/// The state is `|a_up> |b_up>` expressed in the same product eigenbasis,
/// where `a_up` and `b_up` are spin up along the z-axis.
pub fn amplitudes_product(s: Settings) -> [[f64; 2]; 2] {
    let ea = [
        [(s.a / 2.0).cos(), (s.a / 2.0).sin()],
        [-(s.a / 2.0).sin(), (s.a / 2.0).cos()],
    ];
    let eb = [
        [(s.b / 2.0).cos(), (s.b / 2.0).sin()],
        [-(s.b / 2.0).sin(), (s.b / 2.0).cos()],
    ];
    let mut c = [[0.0; 2]; 2];
    for (i, eai) in ea.iter().enumerate() {
        for (j, ebj) in eb.iter().enumerate() {
            c[i][j] = eai[0] * ebj[0];
        }
    }
    c
}

/// Real expansion amplitudes for the one-parameter family of pure entangled
/// spin states `cos(theta) |up down> - sin(theta) |down up>`, in the product
/// eigenbasis of the two setting directions, indexed `[s1][s2]` as in
/// [`amplitudes`]. `theta = pi/4` is the singlet, up to normalisation.
///
/// The parity argument that pins the marginals at one half requires
/// `c[-s1][-s2]^2 = c[s1][s2]^2`. Writing `A = cos(a/2) sin(b/2)` and
/// `B = sin(a/2) cos(b/2)`, this family gives
/// `c[+][+] = cos(theta) A - sin(theta) B` and
/// `c[-][-] = sin(theta) A - cos(theta) B`, which are equal only when
/// `(cos theta - sin theta)(A + B) = 0`, that is when `theta = pi/4` or when
/// `sin((a + b)/2) = 0`. The symmetry is therefore a property of the
/// maximally entangled state and of special settings, not of the family.
pub fn amplitudes_partial(s: Settings, theta: f64) -> [[f64; 2]; 2] {
    let ea = [
        [(s.a / 2.0).cos(), (s.a / 2.0).sin()],
        [-(s.a / 2.0).sin(), (s.a / 2.0).cos()],
    ];
    let eb = [
        [(s.b / 2.0).cos(), (s.b / 2.0).sin()],
        [-(s.b / 2.0).sin(), (s.b / 2.0).cos()],
    ];
    let mut c = [[0.0; 2]; 2];
    for (i, eai) in ea.iter().enumerate() {
        for (j, ebj) in eb.iter().enumerate() {
            c[i][j] = theta.cos() * eai[0] * ebj[1] - theta.sin() * eai[1] * ebj[0];
        }
    }
    c
}

/// How the Stern-Gerlach magnet acts on a branch.
///
/// `Impulse` is the idealisation used for the first results: the `s = +1`
/// branch acquires mean momentum `+k` instantaneously at `t = 0` and then
/// evolves freely, so its centre moves as `s k t`.
///
/// `ConstantForce` is the finite-duration magnet. A linear potential `-s F z`
/// acts for `0 <= t <= t_sg`, after which the branch evolves freely with the
/// momentum it acquired. Under a linear potential a Gaussian packet evolves
/// exactly as a freely spreading packet in a uniformly accelerated frame, so
/// the spreading law is unchanged and only the branch centre and mean momentum
/// differ:
///
/// ```text
///     t <= t_sg:   p = s F t,       d = s F t^2 / 2
///     t >  t_sg:   p = s F t_sg,    d = s F t_sg^2 / 2 + s F t_sg (t - t_sg)
/// ```
///
/// The phase `-F^2 t^3 / 6` generated by the linear potential is common to all
/// four branches, because it depends on `F^2` rather than on `s F`, and
/// cancels in every quantity computed here.
#[derive(Clone, Copy, Debug)]
pub enum Drive {
    /// Instantaneous momentum kick of magnitude `k` (taken from [`State::k`]).
    Impulse,
    /// Impulse of magnitude `k` on the first wing and `k2` on the second, so
    /// the two magnets differ from each other while neither depends on its
    /// setting. Used to separate two conditions that are easily conflated: a
    /// gradient that differs *between wings*, and a gradient that depends on
    /// the chosen *orientation*. Only the second can break the dependence of
    /// the outcome product on `|a - b|` alone, because the branch weights are
    /// functions of the setting difference while the impulses are fixed
    /// constants.
    AsymmetricImpulse { k2: f64 },
    /// Constant force of magnitude `k` (taken from [`State::k`]) acting for
    /// `t_sg`, then free evolution.
    ConstantForce { t_sg: f64 },
}

impl Drive {
    /// Mean momentum of the branch with spin eigenvalue `s` at time `t`, on
    /// wing `w` (0 or 1).
    #[inline]
    pub fn momentum(&self, k: f64, s: f64, t: f64, w: usize) -> f64 {
        match *self {
            Drive::Impulse => s * k,
            Drive::AsymmetricImpulse { k2 } => s * if w == 0 { k } else { k2 },
            Drive::ConstantForce { t_sg } => s * k * t.min(t_sg),
        }
    }

    /// Centre of the branch with spin eigenvalue `s` at time `t`, on wing `w`.
    #[inline]
    pub fn centre(&self, k: f64, s: f64, t: f64, w: usize) -> f64 {
        match *self {
            Drive::Impulse => s * k * t,
            Drive::AsymmetricImpulse { k2 } => s * if w == 0 { k } else { k2 } * t,
            Drive::ConstantForce { t_sg } => {
                let td = t.min(t_sg);
                s * k * td * td / 2.0 + s * k * td * (t - td)
            }
        }
    }
}

/// The two-particle state: branch amplitudes plus wave-packet parameters.
#[derive(Clone, Copy, Debug)]
pub struct State {
    /// Initial width of each branch wave packet.
    pub sigma: f64,
    /// Impulse momentum, or force magnitude, depending on [`State::drive`].
    pub k: f64,
    /// Branch amplitudes `c[s1][s2]`.
    pub c: [[f64; 2]; 2],
    /// How the magnet acts.
    pub drive: Drive,
}

impl State {
    /// Spreading variance `D(t) = sigma^2 + t^2 / (4 sigma^2)`.
    #[inline]
    pub fn spread(&self, t: f64) -> f64 {
        self.sigma * self.sigma + t * t / (4.0 * self.sigma * self.sigma)
    }

    /// Unnormalised `psi^dagger psi` at `(z1, z2, t)`.
    pub fn density(&self, z1: f64, z2: f64, t: f64) -> f64 {
        let d = self.spread(t);
        let mut acc = 0.0;
        for (i, si) in [1.0_f64, -1.0].iter().enumerate() {
            for (j, sj) in [1.0_f64, -1.0].iter().enumerate() {
                let u1 = z1 - self.drive.centre(self.k, *si, t, 0);
                let u2 = z2 - self.drive.centre(self.k, *sj, t, 1);
                let g = (-(u1 * u1 + u2 * u2) / (2.0 * d)).exp();
                acc += self.c[i][j] * self.c[i][j] * g;
            }
        }
        acc
    }

    /// Guidance velocities `(v1, v2)` at `(z1, z2, t)`.
    pub fn velocity(&self, z1: f64, z2: f64, t: f64) -> (f64, f64) {
        let d = self.spread(t);
        let drift = t / (4.0 * self.sigma * self.sigma * d);
        let mut norm = 0.0;
        let mut num1 = 0.0;
        let mut num2 = 0.0;
        for (i, si) in [1.0_f64, -1.0].iter().enumerate() {
            for (j, sj) in [1.0_f64, -1.0].iter().enumerate() {
                let u1 = z1 - self.drive.centre(self.k, *si, t, 0);
                let u2 = z2 - self.drive.centre(self.k, *sj, t, 1);
                let w = self.c[i][j] * self.c[i][j] * (-(u1 * u1 + u2 * u2) / (2.0 * d)).exp();
                norm += w;
                num1 += w * (self.drive.momentum(self.k, *si, t, 0) + u1 * drift);
                num2 += w * (self.drive.momentum(self.k, *sj, t, 1) + u2 * drift);
            }
        }
        if norm <= f64::MIN_POSITIVE {
            // Far outside the support of every branch the velocity field is
            // not defined by the guidance law. Returning zero here is a
            // deliberate choice recorded so it can be checked: no trajectory
            // used in a reported result may start in such a region, which
            // `OutcomeMap::underflow_fraction` reports.
            return (0.0, 0.0);
        }
        (num1 / norm, num2 / norm)
    }
}

impl State {
    /// Integrate one trajectory from `(z1, z2)` at time zero to `t_end` and
    /// return the final coordinates, rather than only their signs. Used to
    /// diagnose cells whose outcome is numerically ambiguous because the
    /// trajectory ends close to a coordinate zero.
    pub fn integrate_to(&self, z1: f64, z2: f64, t_end: f64, rtol: f64, atol: f64) -> (f64, f64) {
        let dp = numerics::DormandPrince54::new(rtol, atol);
        let mut y = [z1, z2];
        dp.integrate(self, 0.0, t_end, &mut y, t_end / 1000.0);
        (y[0], y[1])
    }
}

impl OdeSystem for State {
    fn dim(&self) -> usize {
        2
    }
    fn eval(&self, t: f64, y: &[f64], dydt: &mut [f64]) {
        let (v1, v2) = self.velocity(y[0], y[1], t);
        dydt[0] = v1;
        dydt[1] = v2;
    }
}

/// Deterministic outcomes `(A, B)` in `{-1, +1}` for every initial
/// configuration on a square grid, for one setting pair.
#[derive(Clone, Debug)]
pub struct OutcomeMap {
    /// Half-width of the grid in each coordinate; the grid covers
    /// `[-half, half]^2`.
    pub half: f64,
    /// Number of grid points per axis.
    pub n: usize,
    /// Outcome `A` at each grid point, row-major in `(i1, i2)`.
    pub a: Vec<i8>,
    /// Outcome `B` at each grid point, row-major in `(i1, i2)`.
    pub b: Vec<i8>,
    /// Number of grid points at which the guidance denominator underflowed at
    /// the initial time.
    pub underflow: usize,
    /// The state the map was built from.
    pub state: State,
}

impl OutcomeMap {
    /// Grid coordinate along one axis.
    #[inline]
    pub fn coord(&self, i: usize) -> f64 {
        -self.half + 2.0 * self.half * (i as f64 + 0.5) / (self.n as f64)
    }

    /// Fraction of grid points whose guidance denominator underflowed.
    pub fn underflow_fraction(&self) -> f64 {
        self.underflow as f64 / (self.n * self.n) as f64
    }

    /// Integrate every grid point to time `t_end` and record the sign of each
    /// final coordinate. `rtol` and `atol` are passed to the adaptive
    /// Dormand-Prince 5(4) integrator; adaptivity is required because the
    /// guidance field varies rapidly where branch weights cross over.
    pub fn build(state: State, half: f64, n: usize, t_end: f64, rtol: f64, atol: f64) -> Self {
        let dp = numerics::DormandPrince54::new(rtol, atol);
        let mut a = vec![0i8; n * n];
        let mut b = vec![0i8; n * n];
        let mut underflow = 0usize;
        let coord = |i: usize| -half + 2.0 * half * (i as f64 + 0.5) / (n as f64);
        for i1 in 0..n {
            let z1 = coord(i1);
            for i2 in 0..n {
                let z2 = coord(i2);
                if state.density(z1, z2, 0.0) <= f64::MIN_POSITIVE {
                    underflow += 1;
                }
                let mut y = [z1, z2];
                dp.integrate(&state, 0.0, t_end, &mut y, t_end / 1000.0);
                a[i1 * n + i2] = if y[0] >= 0.0 { 1 } else { -1 };
                b[i1 * n + i2] = if y[1] >= 0.0 { 1 } else { -1 };
            }
        }
        OutcomeMap {
            half,
            n,
            a,
            b,
            underflow,
            state,
        }
    }

    /// As [`OutcomeMap::build`], but equivariant by construction: only the
    /// cells with `c < reflected(c)` are integrated, and the reflected cell is
    /// assigned the negated outcome.
    ///
    /// The guidance field is exactly odd for the singlet, so
    /// `A(-z) = -A(z)` holds in the model. It does not hold in floating point
    /// once a trajectory passes near the origin, which is a zero of the field
    /// and therefore a stagnation point: trajectories launched beside it
    /// separate exponentially and the mirror image of a computed trajectory
    /// stops being the computed trajectory of the mirror image. Measured, that
    /// affects 60 cells of 10.24 million across 64 settings, every one of them
    /// within 0.053 of the origin against a packet width of 1. Imposing the
    /// symmetry removes the artefact and halves the work; the difference it
    /// makes to any reported quantity is bounded by
    /// `tests/equivariance.rs`.
    pub fn build_equivariant(
        state: State,
        half: f64,
        n: usize,
        t_end: f64,
        rtol: f64,
        atol: f64,
    ) -> Self {
        assert!(n % 2 == 0, "grid must have an even number of points per axis so that no cell is its own reflection");
        let dp = numerics::DormandPrince54::new(rtol, atol);
        let mut a = vec![0i8; n * n];
        let mut b = vec![0i8; n * n];
        let mut underflow = 0usize;
        let coord = |i: usize| -half + 2.0 * half * (i as f64 + 0.5) / (n as f64);
        for i1 in 0..n {
            let z1 = coord(i1);
            for i2 in 0..n {
                let c = i1 * n + i2;
                let r = (n - 1 - i1) * n + (n - 1 - i2);
                if c >= r {
                    continue;
                }
                let z2 = coord(i2);
                if state.density(z1, z2, 0.0) <= f64::MIN_POSITIVE {
                    underflow += 2;
                }
                let mut y = [z1, z2];
                dp.integrate(&state, 0.0, t_end, &mut y, t_end / 1000.0);
                let (sa, sb) = (
                    if y[0] >= 0.0 { 1i8 } else { -1 },
                    if y[1] >= 0.0 { 1i8 } else { -1 },
                );
                a[c] = sa;
                b[c] = sb;
                a[r] = -sa;
                b[r] = -sb;
            }
        }
        OutcomeMap {
            half,
            n,
            a,
            b,
            underflow,
            state,
        }
    }

    /// Correlator `E = <A B>` under the configuration distribution `rho`,
    /// evaluated by midpoint quadrature on the map's own grid. `rho` need not
    /// be normalised; it is normalised over the grid.
    pub fn correlator<F: Fn(f64, f64) -> f64>(&self, rho: F) -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for i1 in 0..self.n {
            let z1 = self.coord(i1);
            for i2 in 0..self.n {
                let z2 = self.coord(i2);
                let w = rho(z1, z2);
                den += w;
                num += w * (self.a[i1 * self.n + i2] as f64) * (self.b[i1 * self.n + i2] as f64);
            }
        }
        num / den
    }

    /// Alice's marginal `P(A = +1)` under `rho`.
    pub fn marginal_a<F: Fn(f64, f64) -> f64>(&self, rho: F) -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for i1 in 0..self.n {
            let z1 = self.coord(i1);
            for i2 in 0..self.n {
                let z2 = self.coord(i2);
                let w = rho(z1, z2);
                den += w;
                if self.a[i1 * self.n + i2] > 0 {
                    num += w;
                }
            }
        }
        num / den
    }

    /// Bob's marginal `P(B = +1)` under `rho`.
    pub fn marginal_b<F: Fn(f64, f64) -> f64>(&self, rho: F) -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for i1 in 0..self.n {
            let z1 = self.coord(i1);
            for i2 in 0..self.n {
                let z2 = self.coord(i2);
                let w = rho(z1, z2);
                den += w;
                if self.b[i1 * self.n + i2] > 0 {
                    num += w;
                }
            }
        }
        num / den
    }
}

/// The CHSH combination in the form used throughout this crate:
///
/// ```text
///     S = E(a,b) + E(a,b') + E(a',b) - E(a',b').
/// ```
///
/// Exactly one term carries the minus sign, which is what makes the single-run
/// factorisation `A(b + b') + A'(b - b')` collapse to plus or minus 2 for
/// deterministic local outcomes.
pub fn chsh(e_ab: f64, e_abp: f64, e_apb: f64, e_apbp: f64) -> f64 {
    e_ab + e_abp + e_apb - e_apbp
}

/// Signalling capacity: the total variation distance between Alice's marginal
/// under two of Bob's settings, maximised over Alice's setting, plus the
/// symmetric quantity for Bob. With two outcomes the total variation distance
/// reduces to twice the absolute difference of the `+1` probabilities.
///
/// Zero exactly when neither party's marginal depends on the other's setting.
pub fn signalling(alice: [[f64; 2]; 2], bob: [[f64; 2]; 2]) -> f64 {
    // alice[i][j] = P(A = +1) with Alice's setting i and Bob's setting j.
    let a_dep = (0..2)
        .map(|i| 2.0 * (alice[i][0] - alice[i][1]).abs())
        .fold(0.0_f64, f64::max);
    // bob[i][j] = P(B = +1) with Alice's setting i and Bob's setting j.
    let b_dep = (0..2)
        .map(|j| 2.0 * (bob[0][j] - bob[1][j]).abs())
        .fold(0.0_f64, f64::max);
    a_dep.max(b_dep)
}

/// Product-Gaussian configuration distribution of variance `var` in each
/// coordinate, centred at the origin. `var = sigma^2` is the equilibrium
/// distribution `|psi(z1, z2, 0)|^2` for a state of width `sigma`, because at
/// `t = 0` all four branches coincide in modulus.
pub fn gaussian(var: f64) -> impl Fn(f64, f64) -> f64 {
    move |z1: f64, z2: f64| (-(z1 * z1 + z2 * z2) / (2.0 * var)).exp()
}

impl OutcomeMap {
    /// Correlator against a distribution given as a weight per grid cell,
    /// row-major in `(i1, i2)` exactly as [`OutcomeMap::a`]. Weights need not
    /// be normalised.
    pub fn correlator_cells(&self, rho: &[f64]) -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for c in 0..self.n * self.n {
            den += rho[c];
            num += rho[c] * (self.a[c] as f64) * (self.b[c] as f64);
        }
        num / den
    }

    /// Alice's marginal `P(A = +1)` against a per-cell distribution.
    pub fn marginal_a_cells(&self, rho: &[f64]) -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for c in 0..self.n * self.n {
            den += rho[c];
            if self.a[c] > 0 {
                num += rho[c];
            }
        }
        num / den
    }

    /// Bob's marginal `P(B = +1)` against a per-cell distribution.
    pub fn marginal_b_cells(&self, rho: &[f64]) -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for c in 0..self.n * self.n {
            den += rho[c];
            if self.b[c] > 0 {
                num += rho[c];
            }
        }
        num / den
    }

    /// Index of the cell reflected through the origin, `(-z1, -z2)`. The grid
    /// is symmetric about the origin by construction, so this is exact.
    #[inline]
    pub fn reflected(&self, c: usize) -> usize {
        let i1 = c / self.n;
        let i2 = c % self.n;
        (self.n - 1 - i1) * self.n + (self.n - 1 - i2)
    }
}

/// The per-cell CHSH integrand
///
/// ```text
///     w = A(a,b) B(a,b) + A(a,b') B(a,b') + A(a',b) B(a',b) - A(a',b') B(a',b')
/// ```
///
/// where `m[i][j]` is the outcome map for Alice's setting `i` and Bob's
/// setting `j`. Each product is plus or minus one, so `w` lies in
/// `{-4, -2, 0, 2, 4}`, and for any distribution `rho` the CHSH value is the
/// `rho`-average of `w`. Two consequences follow immediately: the supremum of
/// `S` over all distributions is `max w`, attained by concentrating `rho`
/// where `w` is largest; and because `A` and `B` are each odd under
/// `(z1,z2) -> (-z1,-z2)` for the singlet, every product `A*B` is even and so
/// is `w`, which means the parity constraint that pins the marginals at one
/// half costs nothing in attainable `S`.
pub fn w_field(m: &[[OutcomeMap; 2]; 2]) -> Vec<i8> {
    let n = m[0][0].n;
    let mut w = vec![0i8; n * n];
    for c in 0..n * n {
        let p = |i: usize, j: usize| (m[i][j].a[c] as i8) * (m[i][j].b[c] as i8);
        w[c] = p(0, 0) + p(0, 1) + p(1, 0) - p(1, 1);
    }
    w
}

/// The distribution of minimum Kullback-Leibler divergence from the Born
/// distribution subject to a prescribed CHSH value.
///
/// Minimising `KL(rho || p)` over normalised `rho` subject to
/// `sum rho w = S` has the exponential-family solution
/// `rho = p exp(lambda w) / Z`, with `lambda` the Lagrange multiplier
/// conjugate to `S`. Sweeping `lambda` therefore traces the whole optimal
/// frontier, and no search is needed. `p` is the Born weight per cell and
/// need not be normalised.
pub fn tilt(p: &[f64], w: &[i8], lambda: f64) -> Vec<f64> {
    p.iter()
        .zip(w.iter())
        .map(|(&pi, &wi)| pi * (lambda * wi as f64).exp())
        .collect()
}

/// Fine-grained `H = KL(rho || p)` in nats, both arguments normalised
/// internally. For an imposed initial ensemble this is the invariant label of
/// how far from equilibrium it is: fine-grained `H` is exactly conserved by
/// the guidance flow, unlike the coarse-grained `H` whose decay is what the
/// relaxation literature measures.
pub fn kl(rho: &[f64], p: &[f64]) -> f64 {
    let zr: f64 = rho.iter().sum();
    let zp: f64 = p.iter().sum();
    let mut acc = 0.0;
    for (&r, &q) in rho.iter().zip(p.iter()) {
        let rn = r / zr;
        let qn = q / zp;
        if rn > 0.0 && qn > 0.0 {
            acc += rn * (rn / qn).ln();
        }
    }
    acc
}
