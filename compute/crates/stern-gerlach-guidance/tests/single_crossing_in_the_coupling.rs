//! Nesting of the outcome level sets, derived: the outcome product is nondecreasing in `c = -cos theta` at every
//! initial configuration (single crossing), by the Kamke-Müller comparison theorem. Then checked with new code.
//!
//! Claims: `claims.md` C2 (nesting) and C24 (single crossing). In `papers/guidance-order-structure` single crossing
//! is **measured** (paragraph "Single crossing measured on every configuration": `1.58e-3` Born measure carrying two
//! thresholds at `400^2`, shrinking with the grid), and nesting is said to "follow". This file derives it.
//!
//! # Derivation
//!
//! Model and notation: `src/lib.rs`. The guidance velocity is `v_j = k (1 - a t) <s_j> + a z_j`, with `<.>` the
//! average under the two-spin Ising weights `pi(s1, s2) ∝ exp(J s1 s2 + h_1 s1 + h_2 s2)`, coupling
//! `J = artanh(c)`, `c = -cos theta`, fields `h_j = kappa z_j`, `kappa(t) = k t / D(t) >= 0`.
//!
//! **Step 1, rotate to the diagonals.** Put `X = z_1 + z_2`, `Y = z_1 - z_2`. For two Ising spins,
//!
//! ```text
//!     Z               = e^J cosh(h_1 + h_2) + e^{-J} cosh(h_1 - h_2),
//!     <s_1> + <s_2>   = 2 e^J  sinh(h_1 + h_2) / Z,
//!     <s_1> - <s_2>   = 2 e^{-J} sinh(h_1 - h_2) / Z,
//! ```
//!
//! (sum the four weights with `s1 + s2 = +/-2, 0` and `s1 - s2 = 0, +/-2`). With `h_1 +/- h_2 = kappa X, kappa Y`
//! and `b(t) = k (1 - a t) > 0` (since `1 - a t = 4 sigma^4 / (4 sigma^4 + t^2)`):
//!
//! ```text
//!     X' = a X + 2 b e^J  sinh(kappa X) / Z,
//!     Y' = a Y + 2 b e^{-J} sinh(kappa Y) / Z,      Z = e^J cosh(kappa X) + e^{-J} cosh(kappa Y).
//! ```
//!
//! Each right-hand side carries the sign of its own variable, so **`sign X` and `sign Y` are constant along every
//! trajectory**: the diagonals `z_1 = +/- z_2` are invariant lines. The outcome product is
//! `p = sign(z_1(T) z_2(T)) = sign(X_T^2 - Y_T^2) = sign(x_T - y_T)` with `x = |X|`, `y = |Y|`.
//!
//! **Step 2, the system for `(x, y)`.** On `x, y > 0` (an open convex set, invariant because `x' > 0`, `y' > 0`):
//!
//! ```text
//!     x' = f_1 = a x + 2 b sinh(kappa x) / (cosh(kappa x) + e^{-2J} cosh(kappa y)),
//!     y' = f_2 = a y + 2 b sinh(kappa y) / (e^{2J} cosh(kappa x) + cosh(kappa y)).
//! ```
//!
//! Signs of the partial derivatives, for `t > 0` (at `t = 0`, `kappa = 0` and both coupling terms vanish):
//! `df_1/dy <= 0` and `df_2/dx <= 0` (a positive numerator over a denominator increasing in the other variable);
//! `df_1/dJ >= 0` and `df_2/dJ <= 0`.
//!
//! **Step 3, comparison.** Take the state `u = (x, -y, J)` with `J' = 0`. Its vector field
//! `(f_1, -f_2, 0)` has every off-diagonal partial derivative non-negative: `d f_1 / d(-y) >= 0`,
//! `d(-f_2)/dx >= 0`, `d f_1/dJ >= 0`, `d(-f_2)/dJ >= 0`, and the row of `J' = 0` is zero. That is the
//! Kamke-Müller condition (3.3) of Hirsch and Smith, *Monotone Dynamical Systems* (Handbook of Differential
//! Equations: ODEs, vol. 2, 2005), Section 3.1, p. 49 of the preprint; the Jacobian is continuous and
//! the domain convex, so the condition holds, and their Theorem 3.2 (p. 47) makes the flow order-preserving for the
//! orthant order of `R^3`. Two initial states differing only in `J`, `J_1 <= J_2`, are ordered, hence for all `t`:
//!
//! ```text
//!     x(t; J_1) <= x(t; J_2)    and    y(t; J_1) >= y(t; J_2),
//! ```
//!
//! so `Delta(c) = x_T - y_T` is **nondecreasing in `J`**, hence in `c = tanh J`, hence in `|theta|` on `[0, pi]`.
//! Therefore `p_c(z) = sign Delta(c)` is `-1` then `+1` as `c` increases, with at most one switch, at every
//! configuration with `X_0 Y_0 != 0`: single crossing, and with it the nesting of `{p_theta = +1}` in `|theta|`
//! (the equivalence is `guidance-order-structure` Eq. (8)). The endpoints `c = +/-1` (`J` infinite) follow by
//! continuity of the solution in the weights. The two diagonals carry Born measure zero.
//!
//! What the derivation uses: the singlet (amplitudes `(1 + c s1 s2)/4`), free Gaussian branches with a common
//! spreading law, the impulse magnet, and `hbar = m = 1`. Nothing about grid, integrator or `k`, `sigma`, `T`.
//!
//! # What this test checks, and its falsifiers
//!
//! (A) The two forms of the velocity agree (`Model::velocity` from the four-branch average, `Model::velocity_ising`
//! from the Ising form): checks step 1's starting point.
//! (B) `sign X`, `sign Y` never change along any integrated trajectory: checks step 1's conclusion.
//! (C) Across a 49-angle ladder `theta_m = m pi / 48`, no configuration has a **resolved** decrease of `Delta` or a
//! resolved second crossing: checks steps 2-3 end to end.
//! (N) Null: the same census with the coupling made non-monotone, weights `(1 + c_eff s1 s2)/4` with
//! `c_eff = 0.95 sin(3 pi c / 2)`, which breaks `df/dJ`'s fixed sign. It must fire.
//!
//! "Resolved": each trajectory is integrated by RK4 with `S = 2000` and `2S = 4000` steps (`h = 1e-3`, `5e-4`);
//! `e = |Delta_S - Delta_2S|` bounds the error of `Delta_2S` (RK4's error ratio under halving is 16, so the true error
//! of `Delta_2S` is near `e / 15`). A decrease between neighbouring ladder points is resolved when it exceeds the sum
//! of their `e`; a sign is resolved when `|Delta| > e`.
//!
//! ```text
//! PRE-RUN BLOCK (A)
//!   quantity:      r_A = max over samples |v_four_branch - v_ising| / (k + |a z|)
//!   noise(params): eps * E_max * few, E_max = largest exponent magnitude in either softmax,
//!                  <= (|z| + k t)^2 / (2 D) + |J| + kappa |z| ~ 1e3 for |z| <= 25, k = 10, t <= 2,
//!                  |J| <= artanh(1 - 1e-6) ~ 7.6; eps = 2.2e-16 -> about 1e-12
//!   inputs:        sigma = 1, k = 10 (exact); theta, t, z drawn by a fixed linear congruential sequence
//!   independence:  derivation: Gaussian-centred four-branch average against exponential-tilt Ising average
//!   external:      none
//!   null:          r_A with the sign of J reversed is O(1); with the right sign, 0 up to roundoff
//!   null power:    O(1) against ~1e-12
//!   inference:     r_A > 1e-9 means the Ising reduction is wrong, and the derivation's step 1 with it
//!
//! PRE-RUN BLOCK (B)
//!   quantity:      n_B = number of (trajectory, step) pairs at which sign X or sign Y differs from its initial
//!                  value, over trajectories with |X_0|, |Y_0| >= 1e-6
//!   noise(params): a sign can flip numerically only if |X| reaches roundoff, |X| >= |X_0| e^{int a} >> eps
//!   inputs:        the census grid below
//!   independence:  implementation: the integrator works in (z_1, z_2) with the four-branch form, not in (X, Y)
//!   external:      none
//!   null:          not applicable (exact structural statement); C's null covers the code path
//!   null power:    --
//!   inference:     n_B > 0 means the diagonals are not invariant and step 1 is wrong
//!
//! PRE-RUN BLOCK (C)
//!   quantity:      n_dec = Born measure of configurations with a resolved decrease of Delta along the ladder;
//!                  n_two = Born measure of configurations with two or more resolved sign changes of p
//!   noise(params): per point e = |Delta_S - Delta_2S| = O(h^4), measured per trajectory, not assumed
//!   inputs:        sigma = 1, k = 10, T = 2 (the earlier papers' values), grid
//!                  N = 80 cell centres on [-4, 4]^2 (Born mass outside about 6e-4), ladder 49 angles; Born weight
//!                  exp(-(z_1^2 + z_2^2)/2) normalised over the grid
//!   independence:  implementation: new velocity, new integrator, new outcome rule (sign of Delta) against
//!                  the earlier DP5(4) and outcome map (`bohm-chsh`); and derivation: comparison theorem against measurement
//!   external:      the earlier papers' 1.58e-3 (two thresholds, 400^2) is compared, not used as a criterion
//!   null:          derivation says n_dec = n_two = 0 exactly; criterion one-sided: any resolved count fires
//!   null power:    the null field (N) must give n_two well above 1e-2 of Born measure; if it does not, the census
//!                  cannot see double crossings and (C) is void
//!   inference:     n_dec > 0 or n_two > 0 at a resolved configuration refutes the derivation (steps 2-3)
//! ```
//!
//! # Post-run reading, 2026-11-27 (`runs/2026-11-27.log`, the run of this file; full state in
//! `data/derived/single-crossing-in-the-coupling-2026-11-27.csv`)
//!
//! (A) `8.5e-13` against the null's `1.97`. (B) zero flips. (C) live: resolved decrease `0`, two or more resolved
//! crossings `0`, at most one crossing anywhere; null: decrease at Born measure `1.000`, two or more crossings at
//! `0.906`, up to three. All criteria `pass`; the null fired.
//!
//! One defect of the census as written, found reading the CSV after the run: the grid is symmetric, so 160 of its
//! 6400 cells lie exactly on a diagonal (`X_0 = 0` or `Y_0 = 0` to roundoff, Born weight `0.0144` of the grid), which
//! the derivation excludes. There a roundoff-sized `X_0` is amplified and the step-halving error reaches `e = 23.8`,
//! so the "resolved" tolerance at those cells was meaningless. Read from the CSV with them excluded: over the 6240
//! off-diagonal cells and 49 angles, max `e = 2.9e-7`, min `|Delta| = 25.8`, so every one of the 305,760 points is
//! resolved by a factor above `10^7`, and the census still gives zero decreases and at most one crossing. `|Delta|`
//! never approaches zero at a ladder point: at `T = 2` each crossing is a jump of `Delta` between `-30` and `+30`
//! inside one ladder interval, the threshold `c*(z)` lying between two angles. The criterion did not fire on the
//! diagonal cells either; the reading above is the one this file supports.

use std::io::Write as _;
use stern_gerlach_guidance::*;

const SIGMA: f64 = 1.0;
const K: f64 = 10.0;
const T_END: f64 = 2.0;
const HALF: f64 = 4.0;
const N_GRID: usize = 80;
const LADDER: usize = 48;
const STEPS: usize = 2000;

/// `Delta = |X_T| - |Y_T|` for one configuration, at `steps`, plus the count of diagonal sign changes seen.
fn delta(model: &Model, z0: [f64; 2], weight: &(dyn Fn(f64, f64) -> f64 + Sync), steps: usize) -> (f64, usize) {
    let sx = (z0[0] + z0[1]).signum();
    let sy = (z0[0] - z0[1]).signum();
    let check = (z0[0] + z0[1]).abs() >= 1e-6 && (z0[0] - z0[1]).abs() >= 1e-6;
    let mut flips = 0usize;
    let zt = integrate_rk4(
        |z, t| model.velocity_with_weights(z, t, weight),
        z0,
        T_END,
        steps,
        |_, z| {
            if check && ((z[0] + z[1]).signum() != sx || (z[0] - z[1]).signum() != sy) {
                flips += 1;
            }
        },
    );
    ((zt[0] + zt[1]).abs() - (zt[0] - zt[1]).abs(), flips)
}

struct Census {
    n_dec: f64,
    n_two: f64,
    n_unresolved_two: f64,
    flips: usize,
    max_e: f64,
    max_rel_e: f64,
    max_crossings: usize,
}

/// `coupling(c)` maps the ladder's `c = -cos theta` to the `c` used in the weights `(1 + c s1 s2)/4`.
fn census(model: &Model, coupling: &(dyn Fn(f64) -> f64 + Sync), tag: &str, out: &mut std::fs::File) -> Census {
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / N_GRID as f64;
    let cs: Vec<f64> = (0..=LADDER)
        .map(|m| -(m as f64 * std::f64::consts::PI / LADDER as f64).cos())
        .collect();
    let rows: Vec<Vec<(f64, Vec<f64>, Vec<f64>, usize)>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..N_GRID)
            .collect::<Vec<_>>()
            .chunks(N_GRID / 10)
            .map(|chunk| {
                let chunk = chunk.to_vec();
                let cs = &cs;
                scope.spawn(move || {
                    let mut res = Vec::new();
                    for i in chunk {
                        for j in 0..N_GRID {
                            let z0 = [coord(i), coord(j)];
                            let born = (-(z0[0] * z0[0] + z0[1] * z0[1]) / (2.0 * SIGMA * SIGMA)).exp();
                            let mut d = Vec::with_capacity(cs.len());
                            let mut e = Vec::with_capacity(cs.len());
                            let mut fl = 0;
                            for &c in cs {
                                let ce = coupling(c);
                                let w = move |s1: f64, s2: f64| (1.0 + ce * s1 * s2) / 4.0;
                                let (d1, f1) = delta(model, z0, &w, STEPS);
                                let (d2, f2) = delta(model, z0, &w, 2 * STEPS);
                                d.push(d2);
                                e.push((d1 - d2).abs());
                                fl += f1 + f2;
                            }
                            res.push((born, d, e, fl));
                        }
                    }
                    res
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let all: Vec<_> = rows.into_iter().flatten().collect();
    let zb: f64 = all.iter().map(|r| r.0).sum();
    let mut c = Census { n_dec: 0.0, n_two: 0.0, n_unresolved_two: 0.0, flips: 0, max_e: 0.0, max_rel_e: 0.0, max_crossings: 0 };
    for (idx, (born, d, e, fl)) in all.iter().enumerate() {
        let w = born / zb;
        c.flips += fl;
        for m in 0..d.len() {
            c.max_e = c.max_e.max(e[m]);
            if d[m].abs() > 1e-3 {
                c.max_rel_e = c.max_rel_e.max(e[m] / d[m].abs());
            }
        }
        let dec = (0..d.len() - 1).any(|m| d[m + 1] < d[m] - (e[m] + e[m + 1]));
        if dec {
            c.n_dec += w;
        }
        // Sign changes among resolved ladder points only, and among all points.
        let resolved: Vec<f64> = (0..d.len()).filter(|&m| d[m].abs() > e[m]).map(|m| d[m].signum()).collect();
        let changes = |s: &[f64]| s.windows(2).filter(|p| p[0] != p[1]).count();
        let raw: Vec<f64> = d.iter().map(|x| x.signum()).collect();
        let n_res = changes(&resolved);
        let n_raw = changes(&raw);
        c.max_crossings = c.max_crossings.max(n_res);
        if n_res >= 2 {
            c.n_two += w;
        }
        if n_raw >= 2 && n_res < 2 {
            c.n_unresolved_two += w;
        }
        let (i, j) = (idx / N_GRID, idx % N_GRID);
        write!(out, "{tag},{:.6},{:.6}", coord(i), coord(j)).unwrap();
        for m in 0..d.len() {
            write!(out, ",{:.10e},{:.3e}", d[m], e[m]).unwrap();
        }
        writeln!(out).unwrap();
    }
    c
}

#[test]
fn single_crossing_in_the_coupling() {
    let model = Model { sigma: SIGMA, k: K };

    // (A) the two forms of the velocity, and the null with J's sign reversed.
    let mut seed: u64 = 0x2026_1127;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let (mut r_a, mut r_null) = (0.0f64, 0.0f64);
    for _ in 0..20000 {
        let theta = 1e-3 + (std::f64::consts::PI - 2e-3) * rnd();
        let t = 1e-3 + (T_END - 1e-3) * rnd();
        let z = [50.0 * rnd() - 25.0, 50.0 * rnd() - 25.0];
        let j = (-theta.cos()).atanh();
        let v4 = model.velocity(z, t, theta);
        let vi = model.velocity_ising(z, t, j);
        let vn = model.velocity_ising(z, t, -j);
        let scale = K + (model.spreading_rate(t) * z[0].abs()).max(model.spreading_rate(t) * z[1].abs());
        for q in 0..2 {
            r_a = r_a.max((v4[q] - vi[q]).abs() / scale);
            r_null = r_null.max((v4[q] - vn[q]).abs() / scale);
        }
    }
    println!("(A) max |v_four_branch - v_ising| / (k + |a z|) = {r_a:.3e};  null (J sign reversed) = {r_null:.3e}");

    // (C) and (B): census, live and null.
    std::fs::create_dir_all("../../../data/derived").unwrap();
    let mut out = std::fs::File::create("../../../data/derived/single-crossing-in-the-coupling-2026-11-27.csv").unwrap();
    writeln!(out, "# run,z1,z2, then for m = 0..48 (theta_m = m pi/48): Delta_m = |X_T|-|Y_T| at 4000 RK4 steps, e_m = |Delta(2000) - Delta(4000)|").unwrap();
    writeln!(out, "# sigma = {SIGMA}, k = {K}, T = {T_END}, grid {N_GRID}^2 on [-{HALF},{HALF}]^2").unwrap();
    let live = census(&model, &|c| c, "live", &mut out);
    let null = census(&model, &|c| 0.95 * (1.5 * std::f64::consts::PI * c).sin(), "null", &mut out);
    for (name, c) in [("live", &live), ("null", &null)] {
        println!(
            "({name}) Born measure: resolved decrease of Delta {:.3e}; >= 2 resolved crossings {:.3e}; \
             >= 2 crossings only when unresolved points count {:.3e}; max resolved crossings {}; \
             diagonal sign flips {}; max e {:.3e}; max e/|Delta| (|Delta| > 1e-3) {:.3e}",
            c.n_dec, c.n_two, c.n_unresolved_two, c.max_crossings, c.flips, c.max_e, c.max_rel_e
        );
    }

    assert!(r_null > 1e-2, "(A) null: reversing J should break agreement, got {r_null:.3e}: check is blind");
    assert!(r_a < 1e-9, "(A) four-branch and Ising velocities disagree: {r_a:.3e}");
    assert_eq!(live.flips, 0, "(B) a diagonal sign changed along a trajectory");
    assert!(null.n_two > 1e-2, "(N) null gives only {:.3e} double crossings: census blind, (C) void", null.n_two);
    assert_eq!(live.n_dec, 0.0, "(C) resolved decrease of Delta in c");
    assert_eq!(live.n_two, 0.0, "(C) resolved second crossing");
}
