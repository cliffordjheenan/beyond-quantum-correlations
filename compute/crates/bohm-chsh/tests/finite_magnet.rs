//! Whether the results depend on the impulse idealisation of the
//! Stern-Gerlach interaction.
//!
//! Everything reported so far gives each branch its momentum instantaneously
//! at `t = 0`. A real magnet acts for a finite time.
//! [`bohm_chsh::Drive::ConstantForce`] replaces the kick with a linear
//! potential `-s F z` acting for `t_sg`, after which the branch is free; a
//! Gaussian under a linear potential evolves exactly as a freely spreading
//! packet in an accelerated frame, so the model stays analytic and only the
//! branch centre and mean momentum change.
//!
//! Three claims, declared before the run.
//!
//! 1. **Equilibrium is unaffected.** Equivariance is a property of the
//!    guidance equation, not of the Hamiltonian, so any correct measurement
//!    model must reproduce the quantum prediction under the Born
//!    distribution. Falsifier: `|S|` at the optimal settings differing from
//!    `2 sqrt 2 = 2.828427` by more than 0.04, the threshold used in
//!    `tests/equilibrium.rs`. A failure here is a bug in the finite-duration
//!    evolution, not a physical result.
//!
//! 2. **The algebraic maximum is not an artefact of the idealisation.** The
//!    per-cell integrand should still reach `-4`. Falsifier: `min w > -4` for
//!    the finite-duration magnet at settings where the impulse model reaches
//!    `-4`, which would mean `|S| = 4` is a property of the shortcut rather
//!    than of the model.
//!
//! 3. **The cost is of the same order.** No sharp falsifier is attached; the
//!    quantity reported is `-ln q` against the impulse value of 0.351530 nats
//!    at 400 points per axis.
//!
//! The force is chosen so the branch acquires the same final momentum as the
//! impulse model, `F t_sg = k = 10`, and three durations are run: `t_sg` equal
//! to one tenth, one half and the whole of the integration time `t_end = 2`.
//! The last is a magnet that never switches off, the furthest from an impulse
//! this model can go. Other parameters as elsewhere.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const T_END: f64 = 2.0;
const HALF: f64 = 5.0;
const N: usize = 400;

fn suite(drive: Drive, k: f64) -> (f64, i8, f64) {
    let a = [0.0, std::f64::consts::FRAC_PI_2];
    let b = [std::f64::consts::FRAC_PI_4, -std::f64::consts::FRAC_PI_4];
    let mk = |aa: f64, bb: f64| {
        let st = State {
            sigma: SIGMA,
            k,
            c: amplitudes(Settings { a: aa, b: bb }),
            drive,
        };
        OutcomeMap::build_equivariant(st, HALF, N, T_END, 1e-10, 1e-12)
    };
    let m = [
        [mk(a[0], b[0]), mk(a[0], b[1])],
        [mk(a[1], b[0]), mk(a[1], b[1])],
    ];
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (N as f64);
    let mut p = vec![0.0; N * N];
    for i1 in 0..N {
        let z1 = coord(i1);
        for i2 in 0..N {
            p[i1 * N + i2] = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
        }
    }
    let pz: f64 = p.iter().sum();
    let w = w_field(&m);
    let e = |i: usize, j: usize| m[i][j].correlator_cells(&p);
    let s_eq = chsh(e(0, 0), e(0, 1), e(1, 0), e(1, 1));
    let wmin = *w.iter().min().unwrap();
    let q: f64 = (0..N * N)
        .filter(|&c| w[c] == wmin)
        .map(|c| p[c])
        .sum::<f64>()
        / pz;
    (s_eq, wmin, -q.ln())
}

#[test]
fn results_survive_a_finite_duration_magnet() {
    let tsirelson = 2.0 * std::f64::consts::SQRT_2;
    println!(
        "{:<34} {:>11} {:>7} {:>14}",
        "drive", "|S| in eq.", "min w", "-ln q (nats)"
    );
    let (s0, w0, h0) = suite(Drive::Impulse, 10.0);
    println!(
        "{:<34} {:>11.6} {:>7} {:>14.6}",
        "impulse, k = 10",
        s0.abs(),
        w0,
        h0
    );
    let mut fails: Vec<String> = Vec::new();
    for t_sg in [0.2_f64, 1.0, 2.0] {
        let f = 10.0 / t_sg;
        let (s, wmin, h) = suite(Drive::ConstantForce { t_sg }, f);
        println!(
            "{:<34} {:>11.6} {:>7} {:>14.6}",
            format!("force F = {f:.1} for t_sg = {t_sg}"),
            s.abs(),
            wmin,
            h
        );
        if (s.abs() - tsirelson).abs() > 0.04 {
            fails.push(format!(
                "t_sg = {t_sg}: equilibrium |S| = {:.6}, off 2 sqrt 2 by {:.6}",
                s.abs(),
                (s.abs() - tsirelson).abs()
            ));
        }
        if wmin > -4 {
            fails.push(format!(
                "t_sg = {t_sg}: min w = {wmin}, algebraic maximum not reached"
            ));
        }
    }
    println!("\n2 sqrt 2 = {tsirelson:.6}");
    assert!(fails.is_empty(), "{}", fails.join("; "));
}
