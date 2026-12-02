//! Referee check, item A18 of `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, on claim C9
//! (`claims.md`): `papers/pr-box-cost` says that replacing the impulse magnet with a finite-duration linear potential,
//! at three durations, "leaves the outcome map identical cell for cell". `tests/finite_magnet.rs` checks the
//! equilibrium CHSH value, that `w = -4` is still reached, and the cost; it does not compare the maps. This test does.
//!
//! The maps are those of `tests/finite_magnet.rs`: the singlet at CHSH's settings `a in {0, pi/2}`,
//! `b in {pi/4, -pi/4}`, `sigma = 1`, impulse `k = 10`, against a constant force `F = 10 / t_sg` acting for
//! `t_sg in {0.2, 1, 2}` (so every branch ends with the same momentum `F t_sg = 10`), read out at `t_end = 2`, on the
//! `400^2` grid over `[-5, 5]^2` built by `OutcomeMap::build_equivariant` (Dormand-Prince, rtol `1e-10`, atol `1e-12`).
//!
//! No derivation predicts identity: both maps assign each outcome region the same Born measure (equivariance), but
//! nothing derived here fixes the region boundaries independently of the drive. So the claim is measured.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      n_diff = number of grid cells, over the four setting pairs and both wings, whose outcome under the
//!                  finite magnet differs from the impulse model's; for each such cell, the distance of the two
//!                  trajectories' final coordinates from the read-out boundary 0
//!   noise(params): a cell can flip only if its trajectory ends within the integrator's error of 0: ~ rtol * |z| ~ 1e-9
//!   inputs:        as tests/finite_magnet.rs; grid 400^2 (the grid C9 was stated on)
//!   independence:  none (same crate, same integrator); this checks the claim's wording against its own model
//!   external:      none
//!   null:          the impulse map against itself rebuilt: n_diff = 0 exactly (determinism)
//!   null power:    --
//!   inference:     C9 as worded is refuted if a differing cell has both final coordinates farther than 1e-6 from 0
//!                  (a real difference, not a tie at the integrator's tolerance). Then C9 is restated as what is
//!                  measured: the number of differing cells and their Born measure.
//! ```
//!
//! # Outcome (`runs/2026-12-02-finite-magnet-outcome-map-cell-for-cell-full.log`, 14 s): `pass`
//!
//! The null reads 0. At `t_sg = 0.2`, `1` and `2`, 0 of the 4 x 160,000 cells differ on either wing, with no ties:
//! C9 holds as worded on the `400^2` grid.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const T_END: f64 = 2.0;
const HALF: f64 = 5.0;

fn maps(drive: Drive, k: f64, n: usize) -> Vec<OutcomeMap> {
    let a = [0.0, std::f64::consts::FRAC_PI_2];
    let b = [std::f64::consts::FRAC_PI_4, -std::f64::consts::FRAC_PI_4];
    std::thread::scope(|s| {
        let hs: Vec<_> = [(0, 0), (0, 1), (1, 0), (1, 1)]
            .into_iter()
            .map(|(i, j)| {
                s.spawn(move || {
                    let st = State { sigma: SIGMA, k, c: amplitudes(Settings { a: a[i], b: b[j] }), drive };
                    OutcomeMap::build_equivariant(st, HALF, n, T_END, 1e-10, 1e-12)
                })
            })
            .collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    })
}

#[test]
fn finite_magnet_outcome_map_cell_for_cell() {
    let start = std::time::Instant::now();
    let n: usize = std::env::var("BQC_FINITE_MAGNET_N").ok().and_then(|s| s.parse().ok()).unwrap_or(400);
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);
    let born = |c: usize| {
        let (z1, z2) = (coord(c / n), coord(c % n));
        (-(z1 * z1 + z2 * z2) / (2.0 * SIGMA * SIGMA)).exp()
    };
    let total: f64 = (0..n * n).map(born).sum();

    let imp = maps(Drive::Impulse, 10.0, n);
    let imp2 = maps(Drive::Impulse, 10.0, n);
    let null: usize = imp.iter().zip(&imp2).map(|(x, y)| (0..n * n).filter(|&c| x.a[c] != y.a[c] || x.b[c] != y.b[c]).count()).sum();
    println!("grid {n}^2; null (impulse rebuilt): {null} differing cells (exact 0)  [{:.0} s]", start.elapsed().as_secs_f64());

    let mut real = 0usize;
    for t_sg in [0.2_f64, 1.0, 2.0] {
        let fin = maps(Drive::ConstantForce { t_sg }, 10.0 / t_sg, n);
        let (mut cells, mut ties, mut measure) = (0usize, 0usize, 0.0f64);
        for (pair, (x, y)) in imp.iter().zip(&fin).enumerate() {
            for c in 0..n * n {
                let (da, db) = (x.a[c] != y.a[c], x.b[c] != y.b[c]);
                if !(da || db) {
                    continue;
                }
                cells += 1;
                measure += born(c) / total;
                let (z1, z2) = (coord(c / n), coord(c % n));
                let fx = x.state.integrate_to(z1, z2, T_END, 1e-10, 1e-12);
                let fy = y.state.integrate_to(z1, z2, T_END, 1e-10, 1e-12);
                let dist = |f: (f64, f64)| if da { f.0.abs() } else { f.1.abs() };
                let clear = dist(fx).min(dist(fy));
                if clear > 1e-6 {
                    real += 1;
                    if real <= 20 {
                        println!("  t_sg = {t_sg}, pair {pair}, z = ({z1:+.4}, {z2:+.4}): impulse ends ({:+.4e}, {:+.4e}), finite ({:+.4e}, {:+.4e})", fx.0, fx.1, fy.0, fy.1);
                    }
                } else {
                    ties += 1;
                }
            }
        }
        println!(
            "t_sg = {t_sg}: {cells} cells differ ({ties} ties within 1e-6 of the boundary), Born measure {measure:.3e}  [{:.0} s]",
            start.elapsed().as_secs_f64()
        );
    }
    assert_eq!(null, 0, "the impulse map is not reproducible");
    assert_eq!(real, 0, "C9 as worded: the finite magnet changes the outcome of {real} cells away from the boundary");
}
