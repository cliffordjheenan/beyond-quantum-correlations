//! The one-parameter family of setting arrangements, swept.
//!
//! The optimum of the cost lies in the family with three equal setting
//! differences `M` and a fourth equal to `3M`, realised at `a = 0`,
//! `a' = 2M`, `b = M`, `b' = -M`. Two functionals live on that family: the
//! equilibrium correlation `3 cos M - cos 3M`, maximal at `M = pi/4` with
//! value `2 sqrt 2`, and the cost `-ln[(cos M - cos 3M) / 2]`, minimal at
//! `cos M = 1 / sqrt 3`. This sweeps both so the figure carries measured
//! points rather than two.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** The correlation lies in `[0, 4]` and the cost is a relative
//! entropy in nats; the apparatus resolves the correlation to about 0.03, from
//! a worst correlator deviation of 0.007364 over four correlators, and the cost
//! to about 0.006 at this grid.
//!
//! **Exact values.** `|S_eq|(M) = 3 cos M - cos 3M` and
//! `cost(M) = -ln[(cos M - cos 3M) / 2]`, both by derivation.
//!
//! **Null reading.** Not applicable: the measurement is compared against a
//! derived curve, not against an effect-absent baseline.
//!
//! **Inference.** Agreement across the family establishes the closed form as a
//! function rather than at two points. Disagreement growing with `M` would
//! indicate the branch separation `k tau` becoming inadequate as the fourth
//! difference approaches `pi`.
//!
//! Falsifier: any point deviating from its derived value by more than 0.03 in
//! the correlation or 0.03 nats in the cost.
//!
//! `3M` must not exceed `pi`, so `M` runs to `pi/3 = 1.047`.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const N: usize = 400;

fn build(a: f64, b: f64) -> OutcomeMap {
    let st = State {
        sigma: SIGMA,
        k: 10.0,
        c: amplitudes(Settings { a, b }),
        drive: Drive::Impulse,
    };
    OutcomeMap::build_equivariant(st, HALF, N, 2.0, 1e-10, 1e-12)
}

#[test]
fn sweep_the_family() {
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (N as f64);
    let mut p = vec![0.0; N * N];
    for i1 in 0..N {
        let z1 = coord(i1);
        for i2 in 0..N {
            p[i1 * N + i2] = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
        }
    }
    let pz: f64 = p.iter().sum();

    println!(
        "{:>8} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
        "M", "q", "q_exact", "cost", "cost_exact", "|S_eq|", "S_exact"
    );
    let mut worst_s = 0.0_f64;
    let mut worst_c = 0.0_f64;
    let mut rows = Vec::new();
    for step in 0..=9 {
        let m = 0.35 + step as f64 * (1.04 - 0.35) / 9.0;
        let maps = [
            [build(0.0, m), build(0.0, -m)],
            [build(2.0 * m, m), build(2.0 * m, -m)],
        ];
        let mut q = 0.0;
        let mut seq = 0.0;
        for c in 0..N * N {
            let pr = |i: usize, j: usize| (maps[i][j].a[c] * maps[i][j].b[c]) as i32;
            let w = pr(0, 0) + pr(0, 1) + pr(1, 0) - pr(1, 1);
            seq += p[c] * w as f64;
            if w == -4 {
                q += p[c];
            }
        }
        q /= pz;
        seq /= pz;
        let q_exact = (m.cos() - (3.0 * m).cos()) / 2.0;
        let s_exact = 3.0 * m.cos() - (3.0 * m).cos();
        let cost = -q.ln();
        let cost_exact = -q_exact.ln();
        println!(
            "{m:>8.4} {q:>10.6} {q_exact:>10.6} {cost:>10.6} {cost_exact:>10.6} {:>10.6} {s_exact:>10.6}",
            seq.abs()
        );
        worst_s = worst_s.max((seq.abs() - s_exact).abs());
        worst_c = worst_c.max((cost - cost_exact).abs());
        rows.push((m, q, cost, seq.abs()));
    }
    println!("\nworst correlation deviation: {worst_s:.6}   (falsifier > 0.03)");
    println!("worst cost deviation:        {worst_c:.6} nats   (falsifier > 0.03)");
    println!("\nfor the figure, measured points as (M, q, cost, |S_eq|):");
    for (m, q, c, s) in &rows {
        println!("  {m:.6} {q:.6} {c:.6} {s:.6}");
    }
    assert!(worst_s <= 0.03, "correlation deviates by {worst_s:.6}");
    assert!(worst_c <= 0.03, "cost deviates by {worst_c:.6} nats");
}
