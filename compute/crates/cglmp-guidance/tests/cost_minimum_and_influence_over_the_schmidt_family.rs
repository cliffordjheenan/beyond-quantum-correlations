//! Referee check, item A20 of `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, on claims C16 and C17
//! (`claims.md`), recomputed in this crate, which shares no code with `bohm-cglmp` (where
//! `papers/cost-across-dimension` computed them on a grid, `bohm-cglmp/tests/figure_data.rs`).
//!
//! The family is the symmetric Schmidt state `lambda proportional to (1, gamma, 1)` at `d = 3` and `(1, gamma, gamma, 1)`
//! at `d = 4`, with CGLMP's phases, Fourier measurements and settings at every `gamma`
//! (`tests/no_signalling_cost_away_from_maximal_entanglement.rs`, "The state"). The cost of `I_3 = 4` is
//! `-ln q + T2` (`papers/cost-across-dimension` Eq. 1; C11), with `T2` the cost of restoring no-signalling on the
//! extremal class (`no_signalling_projection`).
//!
//! - **C16 at d = 3**: the cost's minimum over the family is displaced from maximal entanglement, near
//!   `gamma = 0.89`. Prediction: `cost(1) - cost(0.89) > 0`. The d = 4 part of C16 (the displacement smaller by a
//!   factor 4.05) is not checked here: at a quarter of the displacement the depth of the minimum is about a sixteenth
//!   of d = 3's, below what Born sampling resolves at this size.
//! - **C17**: the influence `<|dv_1/dz_2|>`, Born-weighted at `t = 0.02` and setting pair `(1, 1)`, is strictly
//!   monotone in `gamma` at both `d = 3` and `d = 4` over the paper's `gamma` values. Computed here by quadrature of a
//!   central difference of `Apparatus::velocity`, with no sampling.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (C16) Delta = cost(1.00) - cost(0.89) at d = 3, on one sample (paired); also cost(0.79) - cost(0.89)
//!                  and cost(1.15) - cost(1.00)
//!                  (C17) successive differences of the influence I(gamma) over the paper's gamma values
//!   noise(params): (C16) SE of Delta from 8 blocks of M/8: sd(block Delta)/sqrt 8; T2 carries a plug-in bias of
//!                  order 4(d-1)/(2 q M) that is common to both gamma and cancels to first order in Delta.
//!                  (C17) quadrature: |I_60 - I_120| (60^2 against 120^2 points), measured at each gamma
//!   inputs:        sigma = 1, K = 10, t_end = 2, RK4 2000 steps; M = 120000 at d = 3, seed 0x5EED_A20A;
//!                  gamma in {0.79, 0.89, 1.00, 1.15} (d = 3, cost); the paper's grids for the influence:
//!                  d = 3 {0.60, 0.70, 0.79, 0.87, 0.91, 1.00, 1.15}, d = 4 {0.65, 0.77, 0.83, 0.87, 0.91, 1.00, 1.06}
//!   independence:  implementation and estimator (Born sampling here; grid quadrature in bohm-cglmp)
//!   external:      none
//!   null:          (C16) Delta = 0 if the minimum sits at maximal entanglement; one-sided: C16 needs Delta > 0
//!   null power:    the paper's grid value of the depth is ~0.008 nats; the timing run supplies the SE
//!   inference:     (C16) Delta > 4 SE: the displacement at d = 3 is confirmed by an independent implementation.
//!                  Delta < 4 SE: not confirmed at this precision; C16 then rests on the grid computation alone.
//!                  (C17) a successive difference of the other sign, or smaller than the quadrature difference:
//!                  strict monotonicity is not established on this grid, and C17's argument loses its premise.
//! Measured and printed against the declared criteria; asserts only that every block found extremal configurations.
//! ```
//!
//! # Outcome (`runs/2026-12-02-cost-minimum-and-influence-over-the-schmidt-family-full.log`, M = 120000, 386 s)
//!
//! - (C16, d = 3) `pass`: cost `0.4661, 0.4222, 0.4302, 0.4566` nats at `gamma = 0.79, 0.89, 1.00, 1.15`;
//!   `cost(1.00) - cost(0.89) = +0.0080 +/- 0.0005` (17 SE), and both outer points lie higher (51 and 53 SE). The
//!   displacement of the minimum from maximal entanglement is confirmed by an independent implementation. The
//!   d = 4 factor 4.05 is not checked.
//! - (C17) `pass`: the influence is strictly increasing in `gamma` at both `d = 3` (`0.8256` to `0.9494`) and
//!   `d = 4` (`1.5541` to `1.7667`); the smallest step, `7.6e-3`, is three thousand times the quadrature difference.

use cglmp_guidance::*;

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
}

fn schmidt_joint(lambda: &[f64], a: usize, b: usize) -> Vec<f64> {
    let d = lambda.len();
    let df = d as f64;
    let n: f64 = lambda.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut p = vec![0.0; d * d];
    for k in 0..d {
        for l in 0..d {
            let (mut re, mut im) = (0.0, 0.0);
            for (j, lj) in lambda.iter().enumerate() {
                let ph = 2.0 * std::f64::consts::PI * j as f64 * (k as f64 - l as f64 + ALPHA[a] + BETA[b]) / df;
                re += lj / n * ph.cos();
                im += lj / n * ph.sin();
            }
            p[k * d + l] = (re * re + im * im) / (df * df);
        }
    }
    p
}

fn family(d: usize, g: f64) -> Vec<f64> {
    if d == 3 {
        vec![1.0, g, 1.0]
    } else {
        vec![1.0, g, g, 1.0]
    }
}

fn table(app: &Apparatus, zs: &[[f64; 2]], pm: &[Vec<f64>], d: usize) -> Vec<Outcomes> {
    let chunk = (zs.len() / 12).max(1);
    std::thread::scope(|s| {
        let hs: Vec<_> = zs
            .chunks(chunk)
            .map(|c| {
                s.spawn(move || {
                    c.iter()
                        .map(|&z| {
                            let mut o: Outcomes = [[(0, 0); 2]; 2];
                            for a in 0..2 {
                                for b in 0..2 {
                                    o[a][b] = app.outcomes(z, &pm[2 * a + b], d, 2000);
                                }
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

/// (cost, -ln q, T2) on a table.
fn cost(t: &[Outcomes], d: usize) -> (f64, f64, f64) {
    let ext: Vec<&Outcomes> = t.iter().filter(|o| (bell_value(o, d) - 4.0).abs() < 1e-9).collect();
    assert!(!ext.is_empty(), "no extremal configurations in a block");
    let q = ext.len() as f64 / t.len() as f64;
    let mut counts: std::collections::BTreeMap<[usize; 4], f64> = Default::default();
    for o in &ext {
        *counts.entry([o[0][0].0, o[0][1].0, o[1][0].0, o[1][1].0]).or_insert(0.0) += 1.0;
    }
    let pats: Vec<([usize; 4], f64)> = counts.into_iter().collect();
    let (t2, _) = no_signalling_projection(&pats, d);
    (-q.ln() + t2, -q.ln(), t2)
}

/// Born-weighted `<|dv_1/dz_2|>` at time `t`, setting pair (1, 1), by midpoint quadrature on `m^2` points.
fn influence(app: &Apparatus, p: &[f64], d: usize, t: f64, m: usize) -> f64 {
    let logp: Vec<f64> = p.iter().map(|x| x.ln()).collect();
    let dd = app.sigma * app.sigma + t * t / (4.0 * app.sigma * app.sigma);
    let span = 3.0 * dd.sqrt() + (d as f64 - 1.0) / 2.0 * app.impulse * t;
    let coord = |i: usize| -span + 2.0 * span * (i as f64 + 0.5) / m as f64;
    let (mut acc, mut wsum) = (0.0, 0.0);
    let h = 1e-4;
    for i in 0..m {
        for j in 0..m {
            let (z1, z2) = (coord(i), coord(j));
            let c = (app.velocity([z1, z2 + h], t, p, d, &logp)[0] - app.velocity([z1, z2 - h], t, p, d, &logp)[0]) / (2.0 * h);
            let mut rho = 0.0;
            for k in 0..d {
                for l in 0..d {
                    let (u1, u2) = (z1 - app.momentum(k, d) * t, z2 - app.momentum(l, d) * t);
                    rho += p[k * d + l] * (-(u1 * u1 + u2 * u2) / (2.0 * dd)).exp();
                }
            }
            acc += rho * c.abs();
            wsum += rho;
        }
    }
    acc / wsum
}

#[test]
fn cost_minimum_and_influence_over_the_schmidt_family() {
    let start = std::time::Instant::now();
    let app = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 2.0 };

    // C17 first: no sampling, quick.
    for (d, gammas) in [(3usize, vec![0.60f64, 0.70, 0.79, 0.87, 0.91, 1.00, 1.15]), (4, vec![0.65, 0.77, 0.83, 0.87, 0.91, 1.00, 1.06])] {
        let mut vals = Vec::new();
        let mut quad = 0.0f64;
        for &g in &gammas {
            let p = schmidt_joint(&family(d, g), 0, 0);
            let (i60, i120) = (influence(&app, &p, d, 0.02, 60), influence(&app, &p, d, 0.02, 120));
            quad = quad.max((i60 - i120).abs());
            println!("(C17) d = {d}, gamma {g:.2}: influence {i120:.6} (60^2: {i60:.6})");
            vals.push(i120);
        }
        let steps: Vec<f64> = vals.windows(2).map(|w| w[1] - w[0]).collect();
        let one_sign = steps.iter().all(|s| *s > 0.0) || steps.iter().all(|s| *s < 0.0);
        let resolved = steps.iter().all(|s| s.abs() > quad);
        println!(
            "(C17) d = {d}: successive differences {:?}; largest quadrature difference {quad:.1e}; strictly monotone: {}",
            steps.iter().map(|s| format!("{s:+.2e}")).collect::<Vec<_>>(),
            if one_sign && resolved { "yes" } else if one_sign { "one sign, not all resolved" } else { "no" }
        );
    }
    println!("[{:.0} s]", start.elapsed().as_secs_f64());

    // C16 at d = 3.
    let d = 3;
    let m: usize = std::env::var("BQC_SCHMIDT_M").ok().and_then(|s| s.parse().ok()).unwrap_or(120_000);
    let mut rng = Rng(0x5EED_A20A);
    let zs: Vec<[f64; 2]> = (0..m)
        .map(|_| {
            let (u, v) = (rng.u(), rng.u());
            let r = (-2.0 * u.ln()).sqrt();
            [r * (std::f64::consts::TAU * v).cos(), r * (std::f64::consts::TAU * v).sin()]
        })
        .collect();
    println!("(C16) d = 3, M = {m}, seed 0x5EED_A20A, 8 blocks");
    let gammas = [0.79f64, 0.89, 1.00, 1.15];
    let mut tabs: Vec<Vec<Outcomes>> = Vec::new();
    for &g in &gammas {
        let lam = family(d, g);
        let pm: Vec<Vec<f64>> = vec![schmidt_joint(&lam, 0, 0), schmidt_joint(&lam, 0, 1), schmidt_joint(&lam, 1, 0), schmidt_joint(&lam, 1, 1)];
        let t = table(&app, &zs, &pm, d);
        let (c, l, t2) = cost(&t, d);
        println!("(C16) gamma {g:.2}: cost {c:.5} = -ln q {l:.5} + T2 {t2:.5}  [{:.0} s]", start.elapsed().as_secs_f64());
        tabs.push(t);
    }
    let blocks = 8;
    let bs = m / blocks;
    for (i, j, label) in [(2usize, 1usize, "cost(1.00) - cost(0.89)"), (0, 1, "cost(0.79) - cost(0.89)"), (3, 2, "cost(1.15) - cost(1.00)")] {
        let full = cost(&tabs[i], d).0 - cost(&tabs[j], d).0;
        let bd: Vec<f64> = (0..blocks).map(|b| cost(&tabs[i][b * bs..(b + 1) * bs], d).0 - cost(&tabs[j][b * bs..(b + 1) * bs], d).0).collect();
        let mean = bd.iter().sum::<f64>() / blocks as f64;
        let se = (bd.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (blocks as f64 - 1.0)).sqrt() / (blocks as f64).sqrt();
        println!("(C16) {label} = {full:+.5} +/- {se:.5} (blocks), {:+.2} SE", full / se);
    }
    println!("finished in {:.0} s", start.elapsed().as_secs_f64());
}
