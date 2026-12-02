//! Referee check, item A19 of `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, on claim C15
//! (`claims.md`): `papers/cost-across-dimension` says the Born measure `q` of the extremal class `{I_3 = 4}` is
//! independent of the impulse `K`, the read-out time `t_end` and the packet width `sigma` (its paragraph "Control: the
//! cost does not depend on the separator").
//!
//! # What the dynamics predicts (derivation, before the run)
//!
//! 1. **`sigma` is not a free parameter.** With `hbar = m = 1`, put `z = s z'`, `t = s^2 t'`, `K = K'/s`, `sigma = s`.
//!    In `Apparatus::velocity`: `D = s^2 D'`, `a = a'/s^2`, `a t = a' t'`, every exponent `(z - p_k t)^2 / 2D` is
//!    unchanged, and `v = v'/s`. The fixed RK4 step is `h = s^2 h'`, so each step moves `z` by `s` times the step of
//!    the unscaled problem, and the read-out `z / (K t_end)` is unchanged. With `s = 2` every rescaling is by a power
//!    of two, which commutes with floating-point rounding. So `(sigma, K, t_end) = (2, 5, 8)` on the configurations
//!    `2 z` gives **the same outcomes, configuration by configuration**, as `(1, 10, 2)` on `z`.
//! 2. **`t_end`.** Once the packets are separated (centres `K t_end = 20` apart against widths `sqrt D(2) = 1.41`),
//!    each trajectory is carried by one branch and stays nearest its centre. Prediction: no outcome changes between
//!    `t_end = 2` and `t_end = 4` at `K = 10`.
//! 3. **`K`.** In `tau = K t / sigma` and `z' = z / sigma`, the guidance velocity divided by `K` is
//!    `sum pi_kl n_k + O((K sigma)^-2)` while the packets overlap (`tau` of order 1), with `n_k = k - (d-1)/2`: the
//!    spreading enters `D` as `tau^2 / 4 (K sigma)^2` and the term `a z` as `tau z' / 4 (K sigma)^2`. So `q(K)`
//!    tends to a limit with corrections of order `(K sigma)^-2`. Read out at `K t_end = 20` so the separation in
//!    `tau` is the same at every `K`. Prediction: `q` changes with `K`, by an amount that falls roughly fourfold per
//!    doubling of `K`. It is independent of `K` only to the size of that correction.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (S) count of configurations whose outcome table differs between (1, 10, 2) at z and (2, 5, 8) at 2z
//!                  (T) paired n10, n01 of extremal membership, t_end = 2 against 4 at K = 10
//!                  (K) paired Delta q between adjacent K in {3, 5, 10, 20, 40}, t_end = 20/K, and its McNemar z
//!   noise(params): (S) roundoff only: 0 expected. (T), (K) paired SE = sqrt(n10 + n01 - (n10 - n01)^2 / M) / M
//!   inputs:        d = 3, CGLMP settings; sigma = 1 unless scaled; RK4 2000 steps over [0, t_end] (the same steps
//!                  in tau at every K); M = 40000, seed 0x5EED_A19A; q to 4 digits
//!   independence:  (S) derivation against the integrated flow
//!   external:      C15's own value q = 0.654961 (grid 150^2, grid-biased per A8): not compared
//!   null:          (S) exact 0; (T) 0 differing configurations predicted
//!   null power:    --
//!   inference:     (S) nonzero: the derivation or the code is wrong. (T) nonzero beyond 4 SE: the read-out time
//!                  matters, against the derivation. (K) |z| >= 4 between some adjacent K: C15 as worded ("independent
//!                  of K") is false and is restated with the measured dependence; then the ratio of successive
//!                  differences is read against the predicted ~4. |z| < 4 everywhere: K-independence holds within the
//!                  printed paired SE.
//! Asserts (S) only; (T) and (K) are measured against the declared 4.
//! ```
//!
//! **Regime shift, added after the timing run (M = 600) and before the full run.** The timing run found the outcome
//! tables identical at K = 5, 10, 20, 40: no discordant configuration. That is what a correction of order
//! `(K sigma)^-2` would show on 600 configurations, and also what an exact K-independence would show. To tell them
//! apart, K = 3 (`t_end = 20/3`; centres 20 apart against widths 3.5, so the read-out is still a measurement) is added,
//! where the predicted correction is about nine times K = 10's. Prediction: `|Delta q|` for K = 3 -> 5 exceeds that for
//! K = 5 -> 10. If K = 3 also shows no discordant configuration, the `(K sigma)^-2` mechanism is not what operates, and
//! the K-independence is recorded as measured and unexplained.
//!
//! # Outcome (`runs/2026-12-02-extremal-measure-and-the-separator-full.log`, M = 40000, 225 s)
//!
//! - (S) `pass`: 0 of 40,000 outcome tables differ between `(1, 10, 2)` at `z` and `(2, 5, 8)` at `2z`.
//! - (T) as predicted: 0 outcome tables differ between `t_end = 2` and `t_end = 4`.
//! - (K) `q = 0.6566 +/- 0.0024` at K = 10, 20, 40 with no configuration changing; 1 configuration of 40,000 changes
//!   between K = 5 and 10 (`z = -1.0`). At K = 3, `q = 0.6500`, lower by `0.0066 +/- 0.0004` (`z = -16`, all 263
//!   discordant configurations leave the extremal class). The criterion fires between K = 3 and 5 only.
//! - **The `(K sigma)^-2` mechanism fails**: the differences fall from `6.6e-3` to `3e-5` to `0` between successive
//!   K, far faster than fourfold per doubling. The K-independence above `K sigma = 5` is measured and not derived. At
//!   K = 3 the packets never separate by more than `2 K sigma = 6` widths, so nearest-centre read-out misassigns
//!   tail configurations; that point does not isolate the dynamics from the read-out.
//! - C15 restated in `claims.md`: exact in `sigma` (derived, checked configuration by configuration), measured in
//!   `t_end` and in `K` for `K sigma >= 5`, failing at `K sigma = 3`.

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

fn extremal(t: &[Outcomes], d: usize) -> Vec<bool> {
    t.iter().map(|o| (bell_value(o, d) - 4.0).abs() < 1e-9).collect()
}

fn q_of(e: &[bool]) -> f64 {
    e.iter().filter(|x| **x).count() as f64 / e.len() as f64
}

/// (n10, n01, Delta q, paired SE, z).
fn paired(x: &[bool], y: &[bool]) -> (usize, usize, f64, f64, f64) {
    let m = x.len() as f64;
    let n10 = x.iter().zip(y).filter(|(a, b)| **a && !**b).count();
    let n01 = x.iter().zip(y).filter(|(a, b)| !**a && **b).count();
    let diff = n10 as f64 - n01 as f64;
    let z = if n10 + n01 > 0 { diff / ((n10 + n01) as f64).sqrt() } else { 0.0 };
    (n10, n01, diff / m, ((n10 + n01) as f64 - diff * diff / m).max(0.0).sqrt() / m, z)
}

#[test]
fn extremal_measure_and_the_separator() {
    let start = std::time::Instant::now();
    let d = 3;
    let m: usize = std::env::var("BQC_SEPARATOR_M").ok().and_then(|s| s.parse().ok()).unwrap_or(40_000);
    let pm: Vec<Vec<f64>> = vec![joint_probabilities(d, 0, 0), joint_probabilities(d, 0, 1), joint_probabilities(d, 1, 0), joint_probabilities(d, 1, 1)];
    let mut rng = Rng(0x5EED_A19A);
    let zs: Vec<[f64; 2]> = (0..m)
        .map(|_| {
            let (u, v) = (rng.u(), rng.u());
            let r = (-2.0 * u.ln()).sqrt();
            [r * (std::f64::consts::TAU * v).cos(), r * (std::f64::consts::TAU * v).sin()]
        })
        .collect();
    println!("d = 3, M = {m}, seed 0x5EED_A19A");

    let base = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 2.0 };
    let t_base = table(&base, &zs, &pm, d);
    let e_base = extremal(&t_base, d);
    println!("(1, 10, 2): q = {:.4} +/- {:.4}, -ln q = {:.4}  [{:.0} s]", q_of(&e_base), (q_of(&e_base) * (1.0 - q_of(&e_base)) / m as f64).sqrt(), -q_of(&e_base).ln(), start.elapsed().as_secs_f64());

    // (S) Scaling.
    let scaled = Apparatus { sigma: 2.0, impulse: 5.0, t_end: 8.0 };
    let zs2: Vec<[f64; 2]> = zs.iter().map(|z| [2.0 * z[0], 2.0 * z[1]]).collect();
    let t_scaled = table(&scaled, &zs2, &pm, d);
    let s_diff = t_base.iter().zip(&t_scaled).filter(|(a, b)| a != b).count();
    println!("(S) (2, 5, 8) at 2z against (1, 10, 2) at z: {s_diff} outcome tables differ (exact 0)  [{:.0} s]", start.elapsed().as_secs_f64());

    // (T) Read-out time.
    let late = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 4.0 };
    let t_late = table(&late, &zs, &pm, d);
    let late_tables = t_base.iter().zip(&t_late).filter(|(a, b)| a != b).count();
    let (n10, n01, dq, se, z) = paired(&e_base, &extremal(&t_late, d));
    println!("(T) t_end 2 against 4: {late_tables} outcome tables differ; n10 = {n10}, n01 = {n01}, Delta q = {dq:+.5} +/- {se:.5}, z = {z:+.2}  [{:.0} s]", start.elapsed().as_secs_f64());

    // (K) Impulse, at K t_end = 20.
    let mut ks: Vec<(f64, Vec<bool>)> = Vec::new();
    for k in [3.0f64, 5.0, 10.0, 20.0, 40.0] {
        let e = if k == 10.0 {
            e_base.clone()
        } else {
            let app = Apparatus { sigma: 1.0, impulse: k, t_end: 20.0 / k };
            extremal(&table(&app, &zs, &pm, d), d)
        };
        println!("(K) K = {k:>4}, t_end = {:.2}: q = {:.4}, -ln q = {:.4}  [{:.0} s]", 20.0 / k, q_of(&e), -q_of(&e).ln(), start.elapsed().as_secs_f64());
        ks.push((k, e));
    }
    let mut diffs = Vec::new();
    for w in ks.windows(2) {
        let (n10, n01, dq, se, z) = paired(&w[0].1, &w[1].1);
        println!(
            "(K) K = {} -> {}: n10 = {n10}, n01 = {n01}, Delta q = {dq:+.5} +/- {se:.5} (paired), z = {z:+.2}; criterion |z| >= 4: {}",
            w[0].0,
            w[1].0,
            if z.abs() >= 4.0 { "fires (q depends on K)" } else { "does not fire" }
        );
        diffs.push(dq);
    }
    println!("(K) successive differences {:?} (prediction: falling, roughly as K^-2)", diffs.iter().map(|x| format!("{x:+.5}")).collect::<Vec<_>>());
    println!("finished in {:.0} s", start.elapsed().as_secs_f64());
    assert_eq!(s_diff, 0, "(S) the scaling derivation fails on the integrated flow");
}
