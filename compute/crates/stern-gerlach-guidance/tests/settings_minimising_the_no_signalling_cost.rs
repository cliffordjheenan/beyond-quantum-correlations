//! Settings optimised for each state: does any arrangement of the four measurement directions remove, or shrink, the
//! relative-entropy cost of staying non-signalling at `|S| = 4` away from the singlet? The criteria below were declared before the run. Claim C32, accepted at
//! the fixed settings `(0, pi/2; pi/4, -pi/4)`, leaves this open.
//!
//! # Method
//!
//! The state `cos a |+z,-z> - sin a |-z,+z>`, spin measured along directions in the x-z plane, weights as in
//! `tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs`. The outcome pair at a
//! configuration depends only on the pair of directions `(t_A, t_B)`. So `M` Born-sampled configurations are integrated
//! once for every pair on a 15-degree grid of `[0, 2 pi)` (24 x 24 = 576 pairs), and the outcomes stored as bitsets.
//! Every arrangement `(a_0, a_1; b_0, b_1)` on the grid (`24^4 = 331,776`) is then evaluated by bit operations:
//!
//! - `{w = -4}`: `p00 = p01 = p10 = -1`, `p11 = +1`; `{w = +4}`: `p00 = p01 = p10 = +1`, `p11 = -1`.
//! - `q` the class's Born measure; `T2` the minimum relative entropy to no-signalling on the class, from its 16 patterns
//!   of Alice's outcomes, Bob's being fixed by the class (`B_xy = p_xy A_xy`); total cost `-ln q + T2`.
//!
//! # Criteria, declared before the run
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (K1) min over arrangements of the total cost at the singlet, against ln(4/3) = 0.287682, the closed
//!                       form of C4 at three differences of 60 degrees and a fourth of 180 degrees (on the grid)
//!                  (K2) q, -ln q and T2 at (0, pi/2; pi/4, -pi/4) against the values of `tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs`
//!                  (Z)  F = max T2 over singlet arrangements whose class holds >= 500 configurations
//!                  (Q)  min T2 over arrangements with >= 500 configurations, at each a < pi/4, against F
//!                  (N)  count of configurations with |w| = 4 at a = 0, over all arrangements
//!   noise(params): SE(q) = sqrt(q(1-q)/M), SE(-ln q) = sqrt((1-q)/(qM)), M = 10000; T2's sampling error is measured:
//!                  at the singlet by F, elsewhere by the half-sample split at the fixed settings
//!   inputs:        sigma = 1, k = 10, T = 2; RK4 1000 steps, checked against 2000 on 500 configurations at all 576
//!                  pairs (mismatch fraction < 1e-3, else 2000 is used); grid i * 15 degrees, i = 0..23
//!   independence:  K1 against a closed form; K2 against an independent sample of 80000
//!   external:      none
//!   null:          a = 0: no |w| = 4 anywhere
//!   null power:    0 against thousands
//!   inference:     (Q) min T2 within F: settings remove the cost on the grid; above 10 F: they cannot, and the value
//!                  is how far they shrink it; between: undecided at this sample
//! Criteria: (K1) |min cost - ln(4/3)| < 4 SE(-ln q at q = 3/4) + F, and not below ln(4/3) - 4 SE - F.
//! (K2) |q - q2| < 4 sqrt(SE^2 + SE2^2) and |T2 - T2_2| < 4 (s + s2) + F, with s, s2 the half-split spreads.
//! (Z) recorded. (N) count 0.
//! Scope: a minimum over a 15-degree grid bounds the continuum minimum from above.
//! ```
//!
//! # Outcome, 2026-11-27 (`runs/2026-11-27-settings-minimising-the-no-signalling-cost-full.log`; outcome tables in
//! `data/derived/settings-grid-outcomes-a*-2026-11-27.bin`)
//!
//! All criteria `pass`. Integrator: no outcome changed between 1000 and 2000 steps at any pair, any state.
//! (K1) singlet grid minimum `0.28371` against `ln(4/3) = 0.28768`, inside `4 SE + F`, at three differences of 60
//! degrees and the fourth 180. (K2) the fixed settings reproduce `tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs`. (N) 0. (Z) `F = 2.9e-3`. This is the
//! largest `T2` over all eligible singlet arrangements, where `T2` is exactly zero, so it is the plug-in bias of the
//! smallest classes (about `4/(2 x 500)`), maximised over some 300,000 arrangements.
//!
//! | a | total cost: fixed / grid minimum | T2 at the cost minimum (share) | smallest T2 (its q, its cost) | (Q) |
//! |---|---|---|---|---|
//! | 0.6 | 0.599 / 0.550 | 0.040 (7.4%) | 2.8e-5 (0.095, 2.35) | within F |
//! | 0.4 | 1.153 / 1.137 | 0.105 (9.2%) | 2.1e-3 (0.091, 2.40) | within F, at the bias level |
//! | 0.2 | 2.758 / 2.273 | 0.422 (18.5%) | 5.8e-2 (0.052, 3.02) | above 10 F |
//!
//! Reading. Settings can drive `T2` to the floor at `a = 0.6`, and to within it at `a = 0.4`. At `a = 0.4` the value
//! sits at the plug-in bias of a class of about 900 configurations, so it cannot tell zero from about `2e-3`. Settings
//! cannot remove `T2` at `a = 0.2`. Where `T2` vanishes it does so only at arrangements with small extremal classes,
//! `q` about `0.09`, where the total cost is two to four times its minimum. At the arrangements minimising the total
//! cost, staying non-signalling still costs `0.040`, `0.105` and `0.422` nats, and the optimum moves away from the
//! fixed settings (at `a = 0.2` to the class `w = +4`).

use std::io::Write as _;
use stern_gerlach_guidance::*;

const K: f64 = 10.0;
const T_END: f64 = 2.0;
const M: usize = 10_000;
const WORDS: usize = (M + 63) / 64;
const GRID: usize = 24;
const MIN_COUNT: u32 = 500;
const THREADS: usize = 10;

type Bits = [u64; WORDS];

fn overlaps(s: f64, t: f64) -> (f64, f64) {
    if s > 0.0 { ((t / 2.0).cos(), (t / 2.0).sin()) } else { (-(t / 2.0).sin(), (t / 2.0).cos()) }
}

fn weights(a: f64, ta: f64, tb: f64) -> [f64; 4] {
    let mut w = [0.0; 4];
    for (i, &(s1, s2)) in BRANCHES.iter().enumerate() {
        let (a_up, a_dn) = overlaps(s1, ta);
        let (b_up, b_dn) = overlaps(s2, tb);
        let c = a.cos() * a_up * b_dn - a.sin() * a_dn * b_up;
        w[i] = c * c;
    }
    w
}

fn weight_of(w: &[f64; 4], s1: f64, s2: f64) -> f64 {
    w[BRANCHES.iter().position(|&(x, y)| x == s1 && y == s2).unwrap()]
}

fn angle(i: usize) -> f64 {
    i as f64 * 2.0 * std::f64::consts::PI / GRID as f64
}

/// Outcome signs at every configuration for one pair of directions.
fn outcomes(model: &Model, w: &[f64; 4], zs: &[[f64; 2]], steps: usize) -> Vec<(bool, bool)> {
    zs.iter()
        .map(|&z0| {
            let zt = integrate_rk4(|z, t| model.velocity_with_weights(z, t, |s1, s2| weight_of(w, s1, s2)), z0, T_END, steps, |_, _| {});
            (zt[0] > 0.0, zt[1] > 0.0)
        })
        .collect()
}

/// Alice-positive and product-positive bitsets for every pair `(i, j)`, index `i * GRID + j`.
fn grid_tables(model: &Model, a: f64, zs: &[[f64; 2]], steps: usize) -> (Vec<Bits>, Vec<Bits>) {
    let pairs: Vec<(usize, usize)> = (0..GRID).flat_map(|i| (0..GRID).map(move |j| (i, j))).collect();
    let chunk = (pairs.len() + THREADS - 1) / THREADS;
    let results: Vec<(usize, Bits, Bits)> = std::thread::scope(|s| {
        let hs: Vec<_> = pairs
            .chunks(chunk)
            .map(|c| {
                s.spawn(move || {
                    c.iter()
                        .map(|&(i, j)| {
                            let w = weights(a, angle(i), angle(j));
                            let o = outcomes(model, &w, zs, steps);
                            let (mut ab, mut pb) = ([0u64; WORDS], [0u64; WORDS]);
                            for (n, &(x, y)) in o.iter().enumerate() {
                                if x {
                                    ab[n / 64] |= 1 << (n % 64);
                                }
                                if x == y {
                                    pb[n / 64] |= 1 << (n % 64);
                                }
                            }
                            (i * GRID + j, ab, pb)
                        })
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    });
    let mut a_tab = vec![[0u64; WORDS]; GRID * GRID];
    let mut p_tab = vec![[0u64; WORDS]; GRID * GRID];
    for (k, ab, pb) in results {
        a_tab[k] = ab;
        p_tab[k] = pb;
    }
    (a_tab, p_tab)
}

fn valid_mask() -> Bits {
    let mut m = [u64::MAX; WORDS];
    let extra = WORDS * 64 - M;
    if extra > 0 {
        m[WORDS - 1] = u64::MAX >> extra;
    }
    m
}

/// Minimum KL to the no-signalling set from pattern counts; `sgn` gives `p_xy` on the class (order 00, 01, 10, 11).
fn projection(counts: &[(usize, u32)], sgn: [f64; 4]) -> f64 {
    let total: f64 = counts.iter().map(|c| c.1 as f64).sum();
    let w: Vec<f64> = counts.iter().map(|c| c.1 as f64 / total).collect();
    let g: Vec<[f64; 4]> = counts
        .iter()
        .map(|&(pat, _)| {
            let a: Vec<f64> = (0..4).map(|b| if pat >> b & 1 == 1 { 1.0 } else { -1.0 }).collect();
            let bb: Vec<f64> = (0..4).map(|i| sgn[i] * a[i]).collect();
            let ind = |x: f64| if x > 0.0 { 1.0 } else { 0.0 };
            [ind(a[0]) - ind(a[1]), ind(a[2]) - ind(a[3]), ind(bb[0]) - ind(bb[2]), ind(bb[1]) - ind(bb[3])]
        })
        .collect();
    let eval = |lam: &[f64; 4]| -> (f64, [f64; 4], Vec<f64>) {
        let e: Vec<f64> = g.iter().map(|gp| (0..4).map(|j| gp[j] * lam[j]).sum()).collect();
        let mx = e.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let q: Vec<f64> = w.iter().zip(&e).map(|(wi, ei)| wi * (ei - mx).exp()).collect();
        let z: f64 = q.iter().sum();
        let qn: Vec<f64> = q.iter().map(|x| x / z).collect();
        let mut grad = [0.0; 4];
        for (qi, gp) in qn.iter().zip(&g) {
            for j in 0..4 {
                grad[j] += qi * gp[j];
            }
        }
        (z.ln() + mx, grad, qn)
    };
    let mut lam = [0.0; 4];
    for _ in 0..200 {
        let (f, grad, qn) = eval(&lam);
        if grad.iter().map(|x| x.abs()).fold(0.0, f64::max) < 1e-12 {
            break;
        }
        let mut a = [[0.0; 4]; 4];
        for (qi, gp) in qn.iter().zip(&g) {
            for i in 0..4 {
                for j in 0..4 {
                    a[i][j] += qi * (gp[i] - grad[i]) * (gp[j] - grad[j]);
                }
            }
        }
        for i in 0..4 {
            a[i][i] += 1e-12;
        }
        let mut b = [-grad[0], -grad[1], -grad[2], -grad[3]];
        for c in 0..4 {
            let piv = (c..4).max_by(|&i, &j| a[i][c].abs().partial_cmp(&a[j][c].abs()).unwrap()).unwrap();
            a.swap(c, piv);
            b.swap(c, piv);
            for r in c + 1..4 {
                let m = a[r][c] / a[c][c];
                for k in c..4 {
                    a[r][k] -= m * a[c][k];
                }
                b[r] -= m * b[c];
            }
        }
        let mut step = [0.0; 4];
        for c in (0..4).rev() {
            let mut s = b[c];
            for k in c + 1..4 {
                s -= a[c][k] * step[k];
            }
            step[c] = s / a[c][c];
        }
        let dec: f64 = (0..4).map(|j| -grad[j] * step[j]).sum();
        let mut alpha = 1.0;
        loop {
            let trial = [lam[0] + alpha * step[0], lam[1] + alpha * step[1], lam[2] + alpha * step[2], lam[3] + alpha * step[3]];
            if eval(&trial).0 <= f - 1e-4 * alpha * dec || alpha < 1e-10 {
                lam = trial;
                break;
            }
            alpha *= 0.5;
        }
    }
    -eval(&lam).0
}

#[derive(Clone, Copy, Debug)]
struct Arrangement {
    idx: [usize; 4],
    plus: bool,
    count: u32,
    t2: f64,
}

impl Arrangement {
    fn q(&self) -> f64 {
        self.count as f64 / M as f64
    }
    fn cost(&self) -> f64 {
        -self.q().ln() + self.t2
    }
    fn degrees(&self) -> [f64; 4] {
        self.idx.map(|i| i as f64 * 15.0)
    }
}

/// Class bitset, count, and T2 for one arrangement and one sign; `half`: 0 all, 1 first half, 2 second half.
fn evaluate(a_tab: &[Bits], p_tab: &[Bits], idx: [usize; 4], plus: bool, mask: &Bits, half: u8) -> (u32, f64) {
    let [a0, a1, b0, b1] = idx;
    let pr = [a0 * GRID + b0, a0 * GRID + b1, a1 * GRID + b0, a1 * GRID + b1];
    let mut class = [0u64; WORDS];
    let mut count = 0u32;
    for wd in 0..WORDS {
        let p = |k: usize| p_tab[pr[k]][wd];
        let mut c = if plus { p(0) & p(1) & p(2) & !p(3) } else { !p(0) & !p(1) & !p(2) & p(3) };
        c &= mask[wd];
        let lo = wd * 64;
        if half == 1 && lo >= M / 2 {
            c = 0;
        } else if half == 1 && lo + 64 > M / 2 {
            c &= (1u64 << (M / 2 - lo)) - 1;
        } else if half == 2 && lo + 64 <= M / 2 {
            c = 0;
        } else if half == 2 && lo < M / 2 {
            c &= !((1u64 << (M / 2 - lo)) - 1);
        }
        class[wd] = c;
        count += c.count_ones();
    }
    if count < 20 || (half == 0 && count < MIN_COUNT) {
        return (count, f64::NAN);
    }
    let mut counts = Vec::new();
    for pat in 0..16usize {
        let mut n = 0u32;
        for wd in 0..WORDS {
            let mut v = class[wd];
            for (b, &k) in pr.iter().enumerate() {
                let av = a_tab[k][wd];
                v &= if pat >> b & 1 == 1 { av } else { !av };
            }
            n += v.count_ones();
        }
        if n > 0 {
            counts.push((pat, n));
        }
    }
    let sgn = if plus { [1.0, 1.0, 1.0, -1.0] } else { [-1.0, -1.0, -1.0, 1.0] };
    (count, projection(&counts, sgn))
}

#[test]
fn settings_minimising_the_no_signalling_cost() {
    let model = Model { sigma: 1.0, k: K };
    let mut rng = 0x5E7_2026_1127u64;
    let mut u = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        ((rng >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    };
    let zs: Vec<[f64; 2]> = (0..M)
        .map(|_| {
            let (a, b) = (u(), u());
            let r = (-2.0 * a.ln()).sqrt();
            [r * (6.283185307179586 * b).cos(), r * (6.283185307179586 * b).sin()]
        })
        .collect();
    let mask = valid_mask();
    let mut failures: Vec<String> = Vec::new();
    std::fs::create_dir_all("../../../data/derived").unwrap();
    // The values at the fixed settings from `tests/no_signalling_cost_for_spin_measurements_away_from_maximal_entanglement.rs` (runs/2026-11-27-no-signalling-cost-for-spin-measurements-full.log),
    // with their half-split spreads and M = 80000.
    let second: [(f64, f64, f64, f64); 4] = [
        (std::f64::consts::FRAC_PI_4, 0.708063, 9.136e-7, 2.2e-5),
        (0.6, 0.582512, 7.632e-2, 3.0e-4),
        (0.4, 0.385250, 2.391e-1, 1e-4),
        (0.2, 0.166200, 1.007, 1e-2),
    ];
    let mut floor = f64::NAN;
    for &(a, q2, t2_2, s2) in &second {
        // Integrator check at 1000 against 2000 steps, 500 configurations, all pairs.
        let (c1a, c1p) = grid_tables(&model, a, &zs[..500], 1000);
        let (c2a, c2p) = grid_tables(&model, a, &zs[..500], 2000);
        let mut mismatch = 0usize;
        for k in 0..GRID * GRID {
            for wd in 0..WORDS {
                mismatch += ((c1a[k][wd] ^ c2a[k][wd]) | (c1p[k][wd] ^ c2p[k][wd])).count_ones() as usize;
            }
        }
        let frac = mismatch as f64 / (500.0 * (GRID * GRID) as f64);
        let steps = if frac < 1e-3 { 1000 } else { 2000 };
        println!("a = {a:.4}: integrator mismatch 1000 vs 2000 steps {frac:.2e}; using {steps} steps");
        let (a_tab, p_tab) = grid_tables(&model, a, &zs, steps);
        // Full state: the outcome tables, for later re-analysis.
        let mut f = std::fs::File::create(format!("../../../data/derived/settings-grid-outcomes-a{:.4}-2026-11-27.bin", a)).unwrap();
        for k in 0..GRID * GRID {
            for wd in 0..WORDS {
                f.write_all(&a_tab[k][wd].to_le_bytes()).unwrap();
                f.write_all(&p_tab[k][wd].to_le_bytes()).unwrap();
            }
        }

        let mut best_cost: Vec<Arrangement> = Vec::new();
        let mut best_t2: Vec<Arrangement> = Vec::new();
        let mut max_t2_eligible = 0.0f64;
        for a0 in 0..GRID {
            for a1 in 0..GRID {
                for b0 in 0..GRID {
                    for b1 in 0..GRID {
                        for plus in [false, true] {
                            let idx = [a0, a1, b0, b1];
                            let (count, t2) = evaluate(&a_tab, &p_tab, idx, plus, &mask, 0);
                            if count < MIN_COUNT {
                                continue;
                            }
                            let arr = Arrangement { idx, plus, count, t2 };
                            max_t2_eligible = max_t2_eligible.max(t2);
                            best_cost.push(arr);
                            best_cost.sort_by(|x, y| x.cost().partial_cmp(&y.cost()).unwrap());
                            best_cost.truncate(5);
                            best_t2.push(arr);
                            best_t2.sort_by(|x, y| x.t2.partial_cmp(&y.t2).unwrap());
                            best_t2.truncate(5);
                        }
                    }
                }
            }
        }
        let fixed_idx = [0usize, 6, 3, 21]; // 0, 90; 45, 315 degrees
        let (cf, tf) = evaluate(&a_tab, &p_tab, fixed_idx, false, &mask, 0);
        let (_, tfa) = evaluate(&a_tab, &p_tab, fixed_idx, false, &mask, 1);
        let (_, tfb) = evaluate(&a_tab, &p_tab, fixed_idx, false, &mask, 2);
        let qf = cf as f64 / M as f64;
        println!("  fixed settings (0, 90; 45, 315): q = {qf:.4}, -ln q = {:.4}, T2 = {tf:.4e} (halves {tfa:.2e}, {tfb:.2e}); fixed-settings test q = {q2}, T2 = {t2_2:.4e}", -qf.ln());
        println!("  lowest total cost (degrees a0, a1; b0, b1; class):");
        for b in &best_cost {
            println!("    {:?} {}  q = {:.4}  -ln q = {:.4}  T2 = {:.4e}  cost = {:.4}  T2 share {:.1}%", b.degrees(), if b.plus { "w=+4" } else { "w=-4" }, b.q(), -b.q().ln(), b.t2, b.cost(), 100.0 * b.t2 / b.cost());
        }
        println!("  lowest T2 among classes with >= {MIN_COUNT} configurations:");
        for b in &best_t2 {
            println!("    {:?} {}  q = {:.4}  T2 = {:.4e}  cost = {:.4}", b.degrees(), if b.plus { "w=+4" } else { "w=-4" }, b.q(), b.t2, b.cost());
        }
        let singlet = (a - std::f64::consts::FRAC_PI_4).abs() < 1e-12;
        if singlet {
            floor = max_t2_eligible;
            println!("  (Z) floor F = max T2 over eligible singlet arrangements = {floor:.3e}");
            let target = (4.0f64 / 3.0).ln();
            let se = ((1.0 - 0.75) / (0.75 * M as f64)).sqrt();
            let m = best_cost[0].cost();
            println!("  (K1) grid minimum {m:.5} against ln(4/3) = {target:.5}, 4 SE + F = {:.5}", 4.0 * se + floor);
            if (m - target).abs() > 4.0 * se + floor {
                failures.push(format!("(K1) singlet grid minimum {m:.5} against {target:.5}"));
            }
        } else {
            let s = (tfa - tfb).abs();
            if (tf - t2_2).abs() > 4.0 * (s + s2) + floor {
                failures.push(format!("(K2) T2 at the fixed settings, a = {a}: {tf:.4e} against {t2_2:.4e}"));
            }
            let m = best_t2[0].t2;
            let verdict = if m <= floor { "within F: settings remove the cost on the grid" } else if m > 10.0 * floor { "above 10 F: settings do not remove it" } else { "between F and 10 F: undecided" };
            println!("  (Q) min T2 = {m:.3e} against F = {floor:.3e}: {verdict}");
        }
        let se_q = (qf * (1.0 - qf) / M as f64).sqrt();
        let se_q2 = (q2 * (1.0 - q2) / 80000.0).sqrt();
        if (qf - q2).abs() > 4.0 * (se_q * se_q + se_q2 * se_q2).sqrt() {
            failures.push(format!("(K2) q at the fixed settings, a = {a}: {qf:.4} against {q2}"));
        }
    }

    // (N) product state, 2000 configurations, every arrangement.
    let (_, pn) = grid_tables(&model, 0.0, &zs[..2000], 1000);
    let mut mask_n = [0u64; WORDS];
    for n in 0..2000 {
        mask_n[n / 64] |= 1 << (n % 64);
    }
    let mut count_n = 0usize;
    for a0 in 0..GRID {
        for a1 in 0..GRID {
            for b0 in 0..GRID {
                for b1 in 0..GRID {
                    let pr = [a0 * GRID + b0, a0 * GRID + b1, a1 * GRID + b0, a1 * GRID + b1];
                    for wd in 0..WORDS {
                        let p = |k: usize| pn[pr[k]][wd];
                        let minus = !p(0) & !p(1) & !p(2) & p(3);
                        let plus = p(0) & p(1) & p(2) & !p(3);
                        count_n += ((minus | plus) & mask_n[wd]).count_ones() as usize;
                    }
                }
            }
        }
    }
    println!("(N) product state a = 0, 2000 configurations, all arrangements: |w| = 4 occurs {count_n} times");
    if count_n != 0 {
        failures.push("(N) product state produced |w| = 4".into());
    }
    assert!(failures.is_empty(), "criteria fired: {failures:?}");
}
