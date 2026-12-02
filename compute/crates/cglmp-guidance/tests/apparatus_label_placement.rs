//! Referee check of the apparatus behind `papers/cost-across-dimension` and `papers/flow-structure-above-two`, recorded
//! in `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, items A9 and A10.
//!
//! The model's apparatus sends outcome `k` to the packet with mean momentum `p_k = (k - (d-1)/2) K`: outcome labels
//! in order of position. Any other placement, outcome `k` to position `place[k]`, measures the same observable with
//! the same joint probabilities; only which branches are neighbours on the axis changes. `cost-across-dimension`'s
//! control (C15) varied `K`, `sigma`, `t_end`, the scale of the apparatus, and found `q` unchanged; it did not vary the
//! placement. `flow-structure-above-two` (C29, abstract) says a circulant of unequal entries "has no totally positive
//! ordering".
//!
//! **(T2)** If the cost were a property of the state and the measurement, `q` would be the same for every placement.
//! The mechanism the papers give (the extremal class is a basin structure of the flow) predicts the opposite: the flow
//! depends on which branches neighbour which, so `q` changes. No prediction is relied on; the six placements at
//! `d = 3` (the same on both wings) are measured, with the quantum value of `I_3` as the known-data check (it must
//! not change: the joint probabilities are the same).
//!
//! **(T3)** For each setting pair at `d = 3` and `d = 4`, every pair of row and column orderings of the CGLMP joint
//! probability matrix is tested for total positivity of order two (all 2x2 minors non-negative, tolerance `1e-15`).
//! The paper's claim predicts zero such orderings.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (T2) q_hat per placement, its SE sqrt(q(1-q)/M), M = 30000; <I_3>_hat per placement
//!                  (T3) count of TP2 orderings per (d, setting pair)
//!   noise(params): (T2) SE ~ 2.7e-3 in q. (T3) entries ~1e-2..1e-1, minors exact to ~1e-17
//!   inputs:        sigma = 1, K = 10, t_end = 2, RK4 2000 steps; CGLMP settings
//!   independence:  (T2) the identity placement repeats `cost_of_the_algebraic_maximum_across_dimension` (q = 0.6571
//!                  +/- 0.0012 there) on a new sample
//!   external:      none
//!   null:          (T2) placement-independence: all q equal within 4 SE. (T3) 0 TP2 orderings.
//!   null power:    --
//!   inference:     (T2) a spread of q beyond 4 SE: the cost depends on the apparatus beyond its scale, and the
//!                  dimension comparison (C12) is a comparison at one placement. (T3) a non-zero count: the abstract's
//!                  "no totally positive ordering" is false as stated, and some placement makes the flow monotone.
//! Neither part asserts: both are measurements, read in the referee check.
//! ```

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

fn permutations(n: usize) -> Vec<Vec<usize>> {
    if n == 1 {
        return vec![vec![0]];
    }
    let mut out = Vec::new();
    for p in permutations(n - 1) {
        for pos in 0..n {
            let mut q = p.clone();
            q.insert(pos, n - 1);
            out.push(q);
        }
    }
    out
}

#[test]
fn apparatus_label_placement() {
    // (T3) total positivity over orderings.
    for d in [3usize, 4] {
        let perms = permutations(d);
        for a in 0..2 {
            for b in 0..2 {
                let p = joint_probabilities(d, a, b);
                let mut count = 0;
                for r in &perms {
                    for c in &perms {
                        let m = |i: usize, j: usize| p[r[i] * d + c[j]];
                        let mut ok = true;
                        'outer: for i in 0..d {
                            for i2 in i + 1..d {
                                for j in 0..d {
                                    for j2 in j + 1..d {
                                        if m(i, j) * m(i2, j2) - m(i, j2) * m(i2, j) < -1e-15 {
                                            ok = false;
                                            break 'outer;
                                        }
                                    }
                                }
                            }
                        }
                        if ok {
                            count += 1;
                        }
                    }
                }
                println!("(T3) d = {d}, setting pair ({a},{b}): TP2 orderings {count} of {}", perms.len() * perms.len());
            }
        }
    }

    // (T2) placements at d = 3.
    let d = 3;
    let app = Apparatus { sigma: 1.0, impulse: 10.0, t_end: 2.0 };
    let pm: Vec<Vec<f64>> = vec![joint_probabilities(d, 0, 0), joint_probabilities(d, 0, 1), joint_probabilities(d, 1, 0), joint_probabilities(d, 1, 1)];
    let m = 30_000;
    let mut rng = Rng(0xA77A_C4ED);
    let zs: Vec<[f64; 2]> = (0..m)
        .map(|_| {
            let (u, v) = (rng.u(), rng.u());
            let r = (-2.0 * u.ln()).sqrt();
            [r * (6.283185307179586 * v).cos(), r * (6.283185307179586 * v).sin()]
        })
        .collect();
    let iq = quantum_bell_value(d);
    for place in permutations(d) {
        let table: Vec<Outcomes> = std::thread::scope(|s| {
            let hs: Vec<_> = zs
                .chunks(m / 10)
                .map(|c| {
                    let (pm, place, app) = (&pm, &place, &app);
                    s.spawn(move || {
                        c.iter()
                            .map(|&z| {
                                let mut o: Outcomes = [[(0, 0); 2]; 2];
                                for a in 0..2 {
                                    for b in 0..2 {
                                        o[a][b] = app.outcomes_with_placement(z, &pm[2 * a + b], d, 2000, place);
                                    }
                                }
                                o
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
        });
        let vals: Vec<f64> = table.iter().map(|o| bell_value(o, d)).collect();
        let mean = vals.iter().sum::<f64>() / m as f64;
        let sd = (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (m as f64 - 1.0)).sqrt();
        let q = vals.iter().filter(|v| (**v - 4.0).abs() < 1e-9).count() as f64 / m as f64;
        let se = (q * (1.0 - q) / m as f64).sqrt();
        println!(
            "(T2) d = 3, placement {place:?}: q = {q:.4} +/- {se:.4}, -ln q = {:.4}; <I_3> = {mean:.4} +/- {:.4} (quantum {iq:.4})",
            -q.ln(),
            sd / (m as f64).sqrt()
        );
    }
}
