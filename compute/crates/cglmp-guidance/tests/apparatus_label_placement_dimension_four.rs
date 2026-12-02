//! Referee check, continued: apparatus placement at `d = 4` (item A9 of
//! `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`). At `d = 3` (`tests/apparatus_label_placement.rs`) every placement is
//! a rotation or reflection of the cyclic label structure (`(k - l) mod 3`), so that test could only see the two
//! dihedral classes (q = 0.6559 and 0.6578, 0.7 SE apart). At `d = 4` the placements `[0,2,1,3]`, `[1,0,2,3]` and
//! `[0,1,3,2]` change which outcomes are neighbours on the axis in a way no symmetry of the cycle does.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      q_hat per placement (identity and the three above), M = 30000, same sample for all; <I_4>_hat
//!   noise(params): SE ~ 2.8e-3 in q; the paired difference has a smaller SE (same configurations)
//!   inputs:        sigma = 1, K = 10, t_end = 2, RK4 2000 steps; CGLMP settings
//!   independence:  identity placement repeats the cost test's d = 4 value (q = 0.6459 +/- 0.0012) on a new sample
//!   external:      none
//!   null:          placement-independence: |q(place) - q(identity)| < 4 SE
//!   null power:    --
//!   inference:     a difference beyond 4 SE: the cost depends on the apparatus beyond its scale, so C12's comparison
//!                  across d is at one placement and C15's "independent of the separator" holds for scale only.
//!                  <I_4> must match the quantum value 2.8962 within 4 SE at every placement (known data).
//! Measurement only; the known-data check on <I_4> asserts.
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

#[allow(dead_code)]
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
fn apparatus_label_placement_dimension_four() {
    let d = 4;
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
    let mut failures = 0;
    for place in [vec![0usize, 1, 2, 3], vec![0, 2, 1, 3], vec![1, 0, 2, 3], vec![0, 1, 3, 2]] {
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
            "d = 4, placement {place:?}: q = {q:.4} +/- {se:.4}, -ln q = {:.4}; <I_4> = {mean:.4} +/- {:.4} (quantum {iq:.4})",
            -q.ln(),
            sd / (m as f64).sqrt()
        );
        if (mean - iq).abs() > 4.0 * sd / (m as f64).sqrt() {
            failures += 1;
        }
    }
    assert_eq!(failures, 0, "<I_4> off the quantum value at some placement");
}
