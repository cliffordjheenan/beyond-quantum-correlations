//! Which setting quadruples show the nine-pattern structure, and does the
//! measure profile predict it?
//!
//! At the CHSH-optimal settings only nine of the sixteen sign patterns of
//! `(p00, p01, p10, p11)` are populated, and they are exactly the eight with
//! four-product `+1` together with the single exception `(-,-,-,+)`, which is
//! the `w = -4` class. Two accounts of this are on the table. One says the
//! structure follows from the measures of the four sets `S_ij = {p_ij = +1}`
//! being one large and three small -- at the optimal angles 0.854 against
//! 0.146 three times -- with the large set's boundary forcing a parity
//! relation on the other three. The other is that the structure is specific to
//! the optimal arrangement and the measure profile is incidental.
//!
//! The two are distinguished by scanning all quadruples and asking whether the
//! pattern structure tracks the measure profile or tracks the equilibrium
//! value.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** Born measures in [0, 1] on the grid used throughout, whose
//! first-order quadrature error on a correlator is about 0.007 at 400 points
//! per axis. A set measure is `(1 + E) / 2` for that pairing's correlator, so
//! it carries the same error and differences below 0.01 are unresolved.
//!
//! **Exact values.** `P(S_ij) = (1 - cos(a_i - b_j)) / 2` at equilibrium, so
//! the profile is fixed by the four setting differences alone and needs no
//! measurement to predict. At the optimal angles that is 0.1464, 0.1464,
//! 0.1464, 0.8536.
//!
//! **Null reading.** For structureless outcomes all sixteen patterns are
//! populated with binomial weights, so the count of populated patterns is 16
//! and the odd-parity mass is 0.5.
//!
//! **Inference.** If exactly the quadruples reaching `min w = -4` show the
//! nine-pattern structure, it is a property of that class. If instead it
//! tracks the measure profile -- appearing whenever one set is large and three
//! are small, whatever the equilibrium value -- the measure account is
//! supported. If neither predicts it, both accounts fail.
//!
//! No falsifier is declared on the shape of the result; this is a measurement
//! whose two candidate explanations make different predictions.

use bohm_chsh::*;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const N: usize = 400;
const NA: usize = 8;

#[test]
fn pattern_structure_across_all_quadruples() {
    let ang: Vec<f64> = (0..NA)
        .map(|k| k as f64 * std::f64::consts::PI / NA as f64)
        .collect();
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (N as f64);
    let mut p = vec![0.0; N * N];
    for i1 in 0..N {
        let z1 = coord(i1);
        for i2 in 0..N {
            p[i1 * N + i2] = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
        }
    }
    let pz: f64 = p.iter().sum();

    let mut maps: Vec<OutcomeMap> = Vec::new();
    for &a in &ang {
        for &b in &ang {
            let st = State {
                sigma: SIGMA,
                k: 10.0,
                c: amplitudes(Settings { a, b }),
                drive: Drive::Impulse,
            };
            maps.push(OutcomeMap::build_equivariant(
                st, HALF, N, 2.0, 1e-10, 1e-12,
            ));
        }
    }
    let idx = |i: usize, j: usize| i * NA + j;
    // Set measure per (a, b) pairing.
    let setmass: Vec<f64> = (0..NA * NA)
        .map(|k| {
            let m = &maps[k];
            let mut acc = 0.0;
            for c in 0..N * N {
                if m.a[c] * m.b[c] > 0 {
                    acc += p[c];
                }
            }
            acc / pz
        })
        .collect();

    let mut nine = 0usize;
    let mut total = 0usize;
    let mut nine_and_pr = 0usize;
    let mut pr = 0usize;
    let mut profile_hits = 0usize;
    let mut profile_and_nine = 0usize;
    let mut examples: Vec<(f64, usize, f64, [f64; 4], bool)> = Vec::new();
    for ia in 0..NA {
        for iap in 0..NA {
            if ia == iap {
                continue;
            }
            for jb in 0..NA {
                for jbp in 0..NA {
                    if jb == jbp {
                        continue;
                    }
                    total += 1;
                    let m = [
                        [&maps[idx(ia, jb)], &maps[idx(ia, jbp)]],
                        [&maps[idx(iap, jb)], &maps[idx(iap, jbp)]],
                    ];
                    let mut pat = [0.0f64; 16];
                    let mut seq = 0.0;
                    let mut odd_mass = 0.0;
                    for c in 0..N * N {
                        let q = |i: usize, j: usize| {
                            if m[i][j].a[c] * m[i][j].b[c] > 0 {
                                1usize
                            } else {
                                0
                            }
                        };
                        let (b0, b1, b2, b3) = (q(0, 0), q(0, 1), q(1, 0), q(1, 1));
                        let k = b0 * 8 + b1 * 4 + b2 * 2 + b3;
                        pat[k] += p[c];
                        let s = |x: usize| if x == 1 { 1.0 } else { -1.0 };
                        let w = s(b0) + s(b1) + s(b2) - s(b3);
                        seq += p[c] * w;
                        let parity = (b0 + b1 + b2 + b3) % 2;
                        if parity == 1 {
                            odd_mass += p[c];
                        }
                    }
                    for v in pat.iter_mut() {
                        *v /= pz;
                    }
                    seq /= pz;
                    odd_mass /= pz;
                    let populated = pat.iter().filter(|&&x| x > 1e-12).count();
                    let is_nine = populated == 9;
                    let ms = [
                        setmass[idx(ia, jb)],
                        setmass[idx(ia, jbp)],
                        setmass[idx(iap, jb)],
                        setmass[idx(iap, jbp)],
                    ];
                    let mut sorted = ms;
                    sorted.sort_by(|x, y| x.partial_cmp(y).unwrap());
                    // "one large, three small": largest above 0.7, other three below 0.3
                    let profile = sorted[3] > 0.7 && sorted[2] < 0.3;
                    if is_nine {
                        nine += 1;
                    }
                    if profile {
                        profile_hits += 1;
                    }
                    if is_nine && profile {
                        profile_and_nine += 1;
                    }
                    let has_pr = pat[0b0001] > 1e-12;
                    if has_pr {
                        pr += 1;
                    }
                    if is_nine && has_pr {
                        nine_and_pr += 1;
                    }
                    if examples.len() < 8 && (is_nine || profile) {
                        examples.push((seq.abs(), populated, odd_mass, ms, profile));
                    }
                }
            }
        }
    }
    println!("quadruples: {total}");
    println!("nine populated patterns:            {nine}");
    println!("reaching min w = -4 (PR available): {pr}");
    println!("both:                               {nine_and_pr}");
    println!("measure profile one-large-three-small: {profile_hits}");
    println!("profile and nine patterns:             {profile_and_nine}");
    println!("\nsamples (|S_eq|, populated, odd-parity mass, set measures, profile):");
    for (s, n, o, ms, pf) in &examples {
        println!(
            "  |S_eq| = {s:.4}  patterns = {n:2}  odd mass = {o:.4}  \
             measures = [{:.3} {:.3} {:.3} {:.3}]  profile = {pf}",
            ms[0], ms[1], ms[2], ms[3]
        );
    }
}
