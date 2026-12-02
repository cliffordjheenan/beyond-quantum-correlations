//! Referee check of three assumptions behind `papers/pr-box-cost` and `papers/guidance-order-structure`, recorded in
//! `review/2026-11-27-referee-check-of-the-four-earlier-papers.md`, items A3, A4 and A7.
//!
//! **(T1) Are the outcomes odd under reflection, or was that imposed?** `pr-box-cost`'s no-signalling-for-free (C7)
//! needs each outcome odd under `z -> -z`; the earlier outcome map was *constructed* equivariant. Derivation: for the singlet the branch `(s1, s2)` and its reflection `(-s1, -s2)` carry the same squared
//! amplitude (`sin^2(theta/2)/2` for both correlated, `cos^2(theta/2)/2` for both anticorrelated), the reflection maps
//! `G_{s1 s2}(z)` to `G_{-s1,-s2}(-z)` and each branch velocity to its negative, so `v(-z, t) = -v(z, t)` exactly, and
//! the trajectory from `-z` is the reflection of the one from `z`: outcomes are odd, not imposed. Null: a partially
//! entangled state, `|c_++|^2 != |c_--|^2`, breaks it.
//!
//! **(T4) Unequal magnets.** The nesting proof (`tests/single_crossing_in_the_coupling.rs`) uses equal impulses: the
//! diagonals are invariant only because both fields are `k t z_j / D` with the same `k`. Prediction of that mechanism
//! for `k_2 = 2.5 k_1`: the diagonals are no longer invariant (sign flips of `z_1 +/- z_2` occur), so the proof does
//! not cover this case. Whether single crossing still holds is then a measurement, reported without a prediction
//! (the earlier papers measured nesting at magnet ratios 2.5 and 6.25).
//!
//! **(T5) Read-out time.** `q` at the settings maximising the quantum CHSH value is `1/sqrt 2` (C5). The outcome is the
//! sign of the coordinate at `T`. Prediction: once the two packets on each axis are separated (`2 k T / sqrt(D(T))`
//! many widths: `9.7` at `T = 0.5`), `q` is `1/sqrt 2` at every `T`; at `T = 0.1` (separation `2.0` widths) the
//! read-out is not a measurement and `q` may differ.
//!
//! ```text
//! PRE-RUN BLOCK
//!   quantity:      (T1) r_odd = max |v(-z) + v(z)| / (k + |a z|) over random (z, t, theta); n_odd = number of sampled
//!                       configurations whose outcome pair at -z is not the negative of that at z
//!                  (T4) n_flip = trajectories whose sign of z_1 + z_2 or z_1 - z_2 changes; n_two = resolved double
//!                       crossings on a 40^2 grid over 25 angles (reported)
//!                  (T5) q_hat(T) - 1/sqrt 2 at T = 0.1, 0.5, 1, 2, 4
//!   noise(params): (T1) eps * largest exponent ~ 1e-12. (T5) SE = sqrt(q(1-q)/M), M = 40000 -> 2.3e-3
//!   inputs:        sigma = 1, k = 10; k_2 = 25 for (T4); RK4 at h = 1e-3 (T5: T/h steps)
//!   independence:  (T1) evaluation against derivation; (T5) sampling against the closed form
//!   external:      none
//!   null:          (T1) partially entangled weights (cos^2 a, sin^2 a with a = 0.3, split unequally over (++), (--)):
//!                  r_odd = O(1). (T4) none (a measurement). (T5) T = 0.1 is the regime where the prediction is off.
//!   null power:    O(1) against 1e-12
//!   inference:     (T1) r_odd > 1e-9 or n_odd > 0: oddness is not a property of the flow, C7's premise imposed.
//!                  (T4) n_flip = 0 would contradict the stated mechanism (the proof would then extend).
//!                  (T5) |q_hat - 1/sqrt 2| > 4 SE at any T >= 0.5: the cost depends on read-out time.
//! ```

use stern_gerlach_guidance::*;

const K: f64 = 10.0;

struct Rng(u64);
impl Rng {
    fn u(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        ((self.0 >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    fn normal2(&mut self) -> [f64; 2] {
        let (u, v) = (self.u(), self.u());
        let r = (-2.0 * u.ln()).sqrt();
        [r * (6.283185307179586 * v).cos(), r * (6.283185307179586 * v).sin()]
    }
}

fn final_point(field: &(dyn Fn([f64; 2], f64) -> [f64; 2] + Sync), z0: [f64; 2], t_end: f64, flips: &mut usize) -> [f64; 2] {
    let steps = ((t_end / 1e-3).round() as usize).max(100);
    let (sx, sy) = ((z0[0] + z0[1]).signum(), (z0[0] - z0[1]).signum());
    let mut flipped = false;
    let z = integrate_rk4(|z, t| field(z, t), z0, t_end, steps, |_, z| {
        if (z[0] + z[1]).signum() != sx || (z[0] - z[1]).signum() != sy {
            flipped = true;
        }
    });
    if flipped {
        *flips += 1;
    }
    z
}

#[test]
fn reflection_oddness_unequal_magnets_and_readout_time() {
    let model = Model { sigma: 1.0, k: K };
    let mut rng = Rng(0x5EED_2026_1127);

    // (T1) oddness of the field, and of the outcomes.
    let (mut r_odd, mut r_null) = (0.0f64, 0.0f64);
    for _ in 0..20000 {
        let theta = 1e-3 + 3.14 * rng.u();
        let t = 1e-3 + 1.999 * rng.u();
        let z = [40.0 * rng.u() - 20.0, 40.0 * rng.u() - 20.0];
        let v = model.velocity(z, t, theta);
        let vm = model.velocity([-z[0], -z[1]], t, theta);
        let scale = K + model.spreading_rate(t) * z[0].abs().max(z[1].abs());
        r_odd = r_odd.max(((v[0] + vm[0]).abs()).max((v[1] + vm[1]).abs()) / scale);
        let (c2, s2) = (0.3f64.cos().powi(2), 0.3f64.sin().powi(2));
        let w = |s1: f64, s2_: f64| match (s1 > 0.0, s2_ > 0.0) { (true, true) => 0.7 * s2, (false, false) => 0.3 * s2, _ => 0.5 * c2 };
        let n = model.velocity_with_weights(z, t, w);
        let nm = model.velocity_with_weights([-z[0], -z[1]], t, w);
        r_null = r_null.max(((n[0] + nm[0]).abs()).max((n[1] + nm[1]).abs()) / scale);
    }
    let mut n_odd = 0;
    let mut dummy = 0;
    for _ in 0..400 {
        let z = rng.normal2();
        let theta = 3.14 * rng.u();
        let f = |z: [f64; 2], t: f64| model.velocity(z, t, theta);
        let a = final_point(&f, z, 2.0, &mut dummy);
        let b = final_point(&f, [-z[0], -z[1]], 2.0, &mut dummy);
        if a[0].signum() != -b[0].signum() || a[1].signum() != -b[1].signum() {
            n_odd += 1;
        }
    }
    println!("(T1) max |v(-z) + v(z)| / scale = {r_odd:.3e}; null (unequal (++), (--) weights) {r_null:.3e}; outcome pairs not odd: {n_odd} of 400");

    // (T4) unequal magnets, k_2 = 2.5 k.
    let k2 = 2.5 * K;
    let mut flips = 0usize;
    let n_grid = 40;
    let ladder = 24;
    let mut n_two = 0usize;
    let mut max_cross = 0usize;
    for i in 0..n_grid {
        for j in 0..n_grid {
            let z0 = [-4.0 + 8.0 * (i as f64 + 0.37) / n_grid as f64, -4.0 + 8.0 * (j as f64 + 0.61) / n_grid as f64];
            let signs: Vec<f64> = (0..=ladder)
                .map(|m| {
                    let th = m as f64 * std::f64::consts::PI / ladder as f64;
                    let f = |z: [f64; 2], t: f64| model.velocity_unequal_magnets(z, t, th, k2);
                    let zt = final_point(&f, z0, 2.0, &mut flips);
                    (zt[0] * zt[1]).signum()
                })
                .collect();
            let changes = signs.windows(2).filter(|w| w[0] != w[1]).count();
            max_cross = max_cross.max(changes);
            if changes >= 2 {
                n_two += 1;
            }
        }
    }
    println!("(T4) k_2 = 2.5 k: trajectories with a diagonal sign change {flips} of {}; configurations with >= 2 crossings {n_two} of {}; max crossings {max_cross}",
             n_grid * n_grid * (ladder + 1), n_grid * n_grid);

    // (T5) read-out time.
    let m = 40000;
    let zs: Vec<[f64; 2]> = (0..m).map(|_| rng.normal2()).collect();
    let mut dev_fail = Vec::new();
    for &t_end in &[0.1, 0.5, 1.0, 2.0, 4.0] {
        let lo = std::f64::consts::FRAC_PI_4;
        let hi = 3.0 * std::f64::consts::FRAC_PI_4;
        let fl = |z: [f64; 2], t: f64| model.velocity(z, t, lo);
        let fh = |z: [f64; 2], t: f64| model.velocity(z, t, hi);
        let chunks: Vec<usize> = std::thread::scope(|s| {
            let hs: Vec<_> = zs.chunks(m / 10).map(|c| s.spawn(|| {
                let mut d = 0;
                c.iter().filter(|&&z| {
                    let a = final_point(&fl, z, t_end, &mut d);
                    let b = final_point(&fh, z, t_end, &mut d);
                    a[0] * a[1] < 0.0 && b[0] * b[1] > 0.0
                }).count()
            })).collect();
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let q = chunks.iter().sum::<usize>() as f64 / m as f64;
        let se = (q * (1.0 - q) / m as f64).sqrt();
        let dev = q - std::f64::consts::FRAC_1_SQRT_2;
        println!("(T5) T = {t_end}: q = {q:.5} +/- {se:.5}; q - 1/sqrt 2 = {dev:+.5} ({:+.2} SE)", dev / se);
        if t_end >= 0.5 && dev.abs() > 4.0 * se {
            dev_fail.push(t_end);
        }
    }

    assert!(r_null > 1e-2, "(T1) null blind");
    assert!(r_odd < 1e-9, "(T1) field not odd");
    assert_eq!(n_odd, 0, "(T1) outcomes not odd");
    assert!(dev_fail.is_empty(), "(T5) q depends on read-out time at {dev_fail:?}");
}
