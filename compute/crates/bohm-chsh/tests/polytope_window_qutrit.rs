//! The cost window at `d = 3`, and why it is one-sided where `d = 2` is not.
//!
//! `tests/polytope_window.rs` bounds the relative-entropy cost of reaching the
//! algebraic maximum at `d = 2`, from `sum P(w) = 1` and `S = sum w P(w)`
//! alone. Collins, Gisin, Linden, Massar and Popescu, Physical Review Letters
//! **88**, 040404 (2002), arXiv:quant-ph/0106024v2, generalise the integrand
//! to every dimension, and their `I_2` **is** the `w` of this crate. The window
//! therefore generalises with the value set, and nothing else, changing. That
//! is what this file computes. It needs no trajectories: the whole content is
//! a linear program over the values the integrand can take.
//!
//! # The value sets, from CGLMP
//!
//! Their reparametrisation gives `I_d(r,s,t,u) = f(r)+f(s)+f(t)+f(u)` with
//!
//! ```text
//!     f(x) = -2x/(d-1) + 1              for x >= 0,
//!     f(x) = -2x/(d-1) - (d+1)/(d-1)    for x < 0,
//!     -[d/2] <= r,s,t,u <= [(d-1)/2].
//! ```
//!
//! At `d = 2` the range is `-1 <= x <= 0`, so `f(0) = 1` and `f(-1) = -1`: two
//! values, and `I_2` takes the five **even** integers `-4` to `4`. At `d = 3`
//! the range is `-1 <= x <= 1`, so `f(0) = 1`, `f(1) = 0`, `f(-1) = -1`: three
//! values, and `I_3` takes all nine integers `-4` to `4`.
//!
//! The constraint `r+s+t+u+1 = 0 mod d` binds only local theories, where the
//! four outcomes are single numbers and the relations telescope. Where each
//! outcome may depend on both settings the telescoping fails, the constraint
//! lifts, and the maximum `4` becomes attainable.
//!
//! # The window
//!
//! With `q` the probability of the extremal class and `<I>` the equilibrium
//! value, writing `m` for the largest non-extremal value and `l` for the
//! smallest value the integrand takes:
//!
//! ```text
//!     <I> <= 4q + m(1-q)   gives   q >= (<I> - m)/(4 - m),
//!     <I> >= 4q + l(1-q)   gives   q <= (<I> - l)/(4 - l),
//! ```
//!
//! and the cost is `-ln q`, so the first bound caps the cost and the second
//! floors it.
//!
//! **The structural point.** At `d = 2` the integrand skips the odd integers,
//! so `m = 2` and the upper bound on the cost is finite. At `d = 3` the value
//! `3` is available, `m = 3`, and with `<I_3> = 2.87293 < 3` the bound
//! `q >= (<I> - 3)/1` is negative and therefore vacuous: almost all the mass
//! can sit at `3`, driving `q` toward zero and the cost without limit. **The
//! two-sided window at `d = 2` is a consequence of the integrand's parity
//! there, not a general feature.**
//!
//! # The bounded quantity, before the thresholds
//!
//! **Scale.** Costs in nats, order one. Probabilities in `[0,1]`.
//!
//! **Noise.** None. Every number here is closed-form arithmetic on rationals
//! and surds; the only error is floating point at `1e-16`.
//!
//! **Exact values.** At `d = 2`, `<I_2> = 2 sqrt 2`, `m = 2`, `l = -4`, giving
//! `q` in `[sqrt 2 - 1, (2 + sqrt 2)/4] = [0.414214, 0.853553]` and cost in
//! `[0.158346, 0.881374]`. At `d = 3`, `<I_3> = 4/(6 sqrt 3 - 9) = 2.872983`,
//! `m = 3`, `l = -4`, giving `q <= (<I_3> + 4)/8 = 0.859123` and a cost floor
//! of `0.151862` nats, with no ceiling.
//!
//! **Null reading.** If the value sets were as this file states but the
//! arithmetic wrong, the computed bounds would differ from the closed forms.
//!
//! **Inference.** A lower cost floor at `d = 3` than at `d = 2` means the
//! polytope permits a cheaper Popescu-Rohrlich box in three dimensions than in
//! two, which is the direction the anomaly of Acin, Durt, Gisin and Latorre,
//! Physical Review A **65**, 052325 (2002), points for every other measure.
//! It does not establish that any model attains it.
//!
//! Falsifier: any computed bound differing from its closed form by more than
//! `1e-12`; or the enumerated value set at either dimension differing from the
//! set stated above.

/// CGLMP's `f`, their Eq. (11).
fn f(x: i32, d: i32) -> f64 {
    let dd = (d - 1) as f64;
    if x >= 0 {
        -2.0 * x as f64 / dd + 1.0
    } else {
        -2.0 * x as f64 / dd - (d as f64 + 1.0) / dd
    }
}

/// Every value `I_d` can take when the telescoping constraint does not bind.
fn value_set(d: i32) -> Vec<f64> {
    let lo = -(d / 2);
    let hi = (d - 1) / 2;
    let mut vs = std::collections::BTreeSet::new();
    for r in lo..=hi {
        for s in lo..=hi {
            for t in lo..=hi {
                for u in lo..=hi {
                    let v = f(r, d) + f(s, d) + f(t, d) + f(u, d);
                    vs.insert((v * 1e9).round() as i64);
                }
            }
        }
    }
    vs.into_iter().map(|x| x as f64 / 1e9).collect()
}

#[test]
fn cost_window_generalises_with_the_value_set() {
    for (d, iqm, name) in [
        (2, 2.0 * 2.0f64.sqrt(), "2 sqrt 2"),
        (3, 4.0 / (6.0 * 3.0f64.sqrt() - 9.0), "4/(6 sqrt3 - 9)"),
    ] {
        let vs = value_set(d);
        let max = *vs.last().unwrap();
        let min = vs[0];
        let m = vs[vs.len() - 2]; // largest non-extremal
        println!("\n=== d = {d} ===");
        println!(
            "  value set of I_d      : {:?}",
            vs.iter()
                .map(|x| (x * 1000.0).round() / 1000.0)
                .collect::<Vec<_>>()
        );
        println!("  max {max:.6}, largest non-extremal {m:.6}, min {min:.6}");
        println!("  <I_d> = {name} = {iqm:.6}");

        let q_lo = (iqm - m) / (4.0 - m);
        let q_hi = (iqm - min) / (4.0 - min);
        println!(
            "  q >= {q_lo:.6}   {}",
            if q_lo <= 0.0 {
                "(vacuous: q >= 0 already)"
            } else {
                ""
            }
        );
        println!("  q <= {q_hi:.6}");
        if q_lo > 0.0 {
            println!("  cost in [{:.6}, {:.6}] nats", -q_hi.ln(), -q_lo.ln());
        } else {
            println!("  cost >= {:.6} nats, no ceiling", -q_hi.ln());
        }

        assert!((max - 4.0).abs() < 1e-12, "d={d}: maximum is {max}, not 4");
        if d == 2 {
            let want: Vec<f64> = vec![-4.0, -2.0, 0.0, 2.0, 4.0];
            assert_eq!(vs.len(), 5, "d=2: {} values, expected 5", vs.len());
            for (a, b) in vs.iter().zip(want.iter()) {
                assert!((a - b).abs() < 1e-9, "d=2 value set is {vs:?}");
            }
            assert!(
                (q_lo - (2.0f64.sqrt() - 1.0)).abs() < 1e-12,
                "d=2 lower q off closed form"
            );
            assert!(
                (q_hi - (2.0 + 2.0f64.sqrt()) / 4.0).abs() < 1e-12,
                "d=2 upper q off closed form"
            );
        } else {
            assert_eq!(
                vs.len(),
                9,
                "d=3: {} values, expected 9 integers -4..4",
                vs.len()
            );
            assert!(
                (m - 3.0).abs() < 1e-12,
                "d=3: largest non-extremal is {m}, not 3"
            );
            assert!(
                q_lo <= 0.0,
                "d=3: lower bound on q is {q_lo}, expected vacuous"
            );
            assert!(
                (q_hi - (iqm + 4.0) / 8.0).abs() < 1e-12,
                "d=3 upper q off closed form"
            );
        }
    }
    println!("\nthe two-sided window at d = 2 comes from the integrand skipping odd");
    println!("values there; at d = 3 the value 3 is available and the ceiling is lost");
}
