//! The integrand on the configuration plane at the two optimal arrangements,
//! with the class masses checked against their closed forms.
//!
//! This emits the data for Figure 2 of `papers/pr-box-cost/` and verifies it.
//! On the one-parameter family with three setting differences of magnitude `M`
//! and a fourth of `3M`, the three equal differences give the same outcome
//! product, so writing `p_M` and `p_3M` for the two distinct products,
//!
//! ```text
//!     w = 3 p_M - p_3M.
//! ```
//!
//! Under nesting the set `{p_theta = +1}` shrinks as `|theta|` grows, and
//! `{p_3M = +1}` is contained in `{p_M = +1}` because `3M > M` on the family.
//! Three regions follow, and their Born measures are marginal gaps:
//!
//! ```text
//!     inside  {p_3M = +1}:        w = +2,  mass (1 + cos 3M) / 2
//!     {p_M = +1} minus that set:  w = +4,  mass (cos M - cos 3M) / 2
//!     outside {p_M = +1}:         w = -2,  mass (1 - cos M) / 2
//! ```
//!
//! The middle line is the closed form for `q`. The figure's content is the
//! comparison of the outer two masses at the two arrangements: at the
//! Tsirelson-optimal `M = pi/4` they are equal, so the intermediate classes
//! cancel in the equilibrium average and `|S_eq| = 4q`; at the cost-optimal
//! `cos M = 1/sqrt 3` they are not, and that identity fails.
//!
//! The settings used realise the four differences with an overall sign that
//! puts the extremal class at `w = -4` rather than `+4`; the labels above are
//! stated for the positive convention and the measured signs are reported as
//! they come out. Only magnitudes are compared.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** Class masses are probabilities in `[0, 1]`. At 400 points per
//! axis the first-order quadrature bias on a marginal is about 0.007, and a
//! class mass is a difference of two marginals, so differences below about
//! 0.01 are not resolved.
//!
//! **Exact values.** At `M = pi/4`: `cos M = 0.707107`, `cos 3M = -0.707107`,
//! giving masses `0.146447`, `0.707107`, `0.146447` and
//! `|S_eq| = 2 sqrt 2 = 2.828427`. At `cos M = 1/sqrt 3`, that is
//! `M = 0.955317` rad: `cos 3M = 4 cos^3 M - 3 cos M = -0.962250`, giving
//! masses `0.018875`, `0.769800`, `0.211325` and
//! `|S_eq| = 14 sqrt 3 / 9 = 2.694301`. The extremal masses are
//! `cos(pi/4) = 0.707107` and `4 sqrt 3 / 9 = 0.769800`, so the costs are
//! `(ln 2) / 2 = 0.346574` and `ln(3 sqrt 3 / 4) = 0.261624` nats.
//!
//! **Null reading.** Were the three-region structure not to hold, classes at
//! `w = 0` or at both extremes would be populated. For structureless outcomes
//! the five classes carry the binomial weights `1/16, 4/16, 6/16, 4/16, 1/16`,
//! so `P(0) = 0.375`. That is the alternative distinguished from.
//!
//! **Inference.** Agreement at both arrangements establishes that the balance
//! of the intermediate classes is a property of the Tsirelson-optimal settings
//! and not of the model, which is why the cost optimum and the correlation
//! optimum are displaced.
//!
//! Falsifier: any class mass differing from its closed form by more than 0.01,
//! any equilibrium value differing from its closed form by more than 0.03, or
//! any configuration carrying `w = 0` with Born measure above 0.01 in total.

use bohm_chsh::*;
use std::io::Write;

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

fn run(name: &str, m: f64, p: &[f64], pz: f64) -> Vec<i8> {
    // Differences: a0-b0 = -M, a0-b1 = M, a1-b0 = M, a1-b1 = 3M.
    let (a0, a1, b0, b1) = (0.0, 2.0 * m, m, -m);
    let maps = [
        [build(a0, b0), build(a0, b1)],
        [build(a1, b0), build(a1, b1)],
    ];
    let w = w_field(&maps);

    let mut mass = std::collections::BTreeMap::<i8, f64>::new();
    let mut s = 0.0;
    for (c, &wi) in w.iter().enumerate() {
        *mass.entry(wi).or_insert(0.0) += p[c] / pz;
        s += p[c] / pz * wi as f64;
    }

    let c1 = m.cos();
    let c3 = (3.0 * m).cos();
    let pred_inner = (1.0 + c3) / 2.0;
    let pred_extremal = (c1 - c3) / 2.0;
    let pred_outer = (1.0 - c1) / 2.0;
    let pred_s = 3.0 * c1 - c3;

    println!("\n== {name}: M = {m:.6} rad = {:.4} deg", m.to_degrees());
    println!("   cos M = {c1:.6}, cos 3M = {c3:.6}");
    println!("   measured classes:");
    for (k, v) in &mass {
        println!("     w = {k:+2}   mass = {v:.6}");
    }
    println!(
        "   predicted: inner {pred_inner:.6}, extremal {pred_extremal:.6}, outer {pred_outer:.6}"
    );
    println!("   |S_eq| measured {:.6}, predicted {pred_s:.6}", s.abs());
    println!(
        "   intermediate imbalance |inner - outer| predicted {:.6}",
        (pred_inner - pred_outer).abs()
    );

    // Falsifiers.
    let zero_mass = *mass.get(&0).unwrap_or(&0.0);
    assert!(
        zero_mass <= 0.01,
        "{name}: w = 0 carries mass {zero_mass:.6}"
    );
    let got = |k: i8| *mass.get(&k).unwrap_or(&0.0);
    // Magnitudes only; the run puts the extremal class at the negative sign.
    let ext = got(-4).max(got(4));
    let inner = got(2).min(got(-2));
    let outer = got(2).max(got(-2));
    for (label, g, pr) in [
        ("extremal", ext, pred_extremal),
        ("inner", inner, pred_inner.min(pred_outer)),
        ("outer", outer, pred_inner.max(pred_outer)),
    ] {
        assert!(
            (g - pr).abs() <= 0.01,
            "{name}: {label} class mass {g:.6} against predicted {pr:.6}"
        );
    }
    assert!(
        (s.abs() - pred_s).abs() <= 0.03,
        "{name}: |S_eq| {:.6} against predicted {pred_s:.6}",
        s.abs()
    );
    w
}

#[test]
fn integrand_on_the_configuration_plane() {
    let pi = std::f64::consts::PI;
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
        "grid {N} per axis on [{:.1}, {:.1}]^2, sigma = {SIGMA}",
        -HALF, HALF
    );

    let m_corr = pi / 4.0;
    let m_cost = (1.0f64 / 3.0f64.sqrt()).acos();
    let w_corr = run("correlation-optimal", m_corr, &p, pz);
    let w_cost = run("cost-optimal", m_cost, &p, pz);

    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../papers/pr-box-cost");
    for (file, w) in [("fig2-corr.txt", &w_corr), ("fig2-cost.txt", &w_cost)] {
        let path = format!("{dir}/{file}");
        let mut f = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
        writeln!(
            f,
            "# w field, {N} by {N}, z in [{}, {}], row index is z1",
            -HALF, HALF
        )
        .unwrap();
        for i in 0..N {
            let row: String = (0..N)
                .map(|j| match w[i * N + j] {
                    -4 => 'a',
                    -2 => 'b',
                    0 => 'c',
                    2 => 'd',
                    _ => 'e',
                })
                .collect();
            writeln!(f, "{row}").unwrap();
        }
        println!("wrote {path}");
    }
}
