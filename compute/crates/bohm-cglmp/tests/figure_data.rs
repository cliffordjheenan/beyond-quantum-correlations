//! Emits the figure data for `papers/cost-across-dimension`.
//!
//! Writes CSV next to the paper so the figures are built from measured output
//! rather than from numbers retyped out of a journal. Every value here is
//! produced by the same code paths the result tests use.
//!
//! # What is emitted
//!
//! **`fig1a-classes-d<N>.csv`** -- the class distribution of `I_d` at maximal
//! entanglement and CGLMP's settings, for `d = 2, 3, 4`. Columns: the value of
//! `I_d` and its Born measure. The `d = 2` histogram has not been emitted
//! before; the other two reproduce `tests/extremal_class_qutrit.rs` and
//! `tests/dimension_four.rs`.
//!
//! **`fig1b-cost-vs-dimension.csv`** -- dimension, `q`, first term, second
//! term, total, polytope floor.
//!
//! **`fig2-cost-vs-influence-d<N>.csv`** -- the Schmidt parameter, the total
//! cost, and the influence norm, for `d = 3` and `d = 4`.
//!
//! # This file measures nothing new and declares no falsifier
//!
//! It is a serialiser. Its only assertion is that the values it writes agree
//! with the ones already measured: `q` at `d = 3` must come back
//! `0.654885` and at `d = 4` `0.641081`, to `1e-5`, or the emitted data and the
//! reported results have diverged and the figures would show something the
//! paper does not claim.

use bohm_cglmp::*;
use std::io::Write;

const SIGMA: f64 = 1.0;
const HALF: f64 = 5.0;
const KDRIVE: f64 = 10.0;
const T_END: f64 = 2.0;
const RTOL: f64 = 1e-10;
const ATOL: f64 = 1e-12;
const MAX_IT: usize = 20000;
const OUT: &str = "../../../papers/cost-across-dimension";

fn maps(d: usize, lam: &[f64], n: usize) -> Vec<Vec<(usize, usize)>> {
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);
    optimal_phis()
        .iter()
        .map(|&phi| {
            let st = State::schmidt(SIGMA, KDRIVE, d, phi, lam);
            let mut v = Vec::with_capacity(n * n);
            for i1 in 0..n {
                let z1 = coord(i1);
                for i2 in 0..n {
                    let (f1, f2) = st.integrate_to(z1, coord(i2), T_END, RTOL, ATOL);
                    v.push((st.outcome(f1, T_END), st.outcome(f2, T_END)));
                }
            }
            v
        })
        .collect()
}

/// `(class histogram keyed by 3*I_d, q, first, second)`.
fn measure(d: usize, lam: &[f64], n: usize)
    -> (std::collections::BTreeMap<i64, f64>, f64, f64, Option<f64>) {
    let m = maps(d, lam, n);
    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (n as f64);
    let mut hist = std::collections::BTreeMap::<i64, f64>::new();
    let mut classes = std::collections::BTreeMap::<Vec<usize>, f64>::new();
    let (mut qmass, mut total) = (0.0, 0.0);
    for i1 in 0..n {
        let z1 = coord(i1);
        for i2 in 0..n {
            let c = i1 * n + i2;
            let p = (-(z1 * z1 + coord(i2).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
            total += p;
            let out = [[m[0][c], m[1][c]], [m[2][c], m[3][c]]];
            let v = i_d_pointwise(out, d);
            *hist.entry((v * 3.0).round() as i64).or_insert(0.0) += p;
            if (v - 4.0).abs() < 1e-9 {
                qmass += p;
                let key = vec![out[0][0].0, out[0][1].0, out[1][0].0, out[1][1].0];
                *classes.entry(key).or_insert(0.0) += p;
            }
        }
    }
    for v in hist.values_mut() { *v /= total; }
    let q = qmass / total;
    let second = if classes.is_empty() { None } else {
        let mass: Vec<f64> = classes.values().map(|v| v / qmass).collect();
        let g: Vec<Vec<f64>> = classes.keys().map(|pat| {
            let (a11,a12,a21,a22)=(pat[0],pat[1],pat[2],pat[3]);
            let (b11,b12,b22)=(a11,a12,a22);
            let b21=(a21+1)%d;
            let ind=|x:usize,k:usize| if x==k {1.0} else {0.0};
            let mut v=Vec::new();
            for k in 0..d-1 {
                v.push(ind(a11,k)-ind(a12,k));
                v.push(ind(a21,k)-ind(a22,k));
                v.push(ind(b11,k)-ind(b21,k));
                v.push(ind(b12,k)-ind(b22,k));
            }
            v
        }).collect();
        min_kl_no_signalling(&mass, &g, MAX_IT).map(|(v,_)| v)
    };
    (hist, q, -q.ln(), second)
}

fn influence(d: usize, lam: &[f64], t: f64) -> f64 {
    let phi = optimal_phis()[0];
    let st = State::schmidt(SIGMA, KDRIVE, d, phi, lam);
    let m = 60usize;
    let span = 3.0 * st.spread(t).sqrt() + (d as f64 - 1.0) / 2.0 * KDRIVE * t;
    let coord = |i: usize| -span + 2.0 * span * (i as f64 + 0.5) / (m as f64);
    let (mut acc, mut w) = (0.0, 0.0);
    for i1 in 0..m {
        let z1 = coord(i1);
        for i2 in 0..m {
            let z2 = coord(i2);
            let (vp, _) = st.velocity(z1, z2 + 1e-4, t);
            let (vm, _) = st.velocity(z1, z2 - 1e-4, t);
            let dd = (vp - vm) / 2e-4;
            if dd.abs() < 1e-6 { continue; }
            let g = st.density(z1, z2, t);
            acc += g * dd.abs(); w += g;
        }
    }
    if w > 0.0 { acc / w } else { 0.0 }
}

#[test]
fn emit_figure_data() {
    std::fs::create_dir_all(OUT).ok();
    let floors = [(2usize, 0.158347f64), (3, 0.151850), (4, f64::NAN)];

    let mut b = std::fs::File::create(format!("{OUT}/fig1b-cost-vs-dimension.csv")).unwrap();
    writeln!(b, "d,q,first,second,total,polytope_floor").unwrap();
    for (d, floor) in floors {
        let lam = vec![1.0; d];
        let n = if d == 4 { 250 } else { 400 };
        let (hist, q, first, second) = measure(d, &lam, n);
        let mut f = std::fs::File::create(format!("{OUT}/fig1a-classes-d{d}.csv")).unwrap();
        writeln!(f, "I_d,born_measure").unwrap();
        for (k3, mass) in &hist {
            writeln!(f, "{:.6},{:.9}", *k3 as f64 / 3.0, mass).unwrap();
        }
        let s = second.unwrap_or(f64::NAN);
        writeln!(b, "{d},{q:.9},{first:.6},{s:.6},{:.6},{floor:.6}", first + s).unwrap();
        println!("d = {d}, N = {n}: q = {q:.9}, first {first:.6}, second {s:.6}, total {:.6}, classes {}",
                 first + s, hist.len());
        if d == 3 { assert!((q - 0.654885).abs() <= 1e-5, "d=3 q drifted: {q:.9}"); }
        if d == 4 { assert!((q - 0.641081).abs() <= 1e-5, "d=4 q drifted: {q:.9}"); }
    }

    for (d, gammas) in [
        (3usize, vec![0.60f64, 0.70, 0.79, 0.87, 0.91, 1.00, 1.15]),
        (4, vec![0.65, 0.77, 0.83, 0.87, 0.91, 1.00, 1.06]),
    ] {
        let mut f = std::fs::File::create(format!("{OUT}/fig2-cost-vs-influence-d{d}.csv")).unwrap();
        writeln!(f, "gamma,total_cost,influence").unwrap();
        println!("--- d = {d} ---");
        for g in gammas {
            let lam = if d == 3 { vec![1.0, g, 1.0] } else { vec![1.0, g, g, 1.0] };
            let (_, _, first, second) = measure(d, &lam, 200);
            let tot = first + second.unwrap_or(f64::NAN);
            let inf = influence(d, &lam, 0.02);
            writeln!(f, "{g:.4},{tot:.6},{inf:.6}").unwrap();
            println!("  gamma {g:.2}  cost {tot:.6}  influence {inf:.6}");
        }
    }
    println!("\nwritten to {OUT}");
}
