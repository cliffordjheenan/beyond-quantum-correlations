//! Universal bounds on the cost of a Popescu-Rohrlich box, and whether this
//! model saturates them.
//!
//! # The general derivation
//!
//! For any deterministic hidden-variable model whose outcomes may depend on
//! **both** settings -- written `A_{xy}(lambda)` and `B_{xy}(lambda)` in
//! `{-1, +1}` on a common `lambda` -- the integrand
//!
//! ```text
//!     w = A_0 B_0 + A_0 B_1 + A_1 B_0 - A_1 B_1
//! ```
//!
//! takes values in `{-4, -2, 0, 2, 4}`. That is arithmetic on four products of
//! signs and uses nothing further about the model.
//!
//! The restriction to setting-dependent outcomes is not decoration. If the
//! model is **local**, so that `A_x` depends on `x` alone and `B_y` on `y`
//! alone, then
//!
//! ```text
//!     p_00 p_01 p_10 p_11 = (A_0 B_0)(A_0 B_1)(A_1 B_0)(A_1 B_1)
//!                         = A_0^2 A_1^2 B_0^2 B_1^2 = +1,
//! ```
//!
//! so an even number of the four products are negative, and enumerating the
//! sixteen sign assignments leaves `w` in `{-2, +2}` only: never `0`, never
//! `+/- 4`. The extremal class is empty, `q = 0`, and the cost `-ln q`
//! diverges.
//!
//! **In a local deterministic model the cost of a Popescu-Rohrlich box is
//! infinite.** The cost is finite in the model of this crate only because the
//! outcome of each wing depends on the distant setting through the guidance
//! field. The finiteness of the number is itself the signature of the
//! nonlocality, not merely a consequence of it. The enumeration is checked
//! below rather than asserted.
//!
//! Writing `q` for the equilibrium
//! measure of the extremal class and `S` for the equilibrium correlation,
//! `S = sum_w w P(w)` with `sum_w P(w) = 1`, and two elementary bounds follow:
//!
//! ```text
//!     S <= 4q + 2(1 - q) = 2 + 2q     hence  q >= (S - 2) / 2
//!     S >= 4q - 4(1 - q) = 8q - 4     hence  q <= (S + 4) / 8
//! ```
//!
//! The first is saturated when all non-extremal mass sits at `w = 2`, the
//! second when it all sits at `w = -4`, that is when the field is two-valued.
//!
//! **The lower bound is not new, and is Pironio's.** S. Pironio, "Violations of
//! Bell inequalities as lower bounds on the communication cost of non-local
//! correlations," arXiv:quant-ph/0304176 (2003), Proposition 4: "`C(p) = 1/2
//! B(p) - 1` bits of communication are necessary and sufficient to simulate
//! probabilities `p` that violate the CHSH inequality and satisfy the
//! no-signalling condition." That is the same function of the CHSH value as
//! `q >= (S - 2)/2`, and it comes from the same linear program over the local
//! polytope -- his `max{(B_j - B_0)/c_j} = (4 - 2)/1 = 2`, ours
//! `S <= 4q + 2(1 - q)`. His quantity is an average communication in bits and
//! his statement is an equality; ours is a lower bound on a Born measure. The
//! function is identical.
//!
//! No counterpart to the **upper** bound `q <= (S + 4)/8` was found in that
//! paper or in the surveys searched. What this file contributes, beyond the
//! upper bound, is the reading of `-ln q` as a relative entropy rather than a
//! communication cost.
//! Since the minimum relative entropy at which the algebraic maximum is
//! attained is `-ln q`, at the Tsirelson value `S = 2 sqrt 2` this gives
//!
//! ```text
//!     -ln((2 + sqrt 2)/4) <= cost <= ln(1 + sqrt 2)
//!     0.158346          <= cost <= 0.881374  nats
//! ```
//!
//! for every deterministic hidden-variable model reproducing that value at
//! equilibrium. The polytope half of this is elementary and standard; what is
//! not standard is reading `-ln q` as a relative entropy and therefore reading
//! the polytope as an information constraint.
//!
//! # Prior art, checked before this framing was built on
//!
//! Reading `-ln q` as an information cost invites the framing that a finite
//! cost measures nonlocality. That neighbourhood is occupied, and the
//! occupants were looked up rather than assumed absent.
//!
//! **Communication as a measure.** B. F. Toner and D. Bacon, "The
//! Communication Cost of Simulating Bell Correlations," Physical Review
//! Letters 91, 187904 (2003), doi:10.1103/PhysRevLett.91.187904,
//! arXiv:quant-ph/0304076v3: one classical bit added to local hidden
//! variables exactly simulates all local projective measurements on a
//! maximally entangled pair. Read scope: abstract and secondary summary only.
//!
//! **Relative entropy as a measure.** The *relative entropy of nonlocality*
//! is already defined, as the minimum Kullback-Leibler distance from a
//! nonlocal behaviour to the set of local behaviours, by analogy with the
//! relative entropy of entanglement. See A. A. Methot and V. Scarani,
//! "An anomaly of non-locality," Quantum Information and Computation 7,
//! 157--170 (2007), arXiv:quant-ph/0601210v1, and J. I. de Vicente, "On
//! nonlocality as a resource theory and nonlocality measures," Journal of
//! Physics A 47, 424017 (2014), doi:10.1088/1751-8113/47/42/424017,
//! arXiv:1401.6941v3. Read scope: search-result summaries only; not read.
//! Recorded as a wall in `prior-art/relative-entropy-of-nonlocality.md`.
//!
//! **How the quantity here differs.** Theirs is a minimum Kullback-Leibler
//! distance on the space of behaviours `P(ab|xy)`, taken to the nearest point
//! of the local polytope. Ours is a minimum Kullback-Leibler distance on the
//! space of distributions over hidden configurations, taken to the Born
//! distribution specifically, with the reference fixed by the dynamics rather
//! than chosen as a nearest point. Different space, different reference,
//! different question -- but close enough that the distinction is stated
//! rather than left implicit.
//!
//! **An apparent tension that resolves.** Under their measure a
//! Popescu-Rohrlich box lies a finite distance from the local set; under the
//! corollary above, a local deterministic model reaches one only at infinite
//! cost. Both hold. Their local set contains stochastic behaviours, mixtures
//! over deterministic strategies, and a mixture can be close in relative
//! entropy to a box; reweighting the hidden-variable distribution of a single
//! deterministic model cannot, because reweighting creates no support where a
//! set has measure zero.
//!
//! **What this means for the divergence corollary.** The enumeration giving
//! `w` in `{-2, +2}` for local models is the standard derivation of the
//! Clauser-Horne-Shimony-Holt inequality and is not new here; local
//! deterministic assignments are the vertices of the local polytope. What is
//! this directory's is only the reading of `-ln q` as a relative entropy, so
//! that an empty extremal class appears as divergent cost rather than as a
//! violated inequality. That is a reframing of a standard fact, and it is
//! written up as one.
//!
//! # What this file measures
//!
//! Whether this model's `(S, q)` pairs lie inside the window, and how much
//! slack they leave. Under the three-region structure of the one-parameter
//! family, with three setting differences `M` and a fourth `3M`, both slacks
//! have closed forms. With `q = (cos M - cos 3M)/2` and
//! `S = 3 cos M - cos 3M`:
//!
//! ```text
//!     slack_low  = q - (S - 2)/2   = 1 - cos M
//!     slack_high = (S + 4)/8 - q   = (4 - cos M + 3 cos 3M) / 8
//! ```
//!
//! `slack_low = 1 - cos M` is twice the Born measure of the outer class, which
//! is what the model pays for populating `w = -2` where the lower bound would
//! put that mass at `w = +2`. It is strictly positive for `M > 0`.
//!
//! Reducing `slack_high` with `cos 3M = 4c^3 - 3c` for `c = cos M`:
//! `4 - c + 3(4c^3 - 3c) = 12c^3 - 10c + 4 = 2(6c^3 - 5c + 2)`, so
//! `slack_high = (6c^3 - 5c + 2)/4`. It vanishes only where that cubic does.
//! The cubic has no root in `[0, 1]`: its derivative vanishes at
//! `c = sqrt(5/18) = 0.527046`, where it takes the value `0.243`, its minimum
//! on the interval, and it is positive at both endpoints. So the upper bound
//! is **never** saturated on this family, and the closest approach is
//! `slack_high = 0.243.../4 = 0.060763` at `cos M = 0.527046`, that is
//! `M = 58.194` degrees.
//!
//! An earlier version of this file divided by 8 rather than 4 at that last
//! step and reported the minimum as `0.030375`. The falsifiers were stated on
//! the unreduced form and were unaffected; the error was confined to a printed
//! diagnostic and is recorded here rather than silently corrected.
//!
//! That is the substantive finding: saturation of the upper bound requires a
//! two-valued `w`-field, and this model's field takes three values, so the
//! nesting structure that makes the closed form possible is also what keeps
//! the model away from the cheapest correlation the polytope permits.
//!
//! # The bounded quantities, before the thresholds
//!
//! **Scale.** `q` and `S` are measured on a grid of 400 points per axis, where
//! the first-order quadrature bias on a single correlator is about 0.007. A
//! four-term combination therefore resolves to about 0.03 and `q`, a
//! difference of two marginals, to about 0.01. Slacks below about 0.01 are not
//! resolved, and a violation smaller than that is quadrature rather than a
//! breach.
//!
//! **Exact values.** The window at the Tsirelson value is
//! `[0.158346, 0.881374]` nats. The closed forms for the slacks are above.
//! At `M = pi/4`: `slack_low = 0.292893`, `slack_high = 0.146447`. At
//! `cos M = 1/sqrt 3`: `slack_low = 0.422650`, `slack_high = 0.066987`.
//!
//! **Null reading.** A violation of either bound. The bounds are derived from
//! `sum_w P(w) = 1` alone, so a genuine violation beyond quadrature would mean
//! the measured class masses do not sum to one, that is that the outcome maps
//! or the quadrature are wrong -- it would be a defect report, not a physical
//! result.
//!
//! **Inference.** Agreement establishes that the model sits inside a window
//! every deterministic hidden-variable model must occupy, and that it does not
//! reach either edge. The size of the gap at the upper edge is then a measure
//! of what the three-class structure costs relative to the polytope optimum.
//!
//! Falsifier: any measured `q` outside `[(S-2)/2, (S+4)/8]` by more than 0.01,
//! or any measured slack differing from its closed form by more than 0.02.

use bohm_chsh::*;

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

#[test]
fn model_sits_inside_the_polytope_window_without_reaching_its_edges() {
    let pi = std::f64::consts::PI;
    println!("universal window at S = 2 sqrt 2:");
    let lo_cost = -((2.0 + 2.0f64.sqrt()) / 4.0).ln();
    let hi_cost = (1.0 + 2.0f64.sqrt()).ln();
    println!(
        "  q in [{:.6}, {:.6}]",
        2.0f64.sqrt() - 1.0,
        (2.0 + 2.0f64.sqrt()) / 4.0
    );
    println!("  cost in [{lo_cost:.6}, {hi_cost:.6}] nats");
    println!("  upper cost is ln(1 + sqrt 2), lower is -ln((2 + sqrt 2)/4)\n");

    let coord = |i: usize| -HALF + 2.0 * HALF * (i as f64 + 0.5) / (N as f64);
    let mut p = vec![0.0; N * N];
    for i in 0..N {
        let z1 = coord(i);
        for j in 0..N {
            p[i * N + j] = (-(z1 * z1 + coord(j).powi(2)) / (2.0 * SIGMA * SIGMA)).exp();
        }
    }
    let pz: f64 = p.iter().sum();

    println!("     M(deg)      |S|         q      slack_lo   (closed)   slack_hi   (closed)");
    let mut worst_viol = 0.0f64;
    let mut worst_form = 0.0f64;
    let mut min_hi = (f64::INFINITY, 0.0);
    for step in 0..11 {
        let m = 0.35 + step as f64 * (pi / 3.0 - 0.35) / 10.0;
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
        let s_abs = s.abs();
        let ext = *mass.keys().min().unwrap().min(mass.keys().max().unwrap());
        let q = *mass.get(&if s < 0.0 { -4 } else { 4 }).unwrap_or(&0.0);
        let _ = ext;
        let lo = (s_abs - 2.0) / 2.0;
        let hi = (s_abs + 4.0) / 8.0;
        let (sl, sh) = (q - lo, hi - q);
        let (sl_f, sh_f) = (1.0 - m.cos(), (4.0 - m.cos() + 3.0 * (3.0 * m).cos()) / 8.0);
        println!(
            "  {:8.4} {s_abs:9.6} {q:9.6}  {sl:9.6} {sl_f:9.6}  {sh:9.6} {sh_f:9.6}",
            m.to_degrees()
        );
        worst_viol = worst_viol.max((-sl).max(-sh));
        worst_form = worst_form.max((sl - sl_f).abs().max((sh - sh_f).abs()));
        if sh_f < min_hi.0 {
            min_hi = (sh_f, m);
        }
    }
    // Local models: enumerate all sixteen sign assignments and confirm that
    // w is confined to {-2, +2}, so that q = 0 and the cost diverges.
    let mut local_w = std::collections::BTreeSet::new();
    for bits in 0..16u8 {
        let s_of = |k: u8| if bits >> k & 1 == 1 { 1i32 } else { -1 };
        let (a0, a1, b0, b1) = (s_of(0), s_of(1), s_of(2), s_of(3));
        local_w.insert(a0 * b0 + a0 * b1 + a1 * b0 - a1 * b1);
    }
    println!("\nlocal deterministic models: w over all 16 sign assignments = {local_w:?}");
    println!("  extremal class empty, q = 0, cost = -ln q diverges");
    assert_eq!(
        local_w.iter().copied().collect::<Vec<i32>>(),
        vec![-2, 2],
        "local enumeration did not give w in {{-2, +2}}"
    );

    let c_star = (5.0f64 / 18.0).sqrt();
    println!("\nworst violation of either bound      : {worst_viol:+.6}   (falsifier > 0.01)");
    println!("worst departure from the closed forms: {worst_form:.6}   (falsifier > 0.02)");
    println!(
        "closed-form minimum of slack_high    : {:.6} at cos M = {c_star:.6}, M = {:.3} deg",
        (6.0 * c_star.powi(3) - 5.0 * c_star + 2.0) / 4.0,
        c_star.acos().to_degrees()
    );
    println!("the upper bound is therefore never saturated on this family");
    assert!(
        worst_viol <= 0.01,
        "polytope bound violated by {worst_viol:.6}"
    );
    assert!(
        worst_form <= 0.02,
        "slack departs from closed form by {worst_form:.6}"
    );
}
