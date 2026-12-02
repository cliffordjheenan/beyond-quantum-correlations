import Mathlib

/-!
# The cheapest setting arrangement for a Popescu-Rohrlich box

`papers/pr-box-cost`, paragraphs "The cost in closed form" and "Two values"; `claims.md` C6.

**What is taken as given, not proved here.** Under nesting (C2) and with the marginals `P(p_θ = +1) = (1 - cos θ)/2`,
the Born measure of the extremal class is the gap `q = ½[cos θ_max(3) - cos θ₄]` (paper Eq. 3, C4). Since `cos` is
even and `2π`-periodic, "the largest of the three smaller setting differences" enters only through the smallest of
the three cosines, so with Alice's settings `a₀, a₁` and Bob's `b₀, b₁`,

  `2 q = min(cos(a₀ - b₀), cos(a₀ - b₁), cos(a₁ - b₀)) - cos(a₁ - b₁)`.

This file proves the optimisation over all real settings: `2 q ≤ 8√3/9`, with equality attained, so the cost
`-ln q` is at least `ln(3√3/4)` and that value is attained.
-/

namespace Study.CheapestSettings

open Real

/-- Twice the extremal measure, as a function of the four settings (paper Eq. 3 rewritten with cosines). -/
noncomputable def gap (a₀ a₁ b₀ b₁ : ℝ) : ℝ :=
  min (min (cos (a₀ - b₀)) (cos (a₀ - b₁))) (cos (a₁ - b₀)) - cos (a₁ - b₁)

/-- If `cos x ≥ cos M` with `0 ≤ M ≤ π`, then `x`'s representative in `(-π, π]` has absolute value at most `M`. -/
lemma abs_toReal_le {x M : ℝ} (hM0 : 0 ≤ M) (h : cos M ≤ cos x) :
    |((x : Angle)).toReal| ≤ M := by
  set x' := ((x : Angle)).toReal
  have hcos : cos |x'| = cos x := by
    rw [cos_abs, ← Angle.cos_coe, Angle.coe_toReal, Angle.cos_coe]
  have hle : |x'| ≤ π := abs_le.mpr ⟨(Angle.neg_pi_lt_toReal _).le, Angle.toReal_le_pi _⟩
  by_contra hlt
  push Not at hlt
  have := cos_lt_cos_of_nonneg_of_le_pi hM0 hle hlt
  linarith

/-- Replacing three angles by their representatives in `(-π, π]` does not change `cos(p + q - r)`. -/
lemma cos_toReal_combination (p q r : ℝ) :
    cos (((p : Angle)).toReal + ((q : Angle)).toReal - ((r : Angle)).toReal) = cos (p + q - r) := by
  rw [← Angle.cos_coe, ← Angle.cos_coe (p + q - r), Angle.coe_sub, Angle.coe_add, Angle.coe_sub,
    Angle.coe_add, Angle.coe_toReal, Angle.coe_toReal, Angle.coe_toReal]

/-- The polynomial step: `4c - 4c³ ≤ 8√3/9` for `c ≥ -1`, with equality at `c = 1/√3`. -/
lemma cubic_bound {c : ℝ} (hc : -1 ≤ c) : 4 * c - 4 * c ^ 3 ≤ 8 * √3 / 9 := by
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs : 0 < √3 := by positivity
  have hpos : 0 ≤ c + 2 * √3 / 3 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg (c - √3 / 3)) hpos]

/-- **C6, the bound. Plain words:** for every choice of the four real setting angles, twice the extremal measure,
`min(cos(a₀ - b₀), cos(a₀ - b₁), cos(a₁ - b₀)) - cos(a₁ - b₁)`, is at most `8√3/9`. No hypothesis. -/
theorem gap_le (a₀ a₁ b₀ b₁ : ℝ) : gap a₀ a₁ b₀ b₁ ≤ 8 * √3 / 9 := by
  unfold gap
  set x := a₀ - b₀
  set y := a₀ - b₁
  set u := a₁ - b₀
  have hfour : a₁ - b₁ = u + y - x := by simp only [x, y, u]; ring
  set c := min (min (cos x) (cos y)) (cos u)
  have hcx : c ≤ cos x := (min_le_left _ _).trans (min_le_left _ _)
  have hcy : c ≤ cos y := (min_le_left _ _).trans (min_le_right _ _)
  have hcu : c ≤ cos u := min_le_right _ _
  have hc1 : c ≤ 1 := hcu.trans (cos_le_one _)
  have hcm1 : -1 ≤ c := by
    simp only [c, le_min_iff]; exact ⟨⟨neg_one_le_cos _, neg_one_le_cos _⟩, neg_one_le_cos _⟩
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs : 0 < √3 := by positivity
  rw [hfour]
  by_cases hhalf : c ≤ 1 / 2
  · -- Then c - cos(...) ≤ 1/2 + 1 = 3/2 < 8√3/9.
    have := neg_one_le_cos (u + y - x)
    nlinarith
  · push Not at hhalf
    set M := arccos c
    have hM0 : 0 ≤ M := arccos_nonneg c
    have hMπ : M ≤ π := arccos_le_pi c
    have hcosM : cos M = c := cos_arccos hcm1 hc1
    -- M ≤ π/3, since cos M = c > 1/2 = cos(π/3).
    have hM3 : 3 * M ≤ π := by
      by_contra h
      push Not at h
      have hlt := cos_lt_cos_of_nonneg_of_le_pi (by linarith [pi_pos]) hMπ (show π / 3 < M by linarith)
      rw [cos_pi_div_three] at hlt
      linarith
    have hx := abs_toReal_le (x := x) hM0 (by rw [hcosM]; exact hcx)
    have hy := abs_toReal_le (x := y) hM0 (by rw [hcosM]; exact hcy)
    have hu := abs_toReal_le (x := u) hM0 (by rw [hcosM]; exact hcu)
    set s := ((u : Angle)).toReal + ((y : Angle)).toReal - ((x : Angle)).toReal
    have hcs : cos s = cos (u + y - x) := cos_toReal_combination u y x
    have habs : |s| ≤ 3 * M := by
      calc |s| ≤ |((u : Angle)).toReal + ((y : Angle)).toReal| + |((x : Angle)).toReal| := abs_sub _ _
        _ ≤ |((u : Angle)).toReal| + |((y : Angle)).toReal| + |((x : Angle)).toReal| := by
          gcongr; exact abs_add_le _ _
        _ ≤ 3 * M := by linarith
    have hge : cos (3 * M) ≤ cos (u + y - x) := by
      have := cos_le_cos_of_nonneg_of_le_pi (abs_nonneg s) hM3 habs
      rwa [cos_abs, hcs] at this
    rw [cos_three_mul, hcosM] at hge
    have := cubic_bound hcm1
    linarith

/-- The setting differences of the optimum: `x = M₀`, `y = u = -M₀`, fourth `= -3M₀`, with `cos M₀ = 1/√3`. -/
theorem gap_attained :
    gap 0 (-2 * arccos (1 / √3)) (-arccos (1 / √3)) (arccos (1 / √3)) = 8 * √3 / 9 := by
  unfold gap
  set M := arccos (1 / √3)
  have hs : 0 < √3 := by positivity
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hc : cos M = 1 / √3 := by
    apply cos_arccos
    · have : 0 ≤ 1 / √3 := by positivity
      linarith
    · rw [div_le_one hs]; nlinarith
  have e1 : (0 : ℝ) - -M = M := by ring
  have e2 : (0 : ℝ) - M = -M := by ring
  have e3 : -2 * M - -M = -M := by ring
  have e4 : -2 * M - M = -(3 * M) := by ring
  rw [e1, e2, e3, e4, cos_neg, cos_neg, cos_three_mul, hc, min_self, min_self]
  field_simp
  rw [show √3 ^ 4 = (√3 ^ 2) ^ 2 by ring, h3]
  ring

/-- **C6, the cost. Plain words:** whenever the extremal measure `q = gap/2` is positive, the relative-entropy cost
`-ln q` of attaining the algebraic maximum is at least `ln(3√3/4) ≈ 0.2616` nats; and at the settings of
`gap_attained` it equals `ln(3√3/4)`. Hypothesis: `0 < gap`. -/
theorem cost_ge (a₀ a₁ b₀ b₁ : ℝ) (hq : 0 < gap a₀ a₁ b₀ b₁) :
    log (3 * √3 / 4) ≤ -log (gap a₀ a₁ b₀ b₁ / 2) := by
  have hs : 0 < √3 := by positivity
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hle : gap a₀ a₁ b₀ b₁ / 2 ≤ 4 * √3 / 9 := by have := gap_le a₀ a₁ b₀ b₁; linarith
  have key : 3 * √3 / 4 = (4 * √3 / 9)⁻¹ := by field_simp; nlinarith
  rw [key, log_inv, neg_le_neg_iff]
  exact log_le_log (by positivity) hle

theorem cost_attained :
    -log (gap 0 (-2 * arccos (1 / √3)) (-arccos (1 / √3)) (arccos (1 / √3)) / 2) = log (3 * √3 / 4) := by
  have hs : 0 < √3 := by positivity
  have h3 : √3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  rw [gap_attained, ← log_inv]
  congr 1
  field_simp
  nlinarith

end Study.CheapestSettings

#print axioms Study.CheapestSettings.gap_le
#print axioms Study.CheapestSettings.gap_attained
#print axioms Study.CheapestSettings.cost_ge
#print axioms Study.CheapestSettings.cost_attained
