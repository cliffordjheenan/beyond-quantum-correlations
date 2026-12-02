import Mathlib

/-!
# The algebra of the two-particle guidance flow

Symbolic checks of the identities `papers/guidance-order-structure/paper.tex` rests on, for the Stern-Gerlach model
of `claims.md` (singlet, one coordinate per particle, impulse magnet, free Gaussian branches).

Notation, as in the paper. `fp, fm > 0` are the branch Gaussians of particle 1 at a configuration, `gp, gm > 0` those
of particle 2; `Pp, Pm` are particle 1's two branch velocities. The squared amplitudes are `α2` for the two
anticorrelated branches and `β2` for the two correlated ones. Particle 1's guidance velocity is the weighted average
(paper Eq. 2)

  `v₁ = [β2 (fpgpPp + fmgmPm) + α2 (fpgmPp + fmgpPm)] / [β2 (fpgp + fmgm) + α2 (fpgm + fmgp)]`.

Claims: C19 (Möbius dependence), C20 (sign of the parametric drive), C21 (off-diagonal Jacobian, Metzler sign),
C22 (exact decoupling at `θ = π/2`).
-/

namespace Study.GuidanceAlgebra

/-- Particle 1's guidance velocity as the four-branch weighted average (paper Eq. 2). -/
noncomputable def velocity₁ (α2 β2 fp fm gp gm Pp Pm : ℝ) : ℝ :=
  (β2 * (fp * gp * Pp + fm * gm * Pm) + α2 * (fp * gm * Pp + fm * gp * Pm)) /
    (β2 * (fp * gp + fm * gm) + α2 * (fp * gm + fm * gp))

/-- **C19, plain words.** Dividing numerator and denominator by `α2 ≠ 0`, particle 1's velocity is a Möbius
function of the single scalar `τ = β2 / α2`: `v₁ = (τ A + B) / (τ C + D)` with `A = fpgpPp + fmgmPm`,
`B = fpgmPp + fmgpPm`, `C = fpgp + fmgm`, `D = fpgm + fmgp`, none of which depends on the settings
(paper Eq. 3). Hypothesis: `α2 ≠ 0`. -/
theorem velocity₁_mobius (α2 β2 fp fm gp gm Pp Pm : ℝ) (hα : α2 ≠ 0) :
    velocity₁ α2 β2 fp fm gp gm Pp Pm =
      ((β2 / α2) * (fp * gp * Pp + fm * gm * Pm) + (fp * gm * Pp + fm * gp * Pm)) /
        ((β2 / α2) * (fp * gp + fm * gm) + (fp * gm + fm * gp)) := by
  unfold velocity₁
  have h1 : β2 / α2 * (fp * gp * Pp + fm * gm * Pm) + (fp * gm * Pp + fm * gp * Pm) =
      (β2 * (fp * gp * Pp + fm * gm * Pm) + α2 * (fp * gm * Pp + fm * gp * Pm)) / α2 := by
    field_simp
  have h2 : β2 / α2 * (fp * gp + fm * gm) + (fp * gm + fm * gp) =
      (β2 * (fp * gp + fm * gm) + α2 * (fp * gm + fm * gp)) / α2 := by
    field_simp
  rw [h1, h2, div_div_div_cancel_right₀ hα]

/-- **C19, in `c = -cos θ`.** With the singlet's squared amplitudes `α2 = (1 - c)/4`, `β2 = (1 + c)/4`
(paper Eq. 4), particle 1's velocity is a ratio of two functions affine in `c`:
`v₁ = [c (A - B) + (A + B)] / [c (C - D) + (C + D)]`. No hypothesis: the factor `1/4` cancels identically. -/
theorem velocity₁_affine_ratio_in_c (c fp fm gp gm Pp Pm : ℝ) :
    velocity₁ ((1 - c) / 4) ((1 + c) / 4) fp fm gp gm Pp Pm =
      (c * ((fp * gp * Pp + fm * gm * Pm) - (fp * gm * Pp + fm * gp * Pm)) +
          ((fp * gp * Pp + fm * gm * Pm) + (fp * gm * Pp + fm * gp * Pm))) /
        (c * ((fp * gp + fm * gm) - (fp * gm + fm * gp)) + ((fp * gp + fm * gm) + (fp * gm + fm * gp))) := by
  unfold velocity₁
  rw [show ∀ x y : ℝ, (1 + c) / 4 * x + (1 - c) / 4 * y = (c * (x - y) + (x + y)) / 4 by intros; ring]
  rw [show ∀ x y : ℝ, (1 + c) / 4 * x + (1 - c) / 4 * y = (c * (x - y) + (x + y)) / 4 by intros; ring]
  rw [div_div_div_cancel_right₀ (by norm_num : (4 : ℝ) ≠ 0)]

/-- **C20, plain words.** The numerator of `∂v₁/∂τ` (paper Eq. 5): with `A, B, C, D` as in `velocity₁_mobius`,
`A D - B C = fp fm (Pp - Pm)(gp² - gm²)`. An identity of polynomials; no hypothesis. -/
theorem drive_numerator (fp fm gp gm Pp Pm : ℝ) :
    (fp * gp * Pp + fm * gm * Pm) * (fp * gm + fm * gp) -
        (fp * gm * Pp + fm * gp * Pm) * (fp * gp + fm * gm) =
      fp * fm * (Pp - Pm) * (gp ^ 2 - gm ^ 2) := by
  ring

/-- **C21, the off-diagonal numerator (paper Eq. 7).** Write `X = fp(β2 gp + α2 gm)` and `Y = fm(β2 gm + α2 gp)`, and
let `gp', gm'` be the `z₂`-derivatives of particle 2's Gaussians, `g±' = -(z₂ ∓ k t)/d · g±` (hypotheses `hp`, `hm`;
`d > 0` is the spreading variance). Then `X' Y - X Y' = fp fm (β2² - α2²) gp gm (2 k t / d)`. -/
theorem offdiagonal_numerator (α2 β2 fp fm gp gm gp' gm' z₂ k t d : ℝ)
    (hp : gp' = -(z₂ - k * t) / d * gp) (hm : gm' = -(z₂ + k * t) / d * gm) :
    (fp * (β2 * gp' + α2 * gm')) * (fm * (β2 * gm + α2 * gp)) -
        (fp * (β2 * gp + α2 * gm)) * (fm * (β2 * gm' + α2 * gp')) =
      fp * fm * (β2 ^ 2 - α2 ^ 2) * gp * gm * (2 * k * t / d) := by
  subst hp hm
  ring

/-- **C21, the trigonometric factor.** For the singlet at relative angle `θ`, `α2 = cos²(θ/2)/2` and
`β2 = sin²(θ/2)/2` (paper Eq. 1), and `β2² - α2² = -cos θ / 4`. -/
theorem amplitude_difference (θ : ℝ) :
    (Real.sin (θ / 2) ^ 2 / 2) ^ 2 - (Real.cos (θ / 2) ^ 2 / 2) ^ 2 = -Real.cos θ / 4 := by
  have hc : Real.cos (θ / 2) ^ 2 = 1 / 2 + Real.cos θ / 2 := by
    rw [Real.cos_sq (θ / 2), show 2 * (θ / 2) = θ by ring]
  have hs : Real.sin (θ / 2) ^ 2 = 1 - Real.cos (θ / 2) ^ 2 := by
    have := Real.sin_sq_add_cos_sq (θ / 2); linarith
  rw [hs, hc]
  ring

/-- **C21, plain words.** At every configuration and every `t > 0`, the off-diagonal Jacobian entry
`∂v₁/∂z₂ = (Pp - Pm)(X'Y - XY')/(X + Y)²` has the sign of `-cos θ`: negative for `cos θ > 0`, positive for
`cos θ < 0`, zero at `cos θ = 0`. Hypotheses: `fp, fm, gp, gm, k, t, d > 0`, `Pp > Pm`, and the derivative forms
`hp`, `hm`. -/
theorem offdiagonal_sign (θ fp fm gp gm gp' gm' z₂ k t d Pp Pm : ℝ)
    (hfp : 0 < fp) (hfm : 0 < fm) (hgp : 0 < gp) (hgm : 0 < gm) (hk : 0 < k) (ht : 0 < t) (hd : 0 < d)
    (hP : Pm < Pp)
    (hp : gp' = -(z₂ - k * t) / d * gp) (hm : gm' = -(z₂ + k * t) / d * gm) :
    let α2 := Real.cos (θ / 2) ^ 2 / 2
    let β2 := Real.sin (θ / 2) ^ 2 / 2
    let X := fp * (β2 * gp + α2 * gm)
    let Y := fm * (β2 * gm + α2 * gp)
    let X' := fp * (β2 * gp' + α2 * gm')
    let Y' := fm * (β2 * gm' + α2 * gp')
    (Pp - Pm) * (X' * Y - X * Y') / (X + Y) ^ 2 =
      -Real.cos θ / 4 * ((Pp - Pm) * fp * fm * gp * gm * (2 * k * t / d) / (X + Y) ^ 2) ∧
    0 < (Pp - Pm) * fp * fm * gp * gm * (2 * k * t / d) / (X + Y) ^ 2 := by
  intro α2 β2 X Y X' Y'
  refine ⟨?_, ?_⟩
  · have hnum : X' * Y - X * Y' = fp * fm * (β2 ^ 2 - α2 ^ 2) * gp * gm * (2 * k * t / d) :=
      offdiagonal_numerator α2 β2 fp fm gp gm gp' gm' z₂ k t d hp hm
    rw [hnum, show β2 ^ 2 - α2 ^ 2 = -Real.cos θ / 4 from amplitude_difference θ]
    ring
  · have hdP : 0 < Pp - Pm := sub_pos.mpr hP
    have hα : 0 ≤ α2 := by positivity
    have hβ : 0 ≤ β2 := by positivity
    have hsum : α2 + β2 = 1 / 2 := by
      have := Real.sin_sq_add_cos_sq (θ / 2); simp only [α2, β2]; linarith
    have hXY : 0 < X + Y := by
      have h1 : 0 < fp * gp + fm * gm := by positivity
      have h2 : 0 < fp * gm + fm * gp := by positivity
      have hXYe : X + Y = β2 * (fp * gp + fm * gm) + α2 * (fp * gm + fm * gp) := by simp only [X, Y]; ring
      rw [hXYe]
      rcases lt_or_eq_of_le hα with hα' | hα'
      · have := mul_pos hα' h2; have := mul_nonneg hβ h1.le; linarith
      · have hβ' : 0 < β2 := by linarith
        have := mul_pos hβ' h1; have := mul_nonneg hα h2.le; linarith
    positivity

/-- **C22, plain words.** When all four squared amplitudes are equal (`α2 = β2 ≠ 0`, which the singlet gives at
`θ = π/2`), particle 1's velocity reduces to `(fpPp + fmPm)/(fp + fm)`, which contains neither `gp` nor `gm`:
it does not depend on particle 2's coordinate. Hypotheses: `α2 ≠ 0`, `gp + gm ≠ 0`. -/
theorem decoupling (α2 fp fm gp gm Pp Pm : ℝ) (hα : α2 ≠ 0) (hg : gp + gm ≠ 0) :
    velocity₁ α2 α2 fp fm gp gm Pp Pm = (fp * Pp + fm * Pm) / (fp + fm) := by
  unfold velocity₁
  rw [show α2 * (fp * gp * Pp + fm * gm * Pm) + α2 * (fp * gm * Pp + fm * gp * Pm) =
      (α2 * (gp + gm)) * (fp * Pp + fm * Pm) by ring]
  rw [show α2 * (fp * gp + fm * gm) + α2 * (fp * gm + fm * gp) = (α2 * (gp + gm)) * (fp + fm) by ring]
  exact mul_div_mul_left _ _ (mul_ne_zero hα hg)

/-- At `θ = π/2` the singlet's squared amplitudes are equal: `cos²(π/4)/2 = sin²(π/4)/2`. -/
theorem amplitudes_equal_at_right_angle :
    Real.cos (Real.pi / 2 / 2) ^ 2 / 2 = Real.sin (Real.pi / 2 / 2) ^ 2 / 2 := by
  rw [show Real.pi / 2 / 2 = Real.pi / 4 by ring, Real.cos_pi_div_four, Real.sin_pi_div_four]

end Study.GuidanceAlgebra

#print axioms Study.GuidanceAlgebra.velocity₁_mobius
#print axioms Study.GuidanceAlgebra.velocity₁_affine_ratio_in_c
#print axioms Study.GuidanceAlgebra.drive_numerator
#print axioms Study.GuidanceAlgebra.offdiagonal_sign
#print axioms Study.GuidanceAlgebra.decoupling
#print axioms Study.GuidanceAlgebra.amplitudes_equal_at_right_angle
