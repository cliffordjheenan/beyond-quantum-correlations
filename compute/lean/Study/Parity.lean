import Mathlib

/-!
# The parity lemma: conditioning on the extremal class leaves each marginal at one half

`papers/pr-box-cost`, paragraph "The cost in closed form", last sentences; `claims.md` C7.

The paper's argument: at maximal entanglement the Born density is even under the reflection `z ↦ -z` of the
configuration plane, and each wing's outcome is odd under it, so each product of two outcomes, hence the integrand
`w`, is even; conditioning the Born distribution on the extremal class `{w = -4}` then leaves every outcome at `+1`
with probability exactly one half, so the correlation is no-signalling at no further cost.

This file proves the measure-theoretic part, abstractly. **The physical premises are hypotheses, not proved here:**
that the reflection preserves the Born measure (`hR`, C25, maximal entanglement) and that it negates each outcome
(`hA`, the outcome map's oddness under reflection; in `pr-box-cost` the outcome map is built equivariant).
-/

namespace Study.Parity

open MeasureTheory

variable {Ω : Type*} [MeasurableSpace Ω]

omit [MeasurableSpace Ω] in
/-- **Products of odd outcomes are even. Plain words:** if a map `R` negates two `±1`-valued outcomes `A` and `B`
(`A (R z) = -A z`, `B (R z) = -B z`), it leaves their product unchanged. -/
theorem product_even (R : Ω → Ω) (A B : Ω → ℤ) (hA : ∀ z, A (R z) = -A z) (hB : ∀ z, B (R z) = -B z) (z : Ω) :
    A (R z) * B (R z) = A z * B z := by
  rw [hA, hB]; ring

/-- **C7, plain words.** Let `μ` be a measure (the Born distribution of initial configurations), `R` a measurable map
preserving it (the reflection, hypothesis `hR`), `A` a `±1`-valued outcome negated by `R` (hypothesis `hA`), and `E` a
measurable set with `R⁻¹(E) = E` (the extremal class, invariant because it is defined through products of outcomes:
`product_even`). Then the part of `E` where `A = +1` and the part where `A = -1` have equal measure. -/
theorem halves_equal (μ : Measure Ω) (R : Ω → Ω) (hR : MeasurePreserving R μ μ) (A : Ω → ℤ) (hAm : Measurable A)
    (hA : ∀ z, A (R z) = -A z) (E : Set Ω) (hE : MeasurableSet E) (hRE : R ⁻¹' E = E) :
    μ (E ∩ A ⁻¹' {1}) = μ (E ∩ A ⁻¹' {-1}) := by
  have hpre : R ⁻¹' (E ∩ A ⁻¹' {1}) = E ∩ A ⁻¹' {-1} := by
    ext z
    simp only [Set.mem_inter_iff, Set.mem_preimage, Set.mem_singleton_iff]
    rw [← Set.mem_preimage (f := R) (s := E), hRE, hA]
    constructor
    · rintro ⟨h1, h2⟩; exact ⟨h1, by linarith⟩
    · rintro ⟨h1, h2⟩; exact ⟨h1, by linarith⟩
  rw [← hpre, hR.measure_preimage (hE.inter (hAm (measurableSet_singleton 1))).nullMeasurableSet]

/-- **C7, the marginal. Plain words:** under the hypotheses of `halves_equal`, if moreover `A` takes only the values
`±1` on `E` (hypothesis `hpm`) and `E` has finite measure, then the Born distribution conditioned on `E` gives
`A = +1` with probability exactly one half: `μ (E ∩ {A = 1}) = μ E / 2`. -/
theorem conditional_marginal_half (μ : Measure Ω) (R : Ω → Ω) (hR : MeasurePreserving R μ μ) (A : Ω → ℤ)
    (hAm : Measurable A) (hA : ∀ z, A (R z) = -A z) (E : Set Ω) (hE : MeasurableSet E) (hRE : R ⁻¹' E = E)
    (hpm : ∀ z ∈ E, A z = 1 ∨ A z = -1) :
    μ (E ∩ A ⁻¹' {1}) = μ E / 2 := by
  have hsplit : μ E = μ (E ∩ A ⁻¹' {1}) + μ (E ∩ A ⁻¹' {-1}) := by
    rw [← measure_union _ (hE.inter (hAm (measurableSet_singleton _)))]
    · congr 1
      ext z
      simp only [Set.mem_union, Set.mem_inter_iff, Set.mem_preimage, Set.mem_singleton_iff]
      constructor
      · intro hz; rcases hpm z hz with h | h
        · exact Or.inl ⟨hz, h⟩
        · exact Or.inr ⟨hz, h⟩
      · rintro (⟨hz, _⟩ | ⟨hz, _⟩) <;> exact hz
    · rw [Set.disjoint_left]
      rintro z ⟨_, h1⟩ ⟨_, h2⟩
      simp only [Set.mem_preimage, Set.mem_singleton_iff] at h1 h2
      rw [h1] at h2; norm_num at h2
  rw [hsplit, ← halves_equal μ R hR A hAm hA E hE hRE, ← two_mul]
  exact (ENNReal.eq_div_iff two_ne_zero ENNReal.ofNat_ne_top).mpr rfl

end Study.Parity

#print axioms Study.Parity.product_even
#print axioms Study.Parity.halves_equal
#print axioms Study.Parity.conditional_marginal_half
