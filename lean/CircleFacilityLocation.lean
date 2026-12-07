import Mathlib

/-!
Algebraic components of the circle certificates. The Bernstein tree, cycle LPs,
and folded-cell enumerations are checked separately by the exact checkers.
-/

namespace CircleFacilityLocation

open Finset Filter Topology Polynomial

noncomputable section

/-- Cumulative probability that the fair choice of rank 7 or 9 falls in
a prefix of empirical mass x, for fifteen independent slots. -/
def cutCDF (x : ℝ) : ℝ :=
  (∑ k ∈ range 16, ((if 7 ≤ k then 1 else 0) + (if 9 ≤ k then 1 else 0) : ℝ) *
    (Nat.choose 15 k : ℝ) * x ^ k * (1 - x) ^ (15 - k)) / 2

/-- The power basis gives a compact certificate for differentiating the CDF. -/
def doubledCDF : ℝ[X] :=
  6435 * X^7 - 45045 * X^8 + 145145 * X^9 - 279279 * X^10 +
  348075 * X^11 - 285285 * X^12 + 148995 * X^13 - 45045 * X^14 + 6006 * X^15

set_option maxRecDepth 8000 in
theorem cdf_power_basis (x : ℝ) : cutCDF x = doubledCDF.eval x / 2 := by
  norm_num [cutCDF, doubledCDF, sum_range_succ, Nat.choose]
  ring

theorem cdf_reflection (x : ℝ) : cutCDF (1-x) = 1-cutCDF x := by
  rw [cdf_power_basis, cdf_power_basis]
  simp [doubledCDF]
  ring

theorem cdf_derivative (x : ℝ) : HasDerivAt cutCDF
    (45045 / 2 * x^6 * (1-x)^6 * ((1-x)^2 + x^2)) x := by
  rw [show cutCDF = (fun u => doubledCDF.eval u / 2) from funext cdf_power_basis]
  have h : doubledCDF.derivative.eval x / 2 =
      45045 / 2 * x^6 * (1-x)^6 * ((1-x)^2 + x^2) := by
    norm_num [doubledCDF, derivative_mul, derivative_X_pow]
    ring
  rw [← h]
  exact (doubledCDF.hasDerivAt x).div_const 2

theorem cdf_monotone : Monotone cutCDF := by
  apply monotone_of_hasDerivAt_nonneg cdf_derivative
  intro x
  positivity

/-- Weight of a consecutive interval in the ordered prefix distribution. -/
def rankWeight (a b : ℝ) : ℝ := cutCDF b - cutCDF a

theorem rankWeight_nonneg {a b : ℝ} (h : a ≤ b) : 0 ≤ rankWeight a b :=
  sub_nonneg.mpr (cdf_monotone h)

theorem rankWeight_reflection (a b : ℝ) : rankWeight (1-b) (1-a) = rankWeight a b := by
  unfold rankWeight
  rw [cdf_reflection, cdf_reflection]
  ring

theorem rankWeight_total (n : ℕ) (hn : 0 < n) :
    ∑ j ∈ range n, rankWeight (j / (n : ℝ)) ((j+1 : ℕ) / (n : ℝ)) = 1 := by
  unfold rankWeight
  rw [Finset.sum_range_sub (fun j : ℕ => cutCDF (j / (n : ℝ)))]
  have hn' : (n : ℝ) ≠ 0 := by positivity
  norm_num [hn', cdf_power_basis, doubledCDF]

/-- Averaging nonnegative coefficient slacks preserves the welfare bound,
including when the comparator cost vanishes. -/
theorem convex_bound {ι : Type*} (s : Finset ι) (p c b : ι → ℝ) (r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, c i ≤ r * b i) :
    ∑ i ∈ s, p i * c i ≤ r * ∑ i ∈ s, p i * b i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    simpa only [mul_left_comm] using mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

/-- For either direction of motion away from truth, the moving selector
contributes p and the probability derivative lies between -p and p. -/
theorem outward_derivative {ι : Type*} (s : Finset ι) (w g delta : ι → ℝ) (p : ℝ)
    (hp : p = ∑ i ∈ s, w i * g i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, |delta i| ≤ g i) :
    0 ≤ p + ∑ i ∈ s, w i * delta i ∧ 0 ≤ p - ∑ i ∈ s, w i * delta i := by
  have lo : ∑ i ∈ s, -(w i * g i) ≤ ∑ i ∈ s, w i * delta i := by
    apply sum_le_sum
    intro i hi
    simpa only [mul_neg] using mul_le_mul_of_nonneg_left (abs_le.mp (h i hi)).1 (hw i hi)
  have hi : ∑ i ∈ s, w i * delta i ≤ ∑ i ∈ s, w i * g i :=
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (abs_le.mp (h i hi)).2 (hw i hi)
  rw [sum_neg_distrib, ← hp] at lo
  rw [← hp] at hi
  constructor <;> linarith

theorem certified_comparisons :
    (11/8 : ℝ) < 6891/5000 ∧ (6891/5000 : ℝ) < 887432267657/635627275767 ∧
    (887432267657/635627275767 : ℝ) < 7/5 ∧ (11/8 : ℝ) < 3/2 ∧
    (108915743224029465417038484545972587 / 10^35 : ℝ) <
      21784962455/19999999792 := by norm_num

/-- Folded membership after gap i for the three agents other than the comparator. -/
private def member4 (cell : Fin 8) (i : Fin 4) (agent : ℕ) : Bool :=
  let side := cell.val.testBit (2-agent)
  if agent < i.val then side else !side

private def count4 (f : ℕ → Bool) : ℤ := ((List.range 3).countP f : ℕ)

private def prefix4 (k : ℤ) : ℤ := (if 2 ≤ k then 1 else 0) + (if 3 ≤ k then 1 else 0)

/-- Four times the ordered mismatch count for a measuring gap and a starting gap. -/
private def mismatch4 (c : Fin 8) (i j : Fin 4) : ℤ :=
  let p := count4 (member4 c i)
  let q := count4 (member4 c j)
  let both := count4 (fun a => member4 c i a && member4 c j a)
  4*p + (4-2*p)*(2-prefix4 (4-p-q+both)+prefix4 (p-both)+prefix4 both-prefix4 (q-both))

/-- Eight times the symmetric matrix of (5/4) times comparator minus mechanism. -/
def fourSlack (c : Fin 8) (i j : Fin 4) : ℤ :=
  5*(count4 (member4 c i) + count4 (member4 c j)) - mismatch4 c i j - mismatch4 c j i

private def squareSign (c : Fin 8) (i : Fin 4) : ℤ :=
  if c = 1 ∨ c = 2 then (if i = 1 then 1 else if i = 3 then -1 else 0)
  else if c = 3 ∨ c = 5 then (if i = 0 then 1 else if i = 2 then -1 else 0)
  else 0

/-- Each cell slack decomposes as a nonnegative matrix and twice a square. -/
private theorem four_entries : ∀ c i j, 2*squareSign c i*squareSign c j ≤ fourSlack c i j := by
  decide

theorem four_upper (c : Fin 8) (z : Fin 4 → ℝ) (hz : ∀ i, 0 ≤ z i) :
    0 ≤ ∑ i, ∑ j, z i * (fourSlack c i j : ℝ) * z j := by
  calc
    0 ≤ 2 * (∑ i, z i * (squareSign c i : ℝ))^2 := by positivity
    _ = ∑ i, ∑ j, z i * (2 * (squareSign c i : ℝ) * (squareSign c j : ℝ)) * z j := by
      simp only [sq, sum_mul, mul_sum]
      apply sum_congr rfl
      intro i _
      apply sum_congr rfl
      intro j _
      ring
    _ ≤ _ := by
      apply sum_le_sum
      intro i _
      apply sum_le_sum
      intro j _
      apply mul_le_mul_of_nonneg_right _ (hz j)
      apply mul_le_mul_of_nonneg_left _ (hz i)
      exact_mod_cast four_entries c i j

/-- Outer-pair mixing weight a on the four-agent quarter-circle witness. -/
theorem four_witness (a : ℝ) (ha : 0 ≤ a) : 5/4 ≤ a*(7/4) + (1-a)*(5/4) := by
  linarith

/-- On the six-agent witness both noncentral pairs cost more than the central pair. -/
theorem six_witness :
    11/2 - 3*Real.sqrt 2 < (9*Real.sqrt 2-9)/2 ∧
    11/2 - 3*Real.sqrt 2 < 2-Real.sqrt 2/2 ∧
    11/2 - 3*Real.sqrt 2 < 11/8 := by
  have h := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have h' := Real.sqrt_nonneg 2
  have hlo : (7/5 : ℝ) < Real.sqrt 2 := by nlinarith
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- Ratio on reports (0 repeated s times, e, 1) on the circumference-four circle. -/
def shortArc (s e : ℝ) : ℝ := s*(3-2*e)/(s+1+(s-1)*e)

theorem shortArc_formula (s e : ℝ) (he : e ≠ 0) :
    (s*e*(1-e) + s*e + (1-e)*(s*e)) / ((s*e+s+(1-e))*e) = shortArc s e := by
  unfold shortArc
  rw [show s*e*(1-e) + s*e + (1-e)*(s*e) = (s*(3-2*e))*e by ring,
      show s*e+s+(1-e) = s+1+(s-1)*e by ring, mul_div_mul_right _ _ he]

theorem shortArc_lower (s r : ℝ) (hs : 0 ≤ s)
    (h : ∀ e : ℝ, 0 < e → e < 1/2 → shortArc s e ≤ r) : 3*s/(s+1) ≤ r := by
  have hcont : ContinuousAt (shortArc s) 0 := by
    unfold shortArc
    apply ContinuousAt.div
    · fun_prop
    · fun_prop
    · simp
      linarith
  have hlim := hcont.continuousWithinAt (s := Set.Ioi 0)
  have hsmall : ∀ᶠ e : ℝ in 𝓝[>] 0, e < 1/2 :=
    eventually_nhdsWithin_of_eventually_nhds (eventually_lt_nhds (by norm_num))
  have value : shortArc s 0 ≤ r := le_of_tendsto hlim (by
    filter_upwards [self_mem_nhdsWithin, hsmall] with e he he'
    exact h e he he')
  simpa [shortArc, mul_comm] using value

theorem globalPair_lower (r : ℝ) :
    ((∀ e, 0 < e → e < 1/2 → shortArc 2 e ≤ r) → 2 ≤ r) ∧
    ((∀ e, 0 < e → e < 1/2 → shortArc 3 e ≤ r) → 9/4 ≤ r) ∧
    ((∀ e, 0 < e → e < 1/2 → shortArc 4 e ≤ r) → 12/5 ≤ r) := by
  constructor
  · intro h
    convert shortArc_lower 2 r (by norm_num) h using 1
    norm_num
  constructor
  · intro h
    convert shortArc_lower 3 r (by norm_num) h using 1
    norm_num
  · intro h
    convert shortArc_lower 4 r (by norm_num) h using 1
    norm_num

#print axioms cdf_power_basis
#print axioms cdf_reflection
#print axioms cdf_derivative
#print axioms cdf_monotone
#print axioms rankWeight_nonneg
#print axioms rankWeight_reflection
#print axioms rankWeight_total
#print axioms convex_bound
#print axioms outward_derivative
#print axioms certified_comparisons
#print axioms four_upper
#print axioms four_witness
#print axioms six_witness
#print axioms shortArc_formula
#print axioms shortArc_lower
#print axioms globalPair_lower

end
end CircleFacilityLocation
