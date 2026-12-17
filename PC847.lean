import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic

/- Formalized Schur, height-variance, soft-moment, and limiting nonexistence theorems for PROOF.md. -/
open Filter Topology

theorem schur_lower (a b d v w : ℝ)
    (ha : 0 ≤ a) (_hd : 0 ≤ d) (hv : a ≤ v) (hw : 0 ≤ w)
    (hb : 0 ≤ b) (hba : b ≤ a) (hbd : b ≤ d) :
    (a+v)*(d+w)/2 ≤ (a+v)*(d+w)-b^2 := by
  have h := mul_le_mul (show 2*b ≤ a+v by linarith)
    (show b ≤ d+w by linarith) hb (by linarith : 0 ≤ a+v)
  nlinarith

theorem interval_moment (x l z : ℝ) (hx : 0 < x) (hl : 0 ≤ l) :
    x*l^3/12 ≤ (z^2*l - z*x*l^2 + x^2*l^3/3)/x := by
  rw [le_div_iff₀ hx]
  nlinarith [mul_nonneg hl (sq_nonneg (z-x*l/2))]

theorem soft_moment (a x v : ℝ) (ha : 0 ≤ a) (hv : a ≤ v)
    (hx : 0 ≤ x) (h : a/2 ≤ (a+v)*x) :
    a^4 ≤ 128 * (a+v) * (x*(v*x)^3) := by
  have e : a ≤ 4*(v*x) := by nlinarith [mul_le_mul_of_nonneg_right hv hx]
  have j := pow_le_pow_left₀ ha e 3
  have k := mul_le_mul (show a ≤ 2*((a+v)*x) by linarith) j
    (by positivity : 0 ≤ a^3) (by nlinarith : 0 ≤ 2*((a+v)*x))
  nlinarith

/-- Log length with upper endpoint sqrt(1/r), then add the OS contribution.
    Apply to each real component with q = component of f1 / pi. -/
theorem halved_window (r q : ℝ) (hr : 0 < r) :
    Real.log (Real.sqrt (1/r)) = Real.log (1/r) / 2 ∧
    (-6*q) * Real.log (Real.sqrt (1/r)) + q * Real.log (1/r) =
      (-2*q) * Real.log (1/r) := by
  have hw : Real.log (Real.sqrt (1/r)) = Real.log (1/r) / 2 := by
    rw [Real.log_sqrt (by positivity)]
  exact ⟨hw, by rw [hw]; ring⟩

theorem no_finite_limit (F Z R X B : ℝ → ℂ) (q : ℂ) (hq : q ≠ 0)
    (defF : ∀ t, F t = Z t + R t + X t + B t)
    (hz : Tendsto (fun t => Z t / (t : ℂ)) atTop (𝓝 q))
    (hr : Tendsto (fun t => R t / (t : ℂ)) atTop (𝓝 (-3*q)))
    (hx : Tendsto (fun t => X t / (t : ℂ)) atTop (𝓝 0))
    (hb : Tendsto (fun t => B t / (t : ℂ)) atTop (𝓝 0)) :
    ¬ ∃ a, Tendsto F atTop (𝓝 a) := by
  rintro ⟨a, hf⟩
  have hi : Tendsto (fun t : ℝ => ((t : ℂ))⁻¹) atTop (𝓝 0) := by
    simpa [Function.comp_def] using (Complex.continuous_ofReal.tendsto 0).comp
      (tendsto_inv_atTop_zero : Tendsto (fun t : ℝ => t⁻¹) atTop (𝓝 0))
  have h := ((hz.add hr).add hx).add hb
  have hf' : Tendsto (fun t : ℝ => F t / (t : ℂ)) atTop (𝓝 0) := by
    simpa [div_eq_mul_inv] using hf.mul hi
  simp only [defF, add_div] at hf'
  have he := tendsto_nhds_unique h hf'
  have h2 : (-2 : ℂ) * q = 0 := by linear_combination he
  exact hq ((mul_eq_zero.mp h2).resolve_left (by norm_num))

#print axioms schur_lower
#print axioms interval_moment
#print axioms soft_moment
#print axioms halved_window
#print axioms no_finite_limit

