module

public import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Local analytic sublemmas for the public PC-705 argument. -/

open Set MeasureTheory

public section

namespace PC705

/-- The right endpoint may carry an integrable singularity. Only interior levels enter
the comparison, including when the shifted upper limit is the generating ceiling. -/
theorem shiftedCost (J : ℝ → ℝ) {b δ L : ℝ}
    (hb : 0 ≤ b) (hδ : 0 ≤ δ) (hL : b + δ ≤ L)
    (hJ : ∀ x ∈ Ico (0 : ℝ) L, 0 ≤ J x)
    (hf : IntervalIntegrable (fun t => t * sInf (J '' Ico t L)) volume 0 b)
    (hg : IntervalIntegrable (fun t => t * J (t + δ)) volume 0 b) :
    (∫ t in 0..b, t * sInf (J '' Ico t L)) ≤ ∫ t in 0..b, t * J (t + δ) := by
  apply intervalIntegral.integral_mono_on_of_le_Ioo hb hf hg
  intro t ht
  apply mul_le_mul_of_nonneg_left _ ht.1.le
  apply csInf_le
  · refine ⟨0, ?_⟩
    rintro _ ⟨x, hx, rfl⟩
    exact hJ x ⟨ht.1.le.trans hx.1, hx.2⟩
  · exact ⟨t + δ, ⟨by linarith, by linarith [ht.2]⟩, rfl⟩

/-- Quadratic growth of the unshifted cost for every nondecreasing lower weight.
Integrability assumptions allow an unbounded weight at the far endpoint. -/
theorem dilationCost (J : ℝ → ℝ) {B d : ℝ} (hB : 0 ≤ B) (hd : 1 ≤ d)
    (hm : MonotoneOn J (Ico 0 (d * B)))
    (hf : IntervalIntegrable (fun t => t * J t) volume 0 B)
    (hg : IntervalIntegrable (fun t => t * J (d*t)) volume 0 B) :
    d^2 * (∫ t in 0..B, t * J t) ≤ ∫ t in 0..d*B, t * J t := by
  have hpos : 0 < d := by linarith
  have cmp : (∫ t in 0..B, t * J t) ≤ ∫ t in 0..B, t * J (d*t) := by
    apply intervalIntegral.integral_mono_on_of_le_Ioo hB hf hg
    intro t ht
    have htd : t ≤ d*t := by nlinarith [mul_nonneg (sub_nonneg.mpr hd) ht.1.le]
    have htop := mul_lt_mul_of_pos_left ht.2 hpos
    exact mul_le_mul_of_nonneg_left (hm ⟨ht.1.le, htd.trans_lt htop⟩
      ⟨ht.1.le.trans htd, htop⟩ htd) ht.1.le
  have sub := intervalIntegral.smul_integral_comp_mul_left (a := 0) (b := B)
    (fun t : ℝ => t * J t) d
  simp only [smul_eq_mul, mul_zero] at sub
  have factor : (∫ t in 0..B, d*t*J (d*t)) = d * ∫ t in 0..B, t*J (d*t) := by
    simp_rw [mul_assoc d, intervalIntegral.integral_const_mul]
  rw [factor] at sub
  rw [← sub, ← mul_assoc, ← sq]
  exact mul_le_mul_of_nonneg_left cmp (sq_nonneg d)

/-- Positive-driver law written with k=d^4 and z=ell*u. Multiplying by A*u
gives H(k*u) ≥ k^(3/4) H(u) when ell*k*u ≤ 1/3. -/
theorem positiveDriver {d z : ℝ} (hd : 1 ≤ d) (hz : 0 ≤ z) (cap : 3*z*d^4 ≤ 1) :
    1 + d^4*z ≤ d*(1+z) := by
  have h0 : 0 ≤ d := by linarith
  have h1 : d ≤ d^2 := by nlinarith [mul_nonneg h0 (sub_nonneg.mpr hd)]
  have h2 : d^2 ≤ d^3 := by nlinarith [mul_nonneg (sq_nonneg d) (sub_nonneg.mpr hd)]
  have h3 : d^3 ≤ d^4 := by nlinarith [mul_nonneg (pow_nonneg h0 3) (sub_nonneg.mpr hd)]
  have hsum : d^3+d^2+d ≤ 3*d^4 := by linarith
  have last : z*(d^3+d^2+d) ≤ 1 := by
    nlinarith [mul_le_mul_of_nonneg_left hsum hz]
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) (sub_nonneg.mpr last)]

/-- Negative inward ramp sped up by u = sqrt k. -/
theorem transportedGain {u P G H : ℝ} (hu : 1 < u) (hP : 0 < P)
    (hG : G ≤ P) (hH : H ≤ 3*P) :
    (G+(u-1)*H)/u < u^2*P := by
  apply (div_lt_iff₀ (by linarith : 0 < u)).2
  have hgap : 0 < u-1 := sub_pos.mpr hu
  have rest : 0 < (u-1)^2*(u+2)*P := by positivity
  have hmul := mul_le_mul_of_nonneg_left hH (by linarith : 0 ≤ u-1)
  nlinarith

private theorem integralLinear (a b : ℝ) : (∫ x in a..b, x) = (b^2-a^2)/2 := by
  have flip := intervalIntegral.integral_comp_sub_left (a := a) (b := b)
    (fun x : ℝ => x) (a+b)
  have hb : a+b-b = a := by ring
  have ha : a+b-a = b := by ring
  simp only [hb, ha] at flip
  rw [intervalIntegral.integral_sub (f := fun _ : ℝ => a+b) (g := fun x : ℝ => x)
      (μ := volume) intervalIntegrable_const (continuous_id.intervalIntegrable a b),
      intervalIntegral.integral_const, smul_eq_mul] at flip
  linarith only [flip]

/-- Parametrize the moving slice by r from 0 to 1, in either orientation.
F is the first-order weight minus its value at the anchored end. -/
theorem movingEndpoint (F : ℝ → ℝ) (θ : ℝ) (hint : IntervalIntegrable F volume 0 1)
    (hF : ∀ r ∈ Ioo (0 : ℝ) 1, |F r| ≤ ((100/97)*|θ|)*r) :
    |θ*(∫ r in 0..1, F r)| ≤ (50/97)*θ^2 := by
  have hcont : Continuous (fun r : ℝ => ((100/97)*|θ|)*r) :=
    continuous_const.mul continuous_id
  have cmp := intervalIntegral.integral_mono_on_of_le_Ioo zero_le_one hint.abs
    (hcont.intervalIntegrable 0 1) hF
  have bound := (intervalIntegral.abs_integral_le_integral_abs
    (f := F) (μ := volume) (by norm_num : (0 : ℝ) ≤ 1)).trans cmp
  rw [intervalIntegral.integral_const_mul, integralLinear] at bound
  rw [abs_mul]
  calc
    _ ≤ |θ| * (((100/97)*|θ|)*((1^2-0^2)/2)) :=
      mul_le_mul_of_nonneg_left bound (abs_nonneg _)
    _ = _ := by nlinarith only [sq_abs θ]

/-- From an integrated affine lower bound for the logarithmic derivative to a true
suffix infimum. The FTC premise is for each compact interval strictly below 1.
It also applies to absolutely continuous weights with a kink. -/
theorem suffixLoss (J slope : ℝ → ℝ) {y t : ℝ} (ht : 0 ≤ t) (ht1 : t < 1)
    (hpos : ∀ v ∈ Ico t 1, 0 < J v)
    (hInt : ∀ v ∈ Ico t 1, IntervalIntegrable slope volume t v)
    (hFTC : ∀ v ∈ Ico t 1, Real.log (J v) - Real.log (J t) = ∫ x in t..v, slope x)
    (hSlope : ∀ x ∈ Ioo t 1, (47/50 : ℝ)*x - (34/25)*y ≤ slope x) :
    (1-y^2)*J t ≤ sInf (J '' Ico t 1) := by
  have hne : (J '' Ico t 1).Nonempty := ⟨J t, ⟨t, ⟨le_rfl, ht1⟩, rfl⟩⟩
  refine le_csInf hne ?_
  rintro _ ⟨v, hv, rfl⟩
  have htJ := hpos t ⟨le_rfl, ht1⟩
  have hvJ := hpos v hv
  have hcont1 : Continuous (fun x : ℝ => (47/50 : ℝ)*x) := continuous_const.mul continuous_id
  have hcmp := intervalIntegral.integral_mono_on_of_le_Ioo hv.1
    ((hcont1.sub continuous_const).intervalIntegrable t v) (hInt v hv)
    (fun x hx => hSlope x ⟨hx.1, hx.2.trans hv.2⟩)
  change (∫ x in t..v, (47/50 : ℝ)*x - (34/25)*y) ≤ ∫ x in t..v, slope x at hcmp
  rw [intervalIntegral.integral_sub (f := fun x : ℝ => (47/50 : ℝ)*x)
      (g := fun _ : ℝ => (34/25)*y) (μ := volume)
      (hcont1.intervalIntegrable t v) intervalIntegrable_const,
      intervalIntegral.integral_const_mul, integralLinear, intervalIntegral.integral_const,
      smul_eq_mul, ← hFTC v hv] at hcmp
  have quad : -y^2 ≤ (47/50 : ℝ)*((v^2-t^2)/2) - (v-t)*((34/25)*y) := by
    nlinarith [sq_nonneg (47*(v-t)-68*y), sq_nonneg y,
               mul_nonneg ht (sub_nonneg.mpr hv.1)]
  have logle := Real.log_le_sub_one_of_pos (div_pos hvJ htJ)
  rw [Real.log_div hvJ.ne' htJ.ne'] at logle
  exact (le_div_iff₀ htJ).mp (by linarith)

/-- Moving the output limit to the left pays for the raw, input and suffix losses.
The two interval integrals meet at m0 and carry their actual orientation. -/
theorem leftCost (W : ℝ → ℝ) {y s M m m0 D actual : ℝ}
    (hy : 0 ≤ y) (hy1 : y ≤ 1/100) (hs : s < 1) (hM : 0 ≤ M)
    (step : m0-m = (1-s)*y^2*(100*y + (3/2)*M))
    (hleft : IntervalIntegrable W volume m m0) (hright : IntervalIntegrable W volume m0 1)
    (hW : ∀ p ∈ Ioo m m0, 1-3*y ≤ W p)
    (hraw : (1-s)*(D-14*y^3) ≤ ∫ p in m0..1, W p)
    (hadj : (∫ p in m..1, W p)/(1-s) - 66*y^3 - (6/5)*y^2*M ≤ actual) :
    D + 17*y^3 ≤ actual := by
  have hden : 0 < 1-s := by linarith
  have hamt : 0 ≤ 100*y + (3/2)*M := by positivity
  have hmm : m ≤ m0 := by
    apply sub_nonneg.mp
    rw [step]
    exact mul_nonneg (mul_nonneg hden.le (sq_nonneg y)) hamt
  have slice := intervalIntegral.integral_mono_on_of_le_Ioo hmm
    intervalIntegrable_const hleft hW
  rw [intervalIntegral.integral_const, smul_eq_mul, step] at slice
  have join := intervalIntegral.integral_add_adjacent_intervals hleft hright
  have total : D-14*y^3 + y^2*(100*y+(3/2)*M)*(1-3*y) ≤
      (∫ p in m..1, W p)/(1-s) := by
    apply (le_div_iff₀ hden).2
    nlinarith only [slice, hraw, join]
  have e1 := mul_nonneg (pow_nonneg hy 3) (by linarith : 0 ≤ 3-300*y)
  have e2 := mul_nonneg (mul_nonneg (sq_nonneg y) hM)
    (by linarith : 0 ≤ 3/10 - (9/2)*y)
  nlinarith only [e1, e2, total, hadj]

end PC705

#print axioms PC705.shiftedCost
#print axioms PC705.dilationCost
#print axioms PC705.positiveDriver
#print axioms PC705.transportedGain
#print axioms PC705.movingEndpoint
#print axioms PC705.suffixLoss
#print axioms PC705.leftCost
