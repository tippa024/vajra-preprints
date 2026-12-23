module
public import Mathlib
@[expose] public section
noncomputable section
namespace Preprint.Binding

theorem innerLoss (s f : ℝ) :
    1-s*(1-f+f*s)^2=(1-s)*(1+f*s*(1+(1-f+f*s))) := by ring

theorem outerLoss (r f : ℝ) :
    (1-f+f*r^2)*r-1=(1-f+f*r^2)*(r-1)+f*(r^2-1) := by ring

theorem excess (r f : ℝ) (hr : 1 ≤ r) (hf : 0 ≤ f) (k : f ≤ 1) :
    (1-f+f*r^2)*r-1 ≤ 3*(1-f+f*r^2)*(r-1) := by
  have h : 0 ≤ (r-1)*(2*(1-f)+f*(r-1)*(2*r+1)) := by
    have h1 := sub_nonneg.mpr k
    have h2 := sub_nonneg.mpr hr
    positivity
  linarith

theorem outerRatio (r : ℝ) : 8*(r-1)^3 ≤ (r^2-1)^2 := by
  have a := sq_nonneg ((r-1)*(r-3))
  linarith

theorem excessCube (r f : ℝ) (hr : 1 ≤ r) (hf : 0 ≤ f) (k : f ≤ 1) :
    8*((1-f+f*r^2)*r-1)^3 ≤ 27*(1-f+f*r^2)^3*(r^2-1)^2 := by
  have a := excess r f hr hf k
  have e : 0 ≤ 1-f+f*r^2 := add_nonneg (sub_nonneg.mpr k) (by positivity)
  have b := pow_le_pow_left₀ (show 0 ≤ (1-f+f*r^2)*r-1 by
    have h : 0 ≤ f*(r-1)*(r+1) := by
      have := sub_nonneg.mpr hr
      positivity
    have h1 : 1 ≤ 1-f+f*r^2 := by linarith
    nlinarith) a 3
  have c := mul_le_mul_of_nonneg_left (outerRatio r) (pow_nonneg e 3)
  linarith

theorem sharpQuartic (c y d : ℝ) :
    256*d^3*(c*y^3-d*y^4) ≤ 27*c^4 := by
  have k : 0 ≤ (4*d*y-3*c)^2*((4*d*y+c)^2+2*c^2) := by positivity
  linarith

theorem necessary (m e n b A t : ℝ) (hn : 0 < n) (ha : 0 < A)
    (h : A*(m-e) ≤ b*t) (hb : 0 ≤ b) (gain : b+n*e<n*m) :
    A<n*t := by
  by_contra! hnt
  have y := mul_le_mul_of_nonneg_left hnt hb
  have x := mul_le_mul_of_nonneg_left h hn.le
  have z := mul_lt_mul_of_pos_left gain ha
  nlinarith

theorem share (m d e : ℝ) (a : 0 < d) (b : m = d + e) :
    d + 2*e < 2*m := by linarith

theorem boost (m p v E : ℝ) (h : p = v * E) (k : (1-v^2)*E^2 = m^2) :
    E^2 = m^2 + p^2 := by rw [h]; linarith

theorem movingGap (m n : ℝ) (hm : 0 < m) (hn : 0 < n) (hb : n < 2*m) :
    1/(2*m)-1/n = -(2*m-n)/(2*m*n) ∧ 1/(2*m)-1/n < 0 := by
  have h : 1/(2*m)-1/n = -(2*m-n)/(2*m*n) := by field_simp; ring
  refine ⟨h, ?_⟩
  rw [h]
  exact div_neg_of_neg_of_pos (by linarith) (by positivity)

theorem ball : Real.pi/6 + (4*Real.pi/3)*7^3*((9:ℝ)/10^6 + 2*(18/10^6)) < 3/5 := by
  linarith [Real.pi_lt_d4]

#print axioms innerLoss
#print axioms outerLoss
#print axioms excess
#print axioms outerRatio
#print axioms excessCube
#print axioms sharpQuartic
#print axioms necessary
#print axioms share
#print axioms boost
#print axioms movingGap
#print axioms ball
end Preprint.Binding
