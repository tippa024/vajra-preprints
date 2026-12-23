module
public import Mathlib
@[expose] public section
noncomputable section
namespace Preprint.Clocks

theorem tailOrder (A B x y : ℝ) (ha : 0 < A) (hb : 0 < B)
    (dom : ∀ t : ℝ, 0 < t → A*Real.exp (-x*t) ≤ B*Real.exp (-y*t)) :
    y ≤ x := by
  by_contra! lt
  let t := B/A/(y-x)
  have hd : 0 < y-x := sub_pos.mpr lt
  have ht : 0 < t := by unfold t; positivity
  have h := mul_le_mul_of_nonneg_right (dom t ht) (Real.exp_pos (y*t)).le
  rw [mul_assoc, mul_assoc, ← Real.exp_add, ← Real.exp_add,
      show -x*t+y*t = B/A by
        rw [show -x*t+y*t = (y-x)*t by ring]; unfold t; field_simp,
      show -y*t+y*t = 0 by ring, Real.exp_zero, mul_one] at h
  have e := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (B/A)) ha.le
  rw [mul_add, mul_one, mul_div_cancel₀ _ ha.ne'] at e
  linarith

theorem copyRate (A B x y : ℝ) (ha : 0 < A) (hb : 0 < B)
    (dom : ∀ t : ℝ, 0 < t →
      A*Real.exp (-x*t) ≤ B*Real.exp (-y*t) ∧
      B*Real.exp (-y*t) ≤ 2*A*Real.exp (-x*t)) : x=y := by
  exact le_antisymm
    (tailOrder B (2*A) y x hb (by positivity) fun t h => (dom t h).2)
    (tailOrder A B x y ha hb fun t h => (dom t h).1)

theorem subtraction (f A B c t k : ℝ) (p : f=A*k)
    (q : f+c*t=(A+B)*k) (b : B=c) (hc : c≠0) : t=k := by
  apply mul_left_cancel₀ hc
  rw [b] at q
  linarith

theorem spectator (F c f : ℝ) (h : 0 < F) (k : 0 < c) (a : 0 < f) :
    1-2*f+2*f*F/(F+c) < 1 := by
  have pos : 0 < F+c := by positivity
  rw [← lt_sub_iff_add_lt',div_lt_iff₀ pos]
  nlinarith [mul_pos a k]

theorem hold (r x : ℝ) (h : 0 < x) (l : 0 < r) :
    1/x - 1/r + (x-r)/r^2 = (x-r)^2/(x*r^2) := by
  field_simp
  ring

theorem kineticCorrection (f : ℝ) :
    (1-2*f)+2*f=1 := by ring

theorem threePowers (d b g a : ℝ)
    (x : b*d=1) (y : g=d^2) (z : a=d^3) :
    b^2*g=1 ∧ b^3*a=1 ∧ a^2=g^3 := by
  subst g; subst a
  refine ⟨?_,?_,?_⟩
  · rw [← mul_pow,x]; norm_num
  · rw [← mul_pow,x]; norm_num
  · ring

theorem angleRate (h p m t O : ℝ) (a : t=2*h*m) :
    O*(t^2/p^2)=(4*h^2*O/p^2)*m^2 := by rw [a]; ring

theorem thresholds (a b m u x : ℝ)
    (r : b=a+m) (s : x=a+u*m) (d : u≠1) :
    (x-b)/(u-1)=m := by
  rw [div_eq_iff (sub_ne_zero.mpr d), s,r]
  ring

#print axioms tailOrder
#print axioms copyRate
#print axioms subtraction
#print axioms spectator
#print axioms hold
#print axioms kineticCorrection
#print axioms threePowers
#print axioms angleRate
#print axioms thresholds
end Preprint.Clocks
