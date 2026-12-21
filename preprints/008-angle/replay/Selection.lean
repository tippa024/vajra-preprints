module
public import Mathlib
@[expose] public section
noncomputable section
namespace Preprint.Selection

def weight (a b c : ℝ) := b*c*(1+a)
def power (a b c : ℝ) :=
  a*(1-a)^2+b*(1-b)^2+c*(1-c)^2
def next (a b c : ℝ) := a*(1-a)^2/power a b c
def scale (a : ℝ) := 1-2*a

theorem sumWeights (a b c : ℝ) (h : a+b+c=1) :
    weight a b c + weight b c a + weight c a b = power a b c := by
  have k : c = 1-a-b := by linarith
  rw [k]
  unfold weight power
  ring

theorem swapIdentity (a b c : ℝ) (h : a+b+c=1) :
    next a b c =
    (weight a b c*a + weight b c a*c + weight c a b*b) / power a b c := by
  have k : c = 1-a-b := by linarith
  rw [k]
  unfold next weight
  congr 1
  ring

theorem positive (a b c : ℝ) (ha : 0<a) (hb : 0<b) (hc : 0<c)
    (h : a+b+c=1) : 0 < power a b c := by
  rw [← sumWeights a b c h]
  unfold weight
  positivity

theorem boundTerm (m a b c : ℝ) (hm : 0 < m)
    (ha : m≤a) (hb : m≤b) (hc : m≤c) : m^2 ≤ weight a b c := by
  have hbc : 0 ≤ b*c := mul_nonneg (by linarith) (by linarith)
  calc
    m^2 = m*m := by ring
    _ ≤ b*c := mul_le_mul hb hc (by linarith) (by linarith)
    _ ≤ b*c*(1+a) := by nlinarith [mul_nonneg hbc (show 0≤a by linarith)]
    _ = _ := rfl

theorem powerBound (a b c : ℝ) (ha : 0<a) (hb : 0<b) (hc : 0<c)
    (h : a+b+c=1) : power a b c ≤ 1 := by
  have part (x : ℝ) (hx : 0<x) (ht : x<1) : x*(1-x)^2 ≤ x := by
    have sq : (1-x)^2 ≤ 1 := by nlinarith
    nlinarith [mul_le_mul_of_nonneg_left sq hx.le]
  unfold power
  linarith [part a ha (by linarith),part b hb (by linarith),part c hc (by linarith)]

theorem interval (x y z a b c m l u : ℝ) (h : x+y+z=1)
    (hx : m ≤ x) (hy : m ≤ y) (hz : m ≤ z)
    (ha : l ≤ a ∧ a ≤ u) (hb : l ≤ b ∧ b ≤ u) (hc : l ≤ c ∧ c ≤ u) :
    m*(a+b+c)+(1-3*m)*l ≤ x*a+y*b+z*c ∧
    x*a+y*b+z*c ≤ m*(a+b+c)+(1-3*m)*u := by
  constructor
  · nlinarith [congrArg (fun t => t*l) h,
      mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr ha.1),
      mul_nonneg (sub_nonneg.mpr hy) (sub_nonneg.mpr hb.1),
      mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr hc.1)]
  · nlinarith [congrArg (fun t => t*u) h,
      mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr ha.2),
      mul_nonneg (sub_nonneg.mpr hy) (sub_nonneg.mpr hb.2),
      mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr hc.2)]

-- Signs refer to the common mode and to the three matching contrasts.
theorem fisherSpectrum (a b c t x y z : ℝ) (h : a+b+c=1) :
    let r := t+x+y+z
    let s := t+x-y-z
    let u := t-x+y-z
    let v := t-x-y+z;
    -2*(a*(r*s+u*v)+b*(r*u+s*v)+c*(r*v+s*u)) =
    -4*t^2+4*(scale a*x^2+scale b*y^2+scale c*z^2) := by
  have k : c = 1-a-b := by linarith
  rw [k]
  dsimp [scale]
  ring

theorem sharedLeg (x y : ℝ) (hx : x ≠ 0) (hy : y ≠ 0) :
    (1/(-16*x))/(1/(16*x*y)) = -y := by
  field_simp

theorem equalRatio (a b c r : ℝ) (h : a+b+c=1) :
    (scale a = r ∧ scale b = r ∧ scale c = r) ↔
    (a=1/3 ∧ b=1/3 ∧ c=1/3 ∧ r=1/3) := by
  unfold scale
  constructor
  · rintro ⟨ha,hb,hc⟩
    refine ⟨?_,?_,?_,?_⟩ <;> linarith
  · rintro ⟨ha,hb,hc,hr⟩
    refine ⟨?_,?_,?_⟩ <;> linarith

#print axioms sumWeights
#print axioms swapIdentity
#print axioms positive
#print axioms boundTerm
#print axioms powerBound
#print axioms interval
#print axioms fisherSpectrum
#print axioms sharedLeg
#print axioms equalRatio
end Preprint.Selection
