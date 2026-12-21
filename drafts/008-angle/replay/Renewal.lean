module

public import Mathlib

@[expose] public section
noncomputable section
namespace Preprint.Renewal

def leak (c : ℝ) := (1-3*c)/4
def volume (c : ℝ) := 1/(3*c^2)
def readCurv (c r t : ℝ) := r + 2*(1-3*c)*t

theorem residual (c r t : ℝ) :
    readCurv c r t = r + 8*leak c*t := by
  unfold readCurv leak
  ring

theorem recenter (c r t u : ℝ) (hne : t ≠ u) :
    readCurv c r t = readCurv c r u ↔ leak c = 0 := by
  rw [residual, residual]
  constructor
  · intro h
    have w : leak c * (t - u) = 0 := by linarith
    exact (mul_eq_zero.mp w).resolve_right (sub_ne_zero.mpr hne)
  · intro h
    rw [h]
    ring

theorem angleUnique (c : ℝ) (hc : 0 < c) :
    leak c = 0 ↔ volume c = 3 := by
  unfold leak volume
  have ne : c ≠ 0 := ne_of_gt hc
  constructor
  · intro h
    have hc' : c = 1/3 := by linarith
    rw [hc']
    norm_num
  · intro h
    field_simp at h
    have z : (1-3*c)*(1+3*c)=0 := by linarith
    have z' : 1-3*c=0 := (mul_eq_zero.mp z).resolve_right (by linarith)
    rw [z', zero_div]

theorem weights (x y z : ℝ) (tot : x+y+z=1)
    (realPart : x=(y+z)/3) (imagPart : y=z) :
    x=1/4 ∧ y=3/8 ∧ z=3/8 := by
  constructor
  · linarith
  constructor <;> linarith

-- A quadratic form on a symmetric three by three matrix.
def normSq (a b c d e f : ℝ) := a^2+b^2+c^2+2*(d^2+e^2+f^2)
theorem commonKinetic (a b c d e f : ℝ) :
    let t := a+b+c
    normSq (a-t) (b-t) (c-t) d e f - (a-t+(b-t)+(c-t))^2 =
    normSq a b c d e f - 3*t^2 := by
  dsimp [normSq]
  ring

def comp (r s : ℝ) := r+s-3*r*s
theorem inverse (r : ℝ) : comp 3 r = 0 ↔ r = 3/8 := by
  unfold comp
  constructor <;> intro h <;> linarith

theorem rates (a b c t : ℝ) (h : t=a+b+c) :
    (a-3*t)-3/8*((a-3*t)+(b-3*t)+(c-3*t))=a := by
  rw [h]
  ring

theorem dimension (n : ℝ) (hn : 1 < n) :
    n/4 - n*(1-n/2)^2 = 0 ↔ n = 3 := by
  have eq : n/4 - n*(1-n/2)^2 = -n*(n-1)*(n-3)/4 := by ring
  rw [eq]
  constructor
  · intro h
    have z : -n*(n-1)*(n-3)=0 := by linarith
    have s := (mul_eq_zero.mp z).resolve_left
      (mul_ne_zero (by linarith) (by linarith))
    linarith
  · intro h
    rw [h]
    norm_num

-- The two input arms have a common real phase at zero perturbation.
theorem signedArm (S : ℝ → ℝ) (d : ℝ) (hs : HasDerivAt S d 0) :
    HasDerivAt (fun x => Real.sin ((S x - S (-x))/2)) d 0 := by
  have hneg : HasDerivAt (fun x => -x) (-1 : ℝ) 0 :=
    (hasDerivAt_id' (0:ℝ)).neg
  have h : HasDerivAt S d (-0) := by simpa using hs
  have hc := h.comp (0:ℝ) hneg
  have hm := ((hs.sub hc).div_const 2).sin
  simpa [Function.comp_def, mul_neg, sub_neg_eq_add, add_div, add_halves] using hm

theorem noContrast (S : ℝ → ℝ) (d : ℝ) (hs : HasDerivAt S d 0) :
    deriv (fun x => Real.sin ((S x - S (-x))/2)) 0 = 0 ↔ d = 0 := by
  rw [(signedArm S d hs).deriv]

theorem rival (r q a : ℝ) :
    r+q+a*(r^2+2*r*q-q^2/3) - 2*q*(1+2*a*(r-q/3)) =
      (r-q)+a*(r-q)^2 := by ring

#print axioms residual
#print axioms recenter
#print axioms angleUnique
#print axioms weights
#print axioms commonKinetic
#print axioms inverse
#print axioms rates
#print axioms dimension
#print axioms signedArm
#print axioms noContrast
#print axioms rival
end Preprint.Renewal
