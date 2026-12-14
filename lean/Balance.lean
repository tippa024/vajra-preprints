import Std

/-!
A finite counter, its stability inequality, and scalar steps in the
classification of the support graph. Gains are normalized squares.
The hypotheses do not assume a Hilbert-space realization of a response.
-/
namespace Balance
open Lean.Grind
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R]

-- f 0 is the first positive transition. f L is the first forbidden one.
theorem finiteCounter (L : Nat) (f : Nat → R) (d : R)
    (hL : 0 < L) (hd : 0 < d) (h0 : f 0 = 1)
    (positive : ∀ j, j < L → 0 < f j)
    (last : f L = 0)
    (step : ∀ j, j < L → f (j+1) + d * f j = 1) :
    L = 1 ∧ d = 1 := by
  have init := step 0 hL
  rw [h0] at init
  by_cases one : L = 1
  · subst L
    constructor
    · rfl
    · grind
  have pos1 := positive 1 (by omega)
  have small : d < 1 := by grind
  obtain ⟨j, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (Nat.ne_of_gt hL)
  have upper : f j ≤ 1 := by
    cases j with
    | zero => grind
    | succ k =>
      have sk := step k (by omega)
      have pp : 0 < d * f k := OrderedRing.mul_pos hd (positive k (by omega))
      grind
  have eq := step j (by omega)
  have diff : 0 ≤ d * (1 - f j) := OrderedRing.mul_nonneg (by grind) (by grind)
  grind

-- b is the normalized second gain, t the last permitted one.
theorem weakThird {b t d e : R} (he : 0 ≤ e) (hd : 0 ≤ d)
    (first : b + d ≤ 1+e) (penult : t ≤ 1+e) (top : 1-e ≤ d*t) :
    b ≤ 3*e := by
  have h : 0 ≤ d*(1+e-t) := OrderedRing.mul_nonneg hd (by grind)
  by_cases tooSmall : d < 1-2*e
  · have v : 0 < (1-2*e-d)*(1+e) := OrderedRing.mul_pos (by grind) (by grind)
    have s : 0 ≤ e^2 := OrderedRing.sq_nonneg
    grind
  · grind

-- Count after the projection and support steps have forced completeness.
theorem size (n m : Nat) (nontrivial : 2 ≤ n) (edges : 2*m=n*(n-1))
    (count : m = 2*(n-1)) : n=4 := by
  have eq : 4*(n-1)=n*(n-1) := by omega
  exact (Nat.eq_of_mul_eq_mul_right (by omega : 0 < n-1) eq).symm

-- The endpoint product on a missing side of a triangle.
theorem pathObstruction {x y z a r : R}
    (ha : 0 ≤ a) (hx : a ≤ x) (hy : a ≤ y) (hz : a ≤ z)
    (entry : x*y*z ≤ r) : a^3 ≤ r := by
  have h : 0 ≤ (x-a)*y := OrderedRing.mul_nonneg (by grind) (by grind)
  have i : 0 ≤ (y-a)*a := OrderedRing.mul_nonneg (by grind) ha
  have l : 0 ≤ (x*y-a*a)*z := OrderedRing.mul_nonneg (by grind) (by grind)
  have s : 0 ≤ (z-a)*(a*a) :=
    OrderedRing.mul_nonneg (by grind) (OrderedRing.mul_nonneg ha ha)
  grind

-- A 3 by 3 positive matrix of trace 3/2 cannot be too near a projection.
private theorem rounding {x : R} (hx : 0 ≤ x)
    (lo : -5 < 36*x*(1-x)) (hi : 36*x*(1-x) < 5) :
    (0 ≤ 6*x ∧ 6*x < 1) ∨ (5 < 6*x ∧ 6*x < 7) := by
  by_cases h : 6*x < 1
  · grind
  have out : 5 < 6*x := by
    by_cases k : 5 < 6*x
    · exact k
    · have prod : 0 ≤ (6*x-1)*(5-6*x) := OrderedRing.mul_nonneg (by grind) (by grind)
      grind
  by_cases t : 6*x < 7
  · grind
  · have prod : 0 ≤ (6*x-7)*(6*x+1) := OrderedRing.mul_nonneg (by grind) (by grind)
    grind

theorem triangleTrace {x y z : R} (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (trace : 2*(x+y+z)=3)
    (sx : -5 < 36*x*(1-x) ∧ 36*x*(1-x) < 5)
    (sy : -5 < 36*y*(1-y) ∧ 36*y*(1-y) < 5)
    (sz : -5 < 36*z*(1-z) ∧ 36*z*(1-z) < 5) : False := by
  have a := rounding hx sx.1 sx.2
  have b := rounding hy sy.1 sy.2
  have c := rounding hz sz.1 sz.2
  grind

#print axioms finiteCounter
#print axioms weakThird
#print axioms size
#print axioms pathObstruction
#print axioms triangleTrace

end Balance
