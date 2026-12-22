import Std
namespace Interior
open Lean.Grind
variable {R : Type} [CommRing R]
theorem schur (a b c d w : R) (h : d*w=d*a-b*c) :
 a*d-b*c=d*w := by grind
theorem schurDerivative (a b c d u v w z : R) :
 (u*d+a*z-v*c-b*w)*d-(a*d-b*c)*z =
 u*d^2-(v*c+b*w)*d+b*c*z := by grind
theorem impulse (x a p r : R) : (p+(x+a)*r)-x*r = p+a*r := by grind
theorem deletion (h t : R) [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R] (hh : 5 ≤ 6*h)
    (ht : 3*t*h ≤ 2*(1-h)) : 15*t ≤ 2 := by
    apply Classical.byContradiction
    intro hbad
    have ht' : 0 ≤ t := by grind
    have hm : 0 ≤ t*(6*h-5) := by
      apply OrderedRing.mul_nonneg <;> grind
    grind
end Interior
#print axioms Interior.schur
#print axioms Interior.schurDerivative
#print axioms Interior.impulse
#print axioms Interior.deletion
