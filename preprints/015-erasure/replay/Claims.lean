import Std
namespace Retention
open Lean.Grind
variable {R : Type} [CommRing R]
theorem stationary (e r h b : R) (k : (1+r)*e=r*h*b) :
 r*(-e+h*b) = e := by grind
theorem constraint (p q k h : R) :
 (q+h)^2-(p-h)^2+12*k = q^2-p^2+12*k+2*h*(p+q) := by grind
theorem beam (x : R) : (3*(x-1))^2-(-3*(x+1))^2+36*x=0 := by grind
theorem drift (v f g : R) : v*g-v*f*g=(1-f)*v*g := by grind
theorem trace (t : R) (h : 64*9*(2-t)=4*(9-1)) :
    32*(18*t-35)=0 := by grind
end Retention
#print axioms Retention.stationary
#print axioms Retention.constraint
#print axioms Retention.beam
#print axioms Retention.drift
#print axioms Retention.trace
