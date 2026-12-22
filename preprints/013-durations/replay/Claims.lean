import Std
namespace Durations
open Lean.Grind
variable {R : Type} [CommRing R]
theorem roots (x : R) : 1 - 12*x + 32*x^2 = (1-4*x)*(1-8*x) := by grind
theorem normalize (x y z : R) :
 (x+2*y+4*z)-12*(x+4*y+16*z)+32*(x+8*y+64*z) =
 21*x+210*y+1860*z := by grind
theorem isolate (a b c : R) :
  2*(4*a+2*b+c)-3*(16*a+4*b+c)+(64*a+8*b+c) = 24*a := by grind
theorem removeVolume (u v w : R) :
 (16*u+4*v+w)-12*(4*u+2*v+w)+32*(u+v+w) = 12*v+21*w := by grind
end Durations
#print axioms Durations.roots
#print axioms Durations.normalize
#print axioms Durations.isolate
#print axioms Durations.removeVolume
