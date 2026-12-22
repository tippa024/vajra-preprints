import Std
namespace Interference
open Lean.Grind
variable {R : Type} [CommRing R]
theorem heron (x y z : R) :
  (x+y+z)*(-x+y+z)*(x-y+z)*(x+y-z) =
  2*(x^2*y^2+x^2*z^2+y^2*z^2)-x^4-y^4-z^4 := by grind
theorem complement (a b c d e f : R) :
 (-a)*(-c)*(-f)+(-a)*(-d)*(-e)+(-b)*(-c)*(-e)-(-b)*(-d)*(-f)
 = -(a*c*f+a*d*e+b*c*e-b*d*f) := by grind
theorem cone (a b c d e f : R) :
 -a*(-a*f^2+d*f*c+e*b*f)
 +b*(-a*e*f+b*e^2-c*d*e)
 -c*(a*d*f+b*d*e-c*d^2)
 = (a*f)^2+(b*e)^2+(c*d)^2-2*(a*f*b*e+a*f*c*d+b*e*c*d) := by grind
theorem triple (a b c d e f g h i : R) :
  (a+b)*((d+f)*(-(h+i))-(-(e+f))*(g+i))
  -(a+c)*((d+e)*(-(h+i))-(-(e+f))*(g+h))
  +(-(b+c))*((d+e)*(g+i)-(d+f)*(g+h)) =
  2*(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)) := by grind
theorem detuning (x r : R) (h : r*(1-8*x)=1-4*x) :
 r-1=x*(8*r-4) := by grind
end Interference
#print axioms Interference.heron
#print axioms Interference.complement
#print axioms Interference.cone
#print axioms Interference.triple
#print axioms Interference.detuning
