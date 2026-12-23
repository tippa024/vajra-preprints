module
public import Mathlib
@[expose] public section
noncomputable section
namespace Preprint.Volume

def det3 (a b c d e f g h i : ℝ) :=
  a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

theorem pencil (a b c d e f g h i x y : ℝ) :
    det3 (x-y*a) (-y*b) (-y*c) (-y*d) (x-y*e) (-y*f)
      (-y*g) (-y*h) (x-y*i) =
    x^3-x^2*y*(a+e+i)+x*y^2*(a*e+a*i+e*i-b*d-c*g-f*h)
    - y^3*det3 a b c d e f g h i := by unfold det3; ring

theorem volumeSign (a b c d e f g h i t : ℝ) :
    3-(3+2*t^2*(a*e+a*i+e*i-b*d-c*g-f*h)) =
    t^2*(a^2+e^2+i^2+2*(b*d+c*g+f*h)-(a+e+i)^2) := by ring

theorem binaryAgreement (p : ℝ) :
    3-(9*p+(1-p))=2*(1-4*p) := by ring

theorem meanRemoval (q m t : ℝ) :
    (3-(3-t^2*q+t^2*m^2)) + t^2*m^2 = t^2*q := by ring

theorem sixProbes (a b c d e f : ℝ)
    (x : a+b+2*d=0) (y : a+b-2*d=0) (z : b+c+2*e=0)
    (w : b+c-2*e=0) (u : c+a+2*f=0) (v : c+a-2*f=0) :
    a=0 ∧ b=0 ∧ c=0 ∧ d=0 ∧ e=0 ∧ f=0 := by
  refine ⟨?_,?_,?_,?_,?_,?_⟩ <;> linarith

theorem twoDistances (c : ℝ) :
    7/8 ≤ 1+c+2*c^2 := by nlinarith [sq_nonneg (4*c+1)]

theorem contraction (v b y : ℝ) (h : y ≤ 25/32*v + b/2) (k : b ≤ v/4) :
    y ≤ 29/32*v := by linarith

theorem fullVariation {U V : Type} (J : U → V) (E : V → ℝ)
    (surj : Function.Surjective J) :
    (∀ x, E (J x) = 0) ↔ ∀ y, E y = 0 := by
  constructor
  · intro h y
    obtain ⟨x, rfl⟩ := surj y
    exact h x
  · exact fun h x => h (J x)

theorem traceRead (a : ℝ) (h : 1-2*a=0) : a = 1/2 := by linarith

theorem displacement (p q c x y z t : ℝ) (k : p*q-c^2=1) :
    (p*x+c*z)*(c*y+q*t) - (p*y+c*t)*(c*x+q*z) = x*t-y*z := by
  linear_combination (x*t-y*z)*k

theorem complSquare (p q c x y : ℝ) (h : p*q-c^2=1) :
    p*(p*x^2+2*c*x*y+q*y^2)=(p*x+c*y)^2+y^2 := by
  linear_combination (y^2)*h

#print axioms pencil
#print axioms volumeSign
#print axioms binaryAgreement
#print axioms meanRemoval
#print axioms sixProbes
#print axioms twoDistances
#print axioms contraction
#print axioms fullVariation
#print axioms traceRead
#print axioms displacement
#print axioms complSquare
end Preprint.Volume
