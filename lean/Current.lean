import Std

/-!
Preprint 003. The thermodynamic limits and the trigonometric minimum are
inputs to this file. Ranges include all positive integers for the harmonic.
Here a is the squared grating strength, u and v the two squared sines,
S the squared signal/noise ratio, W the work-delay product in hbar units.
-/
namespace Current
open Lean.Grind
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R]

theorem cancel {l a u v z S W cost : R}
    (h : 0 < l*a) (signal : S=2*(l*a)*u*v)
    (work : l*a*z ≤ 2*W) (ratio : W=cost*S) :
    z ≤ 4*cost*u*v := by
  by_cases yes : z ≤ 4*cost*u*v
  · exact yes
  · have bad : 0 < l*a*(z-4*cost*u*v) := OrderedRing.mul_pos h (by grind)
    rw [ratio,signal] at work
    grind

-- This direction certifies the sharp algebra of a one-band realization.
theorem equalCost {l a u z S W cost : R}
    (signal : S=2*(l*a)*u*u)
    (work : l*a*z = 2*W) (attained : z=4*cost*u*u) :
    W=cost*S := by
  rw [attained] at work
  rw [signal]
  grind

-- Below pi/2, v <= u. At or above pi/2 use u*v <= 1.
theorem minimum {cost z u v best : R}
    (pos : 0 < z) (nonneg : 0 ≤ cost) (hu : 0 ≤ u)
    (estimate : z ≤ 4*cost*u*v)
    (cases : (v ≤ u ∧ 4*best*u*u ≤ z) ∨ (u*v ≤ 1 ∧ 4*best ≤ z)) :
    best ≤ cost := by
  have cp : 0 ≤ cost*u := OrderedRing.mul_nonneg nonneg hu
  rcases cases with small | large
  · have bound : 0 ≤ cost*u*(u-v) := OrderedRing.mul_nonneg cp (by grind)
    have up : 0 < u := by
      by_cases lt : 0 < u
      · exact lt
      · have zero : u=0 := by grind
        rw [zero] at estimate
        grind
    by_cases le : best ≤ cost
    · exact le
    · have bad : 0 < (best-cost)*(u*u) :=
        OrderedRing.mul_pos (by grind) (OrderedRing.mul_pos up up)
      grind
  · have bound : 0 ≤ cost*(1-u*v) := OrderedRing.mul_nonneg nonneg (by grind)
    grind

-- Nonnegative second-band weights can add work at fixed signal.
theorem filtered {floor upper gain limit : R}
    (pos : 0 ≤ upper) (g : 0 ≤ gain) (h : gain ≤ limit) :
    floor ≤ floor + upper*gain ∧ floor + upper*gain ≤ floor + upper*limit := by
  have left := OrderedRing.mul_nonneg pos g
  have right : 0 ≤ upper*(limit-gain) := OrderedRing.mul_nonneg pos (by grind)
  grind

#print axioms cancel
#print axioms equalCost
#print axioms minimum
#print axioms filtered
end Current
