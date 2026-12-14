import Std

/-!
Scalar part of the cycle projection argument. The graph partition, the
projection identities, construction of covers and probabilistic interpretation
are arguments in the manuscript. The parameters below are real-scaled,
unlike the factor-four convention of Flow.lean.
-/
open Lean.Grind
namespace UnitFlows.Projection
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
  [Std.LawfulOrderLT R] [OrderedRing R]

-- A circulation through the two branches of a triangle-free edge
-- has four disjoint readings.
theorem branches {a b c d m : R} (ha : a ≤ m) (hb : b ≤ m)
    (hc : c ≤ m) (hd : d ≤ m) : a+b+c+d ≤ 4*m := by grind

-- At an isolated triangle the squared norms of the three exiting vectors
-- add to at most 6m. Here x,y,z denote the inner products on those exits.
theorem triangle {p q r x y z m : R}
    (a : p+x+y=0) (b : q+x+z=0) (c : r+y+z=0)
    (hx : -m ≤ x) (hy : -m ≤ y) (hz : -m ≤ z) :
    p+q+r ≤ 6*m ∧ 6+5*(p+q+r) ≤ 6*(1+5*m) := by grind

-- n = order, k = number of isolated triangles. Each triangle gets
-- one half of each exiting edge, leaving nonnegative residual mass.
-- g is the hypothetical threshold (n+2)/(12n). m is the actual maximum.
theorem traceStep {n k m g : R} (hn : 6 ≤ n) (hk : 0 ≤ k)
    (ntri : 3*k ≤ n) (threshold : 12*n*g = n+2)
    (bound : n+2 ≤ 2*k*(1+5*m)+(3*n-9*k)*(4*m)) :
    g ≤ m ∧ (g=m → k=0) := by
  have ng : 0 < n := by grind
  have gpos : 1 < 13*g := by
    by_cases hg : 1 < 13*g
    · exact hg
    · have pp : 0 ≤ n*(1-13*g) := OrderedRing.mul_nonneg (by grind) (by grind)
      grind
  have a : 0 < 12*n-26*k := by grind
  have d : 0 ≤ (13*g-1)*k := OrderedRing.mul_nonneg (by grind) hk
  constructor
  · by_cases hm : g ≤ m
    · exact hm
    · have v : 0 < (12*n-26*k)*(g-m) := OrderedRing.mul_pos a (by grind)
      grind
  · intro hm
    by_cases h : k=0
    · exact h
    · have v : 0 < (13*g-1)*k := OrderedRing.mul_pos (by grind) (by grind)
      grind

-- In a diamond let p be the squared projected length on an exit.
-- Opposite internal edges have pairing -1/8 + p/4.
theorem diamond {p m : R} (ex : p ≤ m) (op : 1-2*p ≤ 8*m) :
    1 ≤ 10*m := by grind

theorem largeDiamond {n g m : R} (hn : 10 < n) (hg : 12*n*g=n+2)
    (hm : 1 ≤ 10*m) : g < m := by
  by_cases h : g < m
  · exact h
  · have pp : 0 ≤ n*(10*g-1) := OrderedRing.mul_nonneg (by grind) (by grind)
    grind

theorem smallDiamond {n g m p : R} (hn : 6 ≤ n) (hg : 12*n*g=n+2)
    (cases : p=0 ∨ 1 ≤ 8*p) (ex : p ≤ m) (op : 1-2*p ≤ 8*m) :
    g < m := by
  have : 1 ≤ 8*m := by grind
  by_cases h : g < m
  · exact h
  · have pp : 0 ≤ n*(8*g-1) := OrderedRing.mul_nonneg (by grind) (by grind)
    grind

#print axioms branches
#print axioms triangle
#print axioms traceStep
#print axioms diamond
#print axioms largeDiamond
#print axioms smallDiamond
end UnitFlows.Projection
