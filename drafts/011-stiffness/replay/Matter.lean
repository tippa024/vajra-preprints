import Std
namespace Preprint.Matter
-- Ranks after clearing x = (N+1)/(2*N).
theorem somePair (N a b c : Nat)
    (h : 2*(a+b+c) = 3*(N+1)) :
    N < a+b ∨ N < a+c ∨ N < b+c := by omega
-- An intersecting pair accepts a common unit vector twice.
-- Its expectation in the sum of all three projectors is 3*x.
theorem colours (N a b c : Nat) (many : N > 1)
    (h : 2*(a+b+c) = 3*(N+1))
    (hit : (N < a+b ∨ N < a+c ∨ N < b+c) →
           4*N ≤ 3*(N+1)) : N = 3 ∧ 3*(N+1) = 4*N := by
  have h' := hit (somePair N a b c h)
  omega
-- u,d positive constituent masses in a common rational unit.
-- A heavier neutron forces |mu_p/mu_n| > 3/2.
theorem moments (u d : Int) (hu : 0 < u) (hd : 0 < d)
    (h : 2*u+d < u+2*d) :
    0 < 2*d+4*u ∧ 3*(2*d+4*u) < 2*(8*d+u) := by omega
-- Fourth moments on the three axes and the six normalized edge axes.
-- The second is multiplied by four to clear the denominators.
def axes (x y z : Int) := x^4 + y^4 + z^4
def pair (x y : Int) := (x+y)^4 + (x-y)^4
def edges4 (x y z : Int) := pair x y + pair y z + pair z x
theorem opposite (x y z : Int) :
    edges4 x y z + 2 * axes x y z = 6 * (x^2+y^2+z^2)^2 := by
  unfold edges4 axes pair
  grind
-- Normalizing the diagonal divides its fourth moments by nine.
theorem axisDiagonal :
    9 * edges4 1 0 0 < edges4 1 1 1 ∧
    9 * axes 1 0 0 > axes 1 1 1 := by decide
#print axioms somePair
#print axioms colours
#print axioms moments
#print axioms opposite
#print axioms axisDiagonal
end Preprint.Matter
