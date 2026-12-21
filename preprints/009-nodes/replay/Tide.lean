module
public import Mathlib
@[expose] public section
noncomputable section
namespace Preprint.Tide

-- Coefficients on n and R after dropping the solar and isotropic terms.
theorem coplanarity (a e c p t D : ℝ) :
    let x := 3*a*c
    let y := 3*e*p
    D*(x*(3*e*(t*x+y))-y*(3*a*(x+t*y))) =
      27*a*e*D*(a*c*(c*t-p)+e*p*(c-p*t)) := by
  dsimp
  ring

-- An exact obstruction after summing the individual improvement inequalities.
theorem certificate {n : ℕ} (w linear cost : Fin n → ℝ)
    (hw : ∀ j, 0 < w j) (hc : ∀ j, 0 ≤ cost j)
    (hzero : ∑ j, w j * linear j = 0)
    (active : ∃ j, 0 < cost j) :
    ∃ j, 2 * linear j < cost j := by
  by_contra! h
  obtain ⟨j,hj⟩ := active
  have hs := Finset.sum_pos' (s := Finset.univ)
    (f := fun i => w i * linear i)
    (fun i _ => mul_nonneg (hw i).le (by linarith [h i, hc i]))
    ⟨j, Finset.mem_univ _, mul_pos (hw j) (by linarith [h j])⟩
  linarith

#print axioms coplanarity
#print axioms certificate
end Preprint.Tide
