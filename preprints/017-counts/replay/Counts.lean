module
public import Mathlib
@[expose] public section
noncomputable section
namespace Preprint.Counts

theorem factor (a b c u v w x y z r k : ℝ) (i j h : ℕ)
    (h₁ : a*u = (r*x)^2) (h₂ : b*v = (r*y)^2) (h₃ : c*w = (r*z)^2) :
    (k*a^i*b^j*c^h)*(k*u^i*v^j*w^h) =
    r^(2*(i+j+h)) * (k*x^i*y^j*z^h)^2 := by
  calc
    _ = k^2 * (a*u)^i * (b*v)^j * (c*w)^h := by simp only [mul_pow]; ring
    _ = _ := by rw [h₁,h₂,h₃]; simp only [pow_mul, pow_add, mul_pow]; ring

theorem coincidence {ι : Type} [Fintype ι] (P Q M : ι → ℝ) (r : ℝ) (n : ℕ)
    (prod : ∀ i, P i * Q i = r^(2*n)*(M i)^2) :
    (∑ i, P i * Q i) = r^(2*n)*(∑ i, (M i)^2) := by
  simp_rw [prod]
  exact (Finset.mul_sum _ _ _).symm

theorem collisionWindow {ι : Type} [Fintype ι] (M : ι → ℝ)
    (nonneg : ∀ i, 0 ≤ M i) (total : ∑ i, M i = 1) :
    1 ≤ Fintype.card ι * (∑ i, (M i)^2) ∧ (∑ i, (M i)^2) ≤ 1 := by
  constructor
  · have h := sq_sum_le_card_mul_sum_sq (s := Finset.univ) (f := M)
    simpa only [total,one_pow,Finset.card_univ] using h
  · calc
      _ ≤ ∑ i, M i := by
        apply Finset.sum_le_sum
        intro i hi
        have h : M i ≤ 1 := by
          rw [← total]
          exact Finset.single_le_sum (f := M) (fun j _ => nonneg j) hi
        exact pow_le_of_le_one (nonneg i) h (by decide)
      _ = 1 := total

theorem rateIdentity (r : ℝ) (n : ℕ) :
    -Real.log (r^(2*n)) = n * (-2 * Real.log r) := by
  rw [Real.log_pow]
  push_cast
  ring

theorem twoMeans (a b c d e f t : ℝ) (x : a*d=t) (y : b*e=t) (z : c*f=t) :
    27*(a*b*c)*(d*e*f) = (3*t)^3 := by
  calc
    _ = 27*(a*d)*(b*e)*(c*f) := by ring
    _ = _ := by rw [x,y,z]; ring

theorem tiltPenalty (a b c : ℝ) :
    (a+b+c)^3-27*a*b*c =
      (a+b+c)*((a-b)^2+(b-c)^2+(c-a)^2)/2 +
      3*(a*(b-c)^2+b*(c-a)^2+c*(a-b)^2) := by ring

theorem determinantLoss (a b c : ℝ) (h : a+b+c = 1)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) : 27*a*b*c ≤ 1 := by
  have e := tiltPenalty a b c
  rw [h,one_pow] at e
  rw [← sub_nonneg, e]
  positivity

theorem readThree (A B C U V : ℝ) (h : B=3*A+6*U) (k : C=3*B+6*V)
    (a : A ≠ 0) (b : B ≠ 0) (v : V ≠ 0) :
    (B/A-3)/(C/B-3)=(U/V)/(A/B) := by
  have hu : B/A-3 = 6*U/A := by field_simp; linarith
  have hv : C/B-3 = 6*V/B := by field_simp; linarith
  rw [hu,hv]
  field_simp

#print axioms factor
#print axioms coincidence
#print axioms collisionWindow
#print axioms rateIdentity
#print axioms twoMeans
#print axioms tiltPenalty
#print axioms determinantLoss
#print axioms readThree
end Preprint.Counts
