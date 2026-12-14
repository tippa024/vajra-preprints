import Std

/-!
The finite spectral measure estimates for Preprint 002. Analytic inputs
(locality, the thermal inner product, cos bounds) are in the paper.
-/
namespace Memory
open Lean.Grind
variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R]

-- m is the minimum positive response, err the spatial remainder, cross
-- the measured overlap, χ the energy susceptibility. No divisions.
theorem floorFromWitness {m err cross χ C : R}
    (hm : 0 ≤ m) (he : 2*err ≤ m) (signal : m ≤ cross + err)
    (gram : cross^2 ≤ C*χ) : m^2 ≤ 4*C*χ := by
  have p : 0 ≤ (2*cross-m)*(2*cross+m) :=
    OrderedRing.mul_nonneg (by grind) (by grind)
  grind

-- Apply a pointwise comparison to every ordered pair of energy levels.
structure Line (R : Type) where
  mass : R
  omega : R

def total (f : Line R → R) (ls : List (Line R)) : R :=
  (ls.map f).foldr (fun a b => a + b) 0

theorem sumComparison (ls : List (Line R)) (a b : R)
    (f g h : Line R → R)
    (ineq : ∀ l ∈ ls, a * f l ≤ b * g l + h l) :
    a * total f ls ≤ b * total g ls + total h ls := by
  induction ls with
  | nil => simp [total]; grind
  | cons x xs ih =>
    have cur := ineq x (by simp)
    have tail := ih (fun l hl => ineq l (List.mem_cons_of_mem x hl))
    simp [total] at tail ⊢
    grind

def moment (l : Line R) := l.mass * l.omega^2
def inside [DecidableLE R] (cut : R) (l : Line R) :=
  if l.omega^2 ≤ cut then l.mass else 0

-- cut is the squared frequency threshold.
theorem lowBand [DecidableLE R] (ls : List (Line R)) (cut : R)
    (positive : ∀ l ∈ ls, 0 ≤ l.mass) (hc : 0 < cut)
    (small : 2*total moment ls ≤ cut*total Line.mass ls) :
    total Line.mass ls ≤ 2*total (inside cut) ls := by
  have step : ∀ l ∈ ls, cut*l.mass ≤ cut*inside cut l + moment l := by
    intro l hl
    have hm := positive l hl
    unfold inside moment
    split
    · have p : 0 ≤ l.mass * l.omega^2 :=
        OrderedRing.mul_nonneg hm OrderedRing.sq_nonneg
      grind
    · have p : 0 ≤ l.mass * (l.omega^2-cut) :=
        OrderedRing.mul_nonneg hm (by grind)
      grind
  have bound := sumComparison ls cut cut Line.mass (inside cut) moment step
  by_cases h : total Line.mass ls ≤ 2*total (inside cut) ls
  · exact h
  · have bad : 0 < cut * (total Line.mass ls - 2*total (inside cut) ls) :=
      OrderedRing.mul_pos hc (by grind)
    grind

-- k l is the cosine at the requested time and frequency. u is time squared.
theorem halfMemory (ls : List (Line R)) (u : R) (k : Line R → R)
    (positive : ∀ l ∈ ls, 0 ≤ l.mass)
    (cosBound : ∀ l ∈ ls, 2 ≤ 2*k l + u*l.omega^2)
    (small : u*total moment ls ≤ total Line.mass ls) :
    total Line.mass ls ≤ 2*total (fun l => l.mass * k l) ls := by
  let corr := fun l : Line R => l.mass * k l
  have step : ∀ l ∈ ls, 2*l.mass ≤ u*moment l + 2*corr l := by
    intro l hl
    have q : 0 ≤ l.mass*(2*k l+u*l.omega^2-2) :=
      OrderedRing.mul_nonneg (positive l hl) (by have := cosBound l hl; grind)
    unfold moment corr
    grind
  have bound := sumComparison ls 2 u Line.mass moment (fun l => 2*corr l) step
  have twice (ys : List (Line R)) :
      total (fun l => 2*corr l) ys = 2*total corr ys := by
    induction ys with
    | nil => simp [total]; grind
    | cons y ys ih => simp [total] at ih ⊢; grind
  rw [twice] at bound
  change total Line.mass ls ≤ 2*total corr ls
  grind

theorem unstable {β χ c b : R} (hb : b < β*c) (hp : 0 < β) (bound : c ≤ χ) :
    b-β*χ < 0 := by
  have : 0 ≤ β*(χ-c) := OrderedRing.mul_nonneg (by grind) (by grind)
  grind

#print axioms floorFromWitness
#print axioms lowBand
#print axioms halfMemory
#print axioms unstable
end Memory
