import Std

/- Fixed-index linear algebra. K may be any additive group with injective
doubling. For existence only, a specified halving operation is required.
No claim about nonlinear iteration, regularity or spacetime is used here. -/
namespace Preprint.Corner

structure Laws (K : Type) [Add K] [Sub K] : Prop where
  assoc : ∀ a b c : K, (a + b) + c = a + (b + c)
  comm : ∀ a b : K, a + b = b + a
  undo : ∀ a b : K, (a - b) + b = a
  cancel : ∀ {a b c : K}, a + c = b + c → a = b
  twice : ∀ {a b : K}, a + a = b + b → a = b

variable {K : Type} [Add K] [Sub K] (g : Laws K)
variable {I : Type}

include g

theorem tailSwap (a b c : K) : a + b + c = a + c + b := by
  rw [g.assoc, g.comm b c, ← g.assoc]

theorem regroup (a b c d : K) :
    (a + b) + (c + d) = (a + c) + (b + d) := by
  rw [← g.assoc (a+b), tailSwap g a b c, g.assoc (a+c)]

/-- The mixed change agrees exactly when the two endpoints agree.
The same initial record o and one-step records a and b are used. -/
theorem mixedCorner (o a b ab ba : K) :
    (ab - a) - (b - o) = (ba - b) - (a - o) ↔ ab = ba := by
  have t : (b - o) + a = (a - o) + b := by
    apply g.cancel (c := o)
    rw [tailSwap g _ a o, tailSwap g _ b o, g.undo, g.undo, g.comm b a]
  have restore (x y z : K) : ((x - y) - z) + (z + y) = x := by
    rw [← g.assoc, g.undo, g.undo]
  constructor
  · intro h
    calc
      ab = ((ab - a) - (b-o)) + ((b-o)+a) := (restore ab a (b-o)).symm
      _ = ba := by rw [h, t, restore]
  · intro h
    apply g.cancel (c := (b-o)+a)
    rw [restore, t, restore, h]

omit g in
def symmetric (D : I → I → I → K) : Prop :=
  ∀ i j k, D i j k = D j i k

omit g in
def metric (S D : I → I → I → K) : Prop :=
  ∀ i j k, S i j k = D i j k + D i k j

omit g in
def polarized (S D : I → I → I → K) : Prop :=
  ∀ i j k, (D i j k + D i j k) + S k i j = S i j k + S j i k

/-- The output index is lowered. S is the reciprocal metric increment.
Indices range over an arbitrary type, in particular Fin 4. -/
theorem polarization {S D : I → I → I → K}
    (h : symmetric D) (m : metric S D) : polarized S D := by
  intro i j k
  rw [m k i j, m i j k, m j i k, h j i k, h k i j, h k j i]
  exact regroup g _ _ _ _

theorem calibrationUnique {S D E : I → I → I → K}
    (hd : symmetric D) (md : metric S D)
    (he : symmetric E) (me : metric S E) (i j k : I) :
    D i j k = E i j k := by
  apply g.twice
  apply g.cancel (c := S k i j)
  rw [polarization g hd md i j k, polarization g he me i j k]

/-- Converse: the polarized formula suffices for both original equations. -/
theorem unpolarize {S D : I → I → I → K}
    (s : ∀ i j k, S i j k = S i k j) (p : polarized S D) :
    symmetric D ∧ metric S D := by
  constructor
  · intro i j k
    apply g.twice
    apply g.cancel (c := S k i j)
    rw [p i j k, s k i j, p j i k, g.comm (S i j k)]
  · intro i j k
    apply g.twice
    apply g.cancel (c := S k i j + S j i k)
    calc
      _ = (S i j k + S j i k) + (S i k j + S k i j) := by
        rw [s i k j, g.comm (S k i j), regroup g (S i j k) (S i j k)]
      _ = ((D i j k + D i j k) + S k i j) +
          ((D i k j + D i k j) + S j i k) := by rw [p i j k, p i k j]
      _ = _ := by
        rw [regroup g (D i j k + D i j k) (S k i j), regroup g (D i j k)]

theorem calibrationExists (S : I → I → I → K)
    (s : ∀ i j k, S i j k = S i k j)
    (half : K → K) (inv : ∀ x, half x + half x = x) :
    ∃ D, symmetric D ∧ metric S D := by
  refine ⟨fun i j k => half ((S i j k + S j i k) - S k i j), ?_⟩
  apply unpolarize g s
  intro i j k
  dsimp
  rw [inv, g.undo]

#print axioms tailSwap
#print axioms regroup
#print axioms mixedCorner
#print axioms polarization
#print axioms calibrationUnique
#print axioms unpolarize
#print axioms calibrationExists
end Preprint.Corner
