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

omit g in
def pair (x y : K) : K × K := (x + y, x - y)

theorem pairUnique {a b c d : K} (h : pair a b = pair c d) :
    a = c ∧ b = d := by
  have m : a+b = c+d := congrArg Prod.fst h
  have n : a-b = c-d := congrArg Prod.snd h
  have recover (x y : K) : x + y + (x - y) = x + x := by
    rw [tailSwap g x y, g.assoc, g.undo]
  have ac : a = c := by
    apply g.twice
    rw [← recover a b, ← recover c d, m, n]
  exact ⟨ac, g.cancel (c := c) (by rw [g.comm b c, ← ac, m, ac, g.comm c d])⟩

omit g in
def axes (x y z xy xz yz : K) : (K × K) × (K × K) × (K × K) :=
  (pair (x+y) (xy+xy), pair (x+z) (xz+xz), pair (y+z) (yz+yz))

/-- Quadratic readings on e_i ± e_j, without unit normalization.
Equal readings force every entry of the two symmetric forms to agree. -/
theorem axesUnique {x y z d e f X Y Z D E F : K}
    (h : axes x y z d e f = axes X Y Z D E F) :
    x = X ∧ y = Y ∧ z = Z ∧ d = D ∧ e = E ∧ f = F := by
  have h1 : pair (x+y) (d+d) = pair (X+Y) (D+D) := congrArg Prod.fst h
  have h2 : pair (x+z) (e+e) = pair (X+Z) (E+E) :=
    congrArg (fun a => a.2.1) h
  have h3 : pair (y+z) (f+f) = pair (Y+Z) (F+F) :=
    congrArg (fun a => a.2.2) h
  obtain ⟨p, q⟩ := pairUnique g h1
  obtain ⟨r, s⟩ := pairUnique g h2
  obtain ⟨u, v⟩ := pairUnique g h3
  have xx : x = X := by
    apply g.twice
    apply g.cancel (c := y+z)
    rw [regroup g x x, p, r, u, regroup g X X]
  have yy : y = Y := by
    apply g.cancel (c := x)
    rw [g.comm y x, g.comm Y x, p, xx]
  have zz : z = Z := by
    apply g.cancel (c := x)
    rw [g.comm z x, g.comm Z x, r, xx]
  exact ⟨xx, yy, zz, g.twice q, g.twice s, g.twice v⟩

/-- Equal readings on all six axes force an isotropic form when the
common value is t+t. No division in the coefficient domain is assumed. -/
theorem isotropic {x y z d e f t zero : K} (hz : zero + zero = zero)
    (h : axes x y z d e f =
      ((t+t,t+t), (t+t,t+t), (t+t,t+t))) :
    x = t ∧ y = t ∧ z = t ∧ d = zero ∧ e = zero ∧ f = zero := by
  have plus (x : K) : x + zero = x := by
    apply g.cancel (c := zero)
    rw [g.assoc, hz]
  have minus (x : K) : x - zero = x := by
    rw [← plus (x - zero), g.undo]
  apply axesUnique g
  simp only [axes, pair, hz, plus, minus] at h ⊢
  exact h

omit g in
theorem fiveMissOne :
    axes (1 : Int) 1 (-1) 1 0 0 = ((4,0),(0,0),(0,0)) := by
  decide

/- A symmetric Hessian on Sym(3) has blocks D, E, S with respect to
d_i = e_i e_i^T and s_i = e_j e_k^T + e_k e_j^T, where i,j,k are
distinct. D and S are symmetric. The 6 + 9 + 6 entries are arbitrary.
For the two normals e_i ∓ e_j a basis of the respective kernel is
A = d_k, B = d_i + d_j ± s_k, C = s_i ± s_j.
We only need AA, AB±, AC±, BB+ and CC+. These are the expanded
restrictions, so the theorem below is a linear elimination theorem. -/

omit g in
structure Tested (D E S : I → I → K) (z : K) (i j k : I) : Prop where
  aa : D k k = z
  abPlus : D k i + D k j + E k k = z
  abMinus : D k i + D k j - E k k = z
  acPlus : E k i + E k j = z
  acMinus : E k i - E k j = z
  bb : D i i + D j j + (D i j + D i j) +
    (E i k + E j k + (E i k + E j k)) + S k k = z
  cc : S i i + S j j + (S i j + S i j) = z

theorem pairZero {z a b : K} (hz : z+z = z)
    (p : a+b = z) (m : a-b = z) : a=z ∧ b=z := by
  have h : z-z = z := g.cancel (c := z) (by rw [g.undo, hz])
  exact pairUnique g (show pair a b = pair z z by rw [pair, pair, p, m, hz, h])

theorem sumTriangle {z a b c : K} (hz : z+z = z)
    (p : a+b=z) (q : a+c=z) (r : b+c=z) : a=z := by
  apply g.twice
  apply g.cancel (c := b+c)
  rw [regroup g a a, p, q, r, hz, hz]

inductive Axis where
  | axis0 | axis1 | axis2
  deriving DecidableEq
open Axis

/-- Every Hessian entry vanishes. Ordered indices give the same six
unoriented axes, since swapping i and j leaves the restricted tests
unchanged up to exchange of summands or an overall sign. -/
theorem hessianZero {D E S : Axis → Axis → K}
    {z : K} (hz : z+z=z)
    (d : ∀ i j, D i j = D j i) (s : ∀ i j, S i j = S j i)
    (h : ∀ i j k, i ≠ j → j ≠ k → k ≠ i → Tested D E S z i j k)
    (p q : Axis) : D p q = z ∧ E p q = z ∧ S p q = z := by
  have cover : ∀ a b : Axis, ∃ i j : Axis,
      i ≠ j ∧ j ≠ a ∧ a ≠ i ∧ (b = a ∨ b = i) := by
    intro a b
    cases a <;> cases b
    · exact ⟨axis1, axis2, by decide⟩
    · exact ⟨axis1, axis2, by decide⟩
    · exact ⟨axis2, axis1, by decide⟩
    · exact ⟨axis0, axis2, by decide⟩
    · exact ⟨axis0, axis2, by decide⟩
    · exact ⟨axis2, axis0, by decide⟩
    · exact ⟨axis0, axis1, by decide⟩
    · exact ⟨axis1, axis0, by decide⟩
    · exact ⟨axis0, axis1, by decide⟩
  have sums (i j k : Axis) (a : i ≠ j) (b : j ≠ k) (c : k ≠ i) :
      D k i + D k j = z ∧ E k k = z := by
    have t := h i j k a b c
    exact pairZero g hz t.abPlus t.abMinus
  have block (i j : Axis) : D i j = z ∧ E i j = z := by
    obtain ⟨r, t, a, b, c, v⟩ := cover i j
    have f := h r t i a b c
    have e := sums r t i a b c
    rcases v with v | v
    · rw [v]
      exact ⟨f.aa, e.2⟩
    · rw [v]
      have qr := (sums t i r b c a).1
      have st := (sums i r t c a b).1
      rw [d r i, g.comm] at qr
      rw [d t i, d t r] at st
      exact ⟨sumTriangle g hz e.1 qr st,
        (pairZero g hz f.acPlus f.acMinus).1⟩
  have dd (i j : Axis) := (block i j).1
  have ee (i j : Axis) := (block i j).2
  have neutral (x : K) : z+x=x := by
    rw [g.comm]
    apply g.cancel (c := z)
    rw [g.assoc, hz]
  have diag (k : Axis) : S k k = z := by
    obtain ⟨i, j, a, b, c, _⟩ := cover k k
    have r := (h i j k a b c).bb
    simp only [dd, ee, neutral] at r
    exact r
  refine ⟨dd p q, ee p q, ?_⟩
  obtain ⟨i, j, a, b, c, v⟩ := cover p q
  rcases v with v | v
  · rw [v, diag]
  · rw [v, s]
    have t := (h i p j (Ne.symm c) (Ne.symm b) (Ne.symm a)).cc
    simp only [diag, neutral] at t
    exact g.twice (t.trans hz.symm)

#print axioms tailSwap
#print axioms regroup
#print axioms mixedCorner
#print axioms polarization
#print axioms calibrationUnique
#print axioms unpolarize
#print axioms calibrationExists
#print axioms pairUnique
#print axioms axesUnique
#print axioms isotropic
#print axioms fiveMissOne
#print axioms pairZero
#print axioms sumTriangle
#print axioms hessianZero
end Preprint.Corner
