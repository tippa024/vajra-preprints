import Std
namespace Preprint.Spin
set_option maxHeartbeats 6000000
set_option maxRecDepth 8000
abbrev Z := Int × Int
abbrev D := Fin 2
abbrev A := Fin 3
abbrev S := Fin 4
abbrev M := S → S → Z
def add (z w : Z) : Z := (z.1+w.1,z.2+w.2)
def mul (z w : Z) : Z := (z.1*w.1-z.2*w.2,z.1*w.2+z.2*w.1)
def adj (z : Z) : Z := (z.1,-z.2)
def sig (i : A) (a b : D) : Z :=
  match i.val with
  | 0 => if a = b then (0,0) else (1,0)
  | 1 => if a = b then (0,0) else (0,if a = 0 then -1 else 1)
  | _ => if a = b then (if a = 0 then 1 else -1,0) else (0,0)
def s (x : S) : D := ⟨x.val/2, by omega⟩
def k (x : S) : D := ⟨x.val%2, by omega⟩
def alpha (i : A) (x y : S) : Z :=
  mul (sig 0 (s x) (s y)) (sig i (k x) (k y))
def beta (x y : S) : Z :=
  if k x = k y then sig 2 (s x) (s y) else (0,0)
def term (F H : M) (x y z : S) := mul (F x z) (H z y)
def prod (F H : M) (x y : S) :=
  add (add (term F H x y 0) (term F H x y 1))
      (add (term F H x y 2) (term F H x y 3))
theorem clifford : ∀ (i j : A) (x y : S),
    add (prod (alpha i) (alpha j) x y) (prod (alpha j) (alpha i) x y)
    = if i = j ∧ x = y then (2,0) else (0,0) := by decide
theorem mass : ∀ (i : A) (x y : S),
    add (prod beta (alpha i) x y) (prod (alpha i) beta x y) = (0,0) ∧
    prod beta beta x y = if x = y then (1,0) else (0,0) := by decide
-- G without its factor 1/sqrt 3 has blocks sig i.
def gram (j l : A) (x y : D) :=
  add (mul (adj (sig j 0 x)) (sig l 0 y))
      (mul (adj (sig j 1 x)) (sig l 1 y))
theorem isometry : ∀ x y : D,
    add (gram 0 0 x y) (add (gram 1 1 x y) (gram 2 2 x y))
    = if x = y then (3,0) else (0,0) := by decide
-- Twice K has just two blocks, tau_z + sign * i tau_x.
def block (t : Int) (x y : S) :=
  add (sig 2 (s x) (s y)) (mul (0,t) (sig 0 (s x) (s y)))
def compressed6 (i : A) (x y : S) : Z :=
  add (mul (block 1 x y) (gram (i+1) (i+2) (k x) (k y)))
      (mul (block (-1) x y) (gram (i+2) (i+1) (k x) (k y)))
theorem compression : ∀ (i : A) (x y : S),
    compressed6 i x y = mul (-2,0) (alpha i x y) := by decide
-- A nonzero matrix element relates the two eigencharges.
theorem charge (p m : Int)
    (h : mul (p,0) (alpha 2 0 2) = mul (m,0) (alpha 2 0 2)) : p = m := by
  rw [show alpha 2 0 2 = (1,0) by decide] at h
  simpa [mul] using congrArg Prod.fst h
-- The eight endpoint basis states are ordered D, T+, T-.
abbrev B := Fin 8
def J (x : B) : Int :=
  if x.val < 2 then 0 else if x.val < 5 then 1 else -1
def turn (x : B) : Int := if x.val < 2 then -1 else 1
def q (x y : B) := J y ^ 2 - J x ^ 2
theorem parity : ∀ x y : B, (q x y = 0 ∨ q x y = 1 ∨ q x y = -1) ∧
    turn y * turn x = if q x y = 0 then 1 else -1 := by decide
def count (a : Int) : Nat :=
  ((List.finRange 8).flatMap fun x =>
    (List.finRange 8).filter fun y => decide (q x y = a)).length
theorem spectrum : count 0 = 40 ∧ count 1 = 12 ∧ count (-1) = 12 :=
  by decide
#print axioms clifford
#print axioms mass
#print axioms isometry
#print axioms compression
#print axioms charge
#print axioms parity
#print axioms spectrum
end Preprint.Spin
