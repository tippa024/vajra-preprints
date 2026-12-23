import Std

/- Integer coordinates. Edge order 01,02,03,12,13,23, low bit first.
   The eight columns are unnormalised. The last two have norm squared four. -/
namespace LinkReturn
set_option maxRecDepth 10000
set_option maxHeartbeats 32000000

def count (x : Nat) : Nat :=
  x%2 + x/2%2 + x/4%2 + x/8%2 + x/16%2 + x/32%2

def words := (List.range 64).filter (fun i => count i % 2 == 1)
def cols := List.range 8
def signs : List (Nat × Int) :=
  [(3,1),(5,1),(6,1),(9,-1),(10,1),(17,-1),(20,1),(24,1),
   (34,-1),(36,1),(40,-1),(48,1)]

def price (x : Nat) : Int :=
  ([7,25,42,52].map (fun v => ((count (x &&& v) : Int) - 1)^2)).sum

def row (x : Nat) : List Int :=
  match x with
  | 1 => [0,-1,1,0,1,1,0,0]
  | 2 => [1,0,-1,1,0,1,0,0]
  | 4 => [-1,1,0,1,1,0,0,0]
  | 7 => [0,0,0,0,0,0,1,0]
  | 8 => [-1,-1,0,1,-1,0,0,0]
  | 11 => [0,0,0,0,0,0,0,1]
  | 13 => [0,1,0,0,-1,0,0,0]
  | 14 => [1,0,0,1,0,0,0,0]
  | 16 => [1,0,1,1,0,-1,0,0]
  | 19 => [0,0,-1,0,0,-1,0,0]
  | 21 => [0,0,0,0,0,0,0,-1]
  | 22 => [-1,0,0,1,0,0,0,0]
  | 25 => [0,0,0,0,0,0,-1,0]
  | 26 => [-1,0,0,1,0,0,0,0]
  | 28 => [1,0,0,1,0,0,0,0]
  | 32 => [0,-1,-1,0,1,-1,0,0]
  | 35 => [0,0,1,0,0,-1,0,0]
  | 37 => [0,1,0,0,1,0,0,0]
  | 38 => [0,0,0,0,0,0,0,1]
  | 41 => [0,-1,0,0,-1,0,0,0]
  | 42 => [0,0,0,0,0,0,1,0]
  | 44 => [0,1,0,0,-1,0,0,0]
  | 49 => [0,0,-1,0,0,1,0,0]
  | 50 => [0,0,1,0,0,1,0,0]
  | 52 => [0,0,0,0,0,0,-1,0]
  | 56 => [0,0,0,0,0,0,0,-1]
  | _ => [0,0,0,0,0,0,0,0]

def entry (x i : Nat) : Int := (row x)[i]?.getD 0
def turn (x i : Nat) : Int :=
  (signs.map fun a => a.2 * entry (x ^^^ a.1) i).sum
def freq (i : Nat) : Int := if i < 3 then -4 else if i < 6 then 4 else 0
def gram (f : Nat → Int) (i j : Nat) : Int :=
  (words.map fun x => entry x i * f x * entry x j).sum

theorem dimension : words.length = 32 := by decide +kernel
theorem orthogonal : (cols.all fun i => cols.all fun j =>
    gram (fun _ => 1) i j == if i == j then (if i < 6 then 8 else 4) else 0) = true := by
  decide +kernel
theorem priceEigenvectors : (words.all fun x => cols.all fun i =>
    price x * entry x i == (if i < 6 then 2 else 4) * entry x i) = true := by
  decide +kernel
theorem turnEigenvectors : (words.all fun x => cols.all fun i =>
    turn x i == freq i * entry x i) = true := by
  decide +kernel
theorem deficit : (cols.all fun i => cols.all fun j =>
    16 * gram (fun x => 3 - (count x : Int)) i j ==
      freq i ^ 2 * gram (fun _ => 1) i j) = true := by
  decide +kernel


/- A 24 by 24 principal minor of [D,V]. Its inverse times 16 has integer entries. -/
def pivots : List Nat := [1, 2, 4, 7, 8, 11, 13, 14, 16, 19, 21, 22, 25, 31, 32, 35, 37, 38, 42, 47, 55, 59, 61, 62]
def inverseRows : List (List Int) :=
  [[0, 0, 0, 2, 3, 2, 0, 3, 3, 0, 2, 3, 2, 0, 0, 0, 0, 0, 0, 1, -1, 1, -1, 0],
   [0, 0, 0, 2, -3, -2, -3, 0, 0, 0, 0, 0, 0, -1, 3, 0, 3, 2, -2, 0, -1, -1, 0, 1],
   [0, 0, 0, 4, 0, 0, 0, 0, -3, -3, -2, 0, -2, -1, -3, -3, 0, -2, 2, 1, 0, 0, 1, -1],
   [-2, -2, -4, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [-3, 3, 0, 0, 0, 4, 0, 0, 0, 3, -2, 0, -2, 0, 0, -3, 0, 2, -2, 0, 0, 0, 0, 0],
   [-2, 2, 0, 0, -4, 0, 0, 0, 2, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [0, 3, 0, 0, 0, 0, 0, 0, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1, 0],
   [-3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 3, 0, 0, 0, 0, 0, 0, 0, 0, 1],
   [-3, 0, 3, 2, 0, -2, 3, 0, 0, 0, 4, 0, -4, 0, 0, 0, 3, -2, 2, 0, 0, 0, 0, 0],
   [0, 0, 3, 0, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, -1, 0, 0],
   [-2, 0, 2, 0, 2, 0, 0, 0, -4, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [-3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, -3, 0, 0, 0, 0, 0, 0, 0, 0, -1],
   [-2, 0, 2, 0, 2, 0, 0, 0, 4, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [0, -3, 3, 2, 0, 2, 0, -3, 0, 0, -2, 3, -2, 0, 0, 0, 0, 4, 4, 0, 0, 0, 0, 0],
   [0, 0, 3, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0],
   [0, -3, 0, 0, 0, 0, 0, 0, -3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 1, 0],
   [0, -2, 2, 0, -2, 0, 0, 0, 2, 0, 0, 0, 0, 0, -4, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [0, 2, -2, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0, 0, -4, 0, 0, 0, 0, 0, 0, 0, 0, 0],
   [-1, 0, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0],
   [1, 1, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0],
   [-1, 1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0],
   [1, 0, -1, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0, 0, 0],
   [0, -1, 1, 0, 0, 0, 0, -1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]

def signedEntry (x y : Nat) : Int :=
  (signs.map fun a => if (x ^^^ y) == a.1 then a.2 else 0).sum
def minorColumns : List (List Int) := pivots.map fun y =>
  pivots.map fun x => (price x - price y) * signedEntry x y
def product : List (List Int) := inverseRows.map fun r =>
  minorColumns.map fun c => (List.zipWith (· * ·) r c).sum
theorem minorShape :
    (pivots.length == 24 && pivots.all (words.contains ·) &&
     inverseRows.length == 24 && inverseRows.all (fun r => r.length == 24)) = true := by
  decide +kernel
theorem rightCertificate : product = (List.range 24).map (fun i =>
    (List.range 24).map fun j => if i == j then (16 : Int) else 0) := by
  decide +kernel

open Lean.Grind
theorem echo {R : Type} [CommRing R] (z : R) :
    (1+z)*(64-31*z+96*z^2-31*z^3+64*z^4) =
    64+33*z+65*z^2+65*z^3+33*z^4+64*z^5 := by grind

theorem support {U : Type} (C P : U → U) (zero : U)
    (kills : ∀ v, C (P v) = zero) (fixes : ∀ v, C v = zero → P v = v) :
    (∀ v, P (P v) = P v) ∧ (∀ v, C v = zero ↔ ∃ w, P w = v) := by
  refine ⟨fun v => fixes (P v) (kills v), fun v => ⟨fun h => ⟨v, fixes v h⟩, ?_⟩⟩
  rintro ⟨w, rfl⟩
  exact kills w

end LinkReturn
#print axioms LinkReturn.dimension
#print axioms LinkReturn.orthogonal
#print axioms LinkReturn.priceEigenvectors
#print axioms LinkReturn.turnEigenvectors
#print axioms LinkReturn.deficit
#print axioms LinkReturn.echo
#print axioms LinkReturn.support

#print axioms LinkReturn.minorShape
#print axioms LinkReturn.rightCertificate
