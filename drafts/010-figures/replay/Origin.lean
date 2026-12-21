import Std

/- Binary K4. Bits in increasing order: 01,02,03,12,13,23.
   The columns (three lower, three upper) are scaled by sqrt 8.
   All equalities are integral. No spectral isolation claim. -/
namespace Preprint.Origin
set_option maxHeartbeats 14000000
set_option maxRecDepth 8000
abbrev Port := Fin 4
abbrev Edge := Fin 6
abbrev Axis := Fin 3
def row (a b c d e f : Int) (j : Edge) : Int :=
  match j.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | 4 => e | _ => f
def u (m : Nat) (j : Edge) : Int :=
  match m with
  | 1 => row 0 (-1) 1 0 1 1 j
  | 2 => row 1 0 (-1) 1 0 1 j
  | 4 => row (-1) 1 0 1 1 0 j
  | 8 => row (-1) (-1) 0 1 (-1) 0 j
  | 13 => row 0 1 0 0 (-1) 0 j
  | 14 => row 1 0 0 1 0 0 j
  | 16 => row 1 0 1 1 0 (-1) j
  | 19 => row 0 0 (-1) 0 0 (-1) j
  | 22 => row (-1) 0 0 1 0 0 j
  | 26 => row (-1) 0 0 1 0 0 j
  | 28 => row 1 0 0 1 0 0 j
  | 32 => row 0 (-1) (-1) 0 1 (-1) j
  | 35 => row 0 0 1 0 0 (-1) j
  | 37 => row 0 1 0 0 1 0 j
  | 41 => row 0 (-1) 0 0 (-1) 0 j
  | 44 => row 0 1 0 0 (-1) 0 j
  | 49 => row 0 0 (-1) 0 0 1 j
  | 50 => row 0 0 1 0 0 1 j
  | _ => 0
def B (a : Port) : Edge → Int :=
  match a.val with
  | 0 => row 1 1 1 0 0 0
  | 1 => row (-1) 0 0 1 1 0
  | 2 => row 0 (-1) 0 (-1) 0 1
  | _ => row 0 0 (-1) 0 (-1) (-1)
def n (m : Nat) (i : Edge) : Int :=
  Int.ofNat ((m / 2^i.val) % 2)
def sum6 (f : Edge → Int) : Int :=
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5
def cost (m : Nat) (a : Port) : Int :=
  ((sum6 (fun i => B a i ^ 2 * n m i)) - 1) ^ 2
def D (m : Nat) : Int :=
  cost m 0 + cost m 1 + cost m 2 + cost m 3
def step (m : Nat) (j i k : Edge) : Int :=
  let c := B 0 i * B 0 k + B 1 i * B 1 k +
           B 2 i * B 2 k + B 3 i * B 3 k
  c * u (m ^^^ 2^i.val ^^^ 2^k.val) j
def V (m : Nat) (j : Edge) : Int :=
  let p := step m j
  p 0 1 + p 0 2 + p 0 3 + p 0 4 + p 0 5 +
  p 1 2 + p 1 3 + p 1 4 + p 1 5 + p 2 3 +
  p 2 4 + p 2 5 + p 3 4 + p 3 5 + p 4 5
def sum64 (f : Nat → Int) : Int :=
  ((List.range 64).map f).sum
theorem gram : ∀ i j : Edge, sum64 (fun m => u m i*u m j) =
    if i=j then 8 else 0 := by decide
theorem defect : ∀ m : Fin 64, ∀ j : Edge,
    D m.val * u m.val j = 2 * u m.val j := by decide
theorem exchange : ∀ m : Fin 64, ∀ j : Edge,
    V m.val j = (if j.val < 3 then -4 else 4) * u m.val j :=
  by decide
def upper (i : Axis) : Edge := ⟨3+i.val,by omega⟩
def lower (i : Axis) : Edge := ⟨i.val,by omega⟩
def eps (k i j : Nat) : Int :=
  if i = (k+1)%3 ∧ j = (k+2)%3 then 1
  else if j = (k+1)%3 ∧ i = (k+2)%3 then -1 else 0
theorem alternating : ∀ e : Edge, ∀ i j : Axis,
    sum64 (fun m => u m (upper i)*n m e*u m (lower j)) =
    if e.val < 3 then eps e.val i.val j.val
    else -eps (5-e.val) i.val j.val := by decide

-- K6 := 6K for the uniformly split pair channel.
def K6 (a b : Port) : Int :=
  sum6 (fun i => (B a i)^2 * (B b i)^2)
def t (i : Port) (k : Nat) : Int := if i.val = 0 ∨ i.val = k+1 then 1 else -1
def threeG (a b : Port) : Int :=
  -3 + t a 0*t b 0 + t a 1*t b 1 + t a 2*t b 2
theorem fisher : ∀ a b : Port,
    K6 a b = (if a=b then 3 else 1) ∧
    12*(if a=b then 1 else 0) - 4*K6 a b = threeG a b :=
  by decide
#print axioms gram
#print axioms defect
#print axioms exchange
#print axioms alternating
#print axioms fisher
end Preprint.Origin
