import Std

/- Exact area comparisons for the tetrahedron. All denominators are
   cleared. W uses the rows (01,02,03,23,31,12) of a physical frame
   with null columns (1,t_a / sqrt 3), after multiplying mixed rows by
   sqrt 3 and spatial rows by 3. Columns follow lexicographic edge order.
   Nothing in this file assumes or proves a continuum field equation. -/
namespace Preprint.Areas
set_option maxHeartbeats 5000000
set_option maxRecDepth 8000
abbrev Port := Fin 4
abbrev Edge := Fin 6
abbrev Four := Port → Port → Int
abbrev Six := Edge → Edge → Int
def t (a : Port) (k : Nat) : Int :=
  if a.val = 0 ∨ a.val = k+1 then 1 else -1
def edge (i : Edge) : Port × Port :=
  match i.val with
  | 0 => (0,1)
  | 1 => (0,2)
  | 2 => (0,3)
  | 3 => (1,2)
  | 4 => (1,3)
  | _ => (2,3)
def gram3 (a b : Port) : Int :=
  -3 + t a 0*t b 0 + t a 1*t b 1 + t a 2*t b 2
def contrast4 (a b : Port) : Int := if a = b then 3 else -1
def minor (g : Four) (i j : Edge) : Int :=
  let (a,b) := edge i
  let (c,d) := edge j
  g a c * g b d - g a d * g b c
def one (i j : Edge) : Int := if i = j then 1 else 0
def M9 : Six := minor gram3
def P16 : Six := minor contrast4
def Q16 (i j : Edge) : Int := 16 * one i j - P16 i j
def mul (x y : Six) (i j : Edge) : Int :=
  x i 0*y 0 j + x i 1*y 1 j + x i 2*y 2 j +
  x i 3*y 3 j + x i 4*y 4 j + x i 5*y 5 j
def mix (d p : Int) (x y : Six) (i j : Edge) : Int :=
  d * x i j - p * y i j

theorem nullGram : ∀ a b : Port, gram3 a b = contrast4 a b - 3 :=
  by decide
theorem projections : ∀ i j : Edge,
    mul P16 P16 i j = 16 * P16 i j ∧
    mul Q16 Q16 i j = 16 * Q16 i j ∧
    mul P16 Q16 i j = 0 ∧ P16 i i = 8 ∧ Q16 i i = 8 :=
  by decide
theorem spectra : ∀ i j : Edge,
    mul P16 M9 i j = 16 * P16 i j ∧
    mul Q16 M9 i j = -48 * Q16 i j :=
  by decide
-- M9 = 9 M. Its scaled inverse satisfies K M9 = M9 K = 768 I,
-- where K = 16(3 P_spatial - P_mixed).
theorem areaInverse : ∀ i j : Edge,
    mul (mix 3 1 P16 Q16) M9 i j = 768 * one i j ∧
    mul M9 (mix 3 1 P16 Q16) i j = 768 * one i j :=
  by decide

theorem distribute (d p : Int) (x y z : Six) (i j : Edge) :
    mul (mix d p x y) z i j =
    d * mul x z i j - p * mul y z i j := by
  unfold mul mix
  grind
def leak4 (d p : Int) : Int := d - 3*p
-- For d nonzero, c = p/d and leakage is leak4 d p / (4d).
theorem recoveryDefect (d p : Int) (i j : Edge) :
    mul (mix d p P16 Q16) M9 i j =
      256*d*one i j - 16*leak4 d p*Q16 i j := by
  rw [distribute, (spectra i j).1, (spectra i j).2]
  unfold Q16 leak4
  grind
theorem fullRecovery (d p : Int) :
    (∀ i j, mul (mix d p P16 Q16) M9 i j = 256*d*one i j)
    ↔ leak4 d p = 0 := by
  constructor
  · intro h
    have h0 := h 0 0
    rw [recoveryDefect, show Q16 0 0 = 8 by decide] at h0
    omega
  · intro h i j
    rw [recoveryDefect,h]
    simp

def W (r i : Edge) : Int :=
  let (a,b) := edge i
  let k := r.val % 3
  let l := (k+1)%3
  let m := (k+2)%3
  if r.val < 3 then t b k - t a k
  else t a l*t b m - t a m*t b l
def tr (x : Six) : Six := fun i j => x j i
def mixed (i j : Edge) : Int := if i.val < 3 then one i j else 0
def space (i j : Edge) : Int := one i j - mixed i j
-- All 36 coefficients in the null-leg to orthonormal-frame change.
theorem areaFrame : ∀ i j : Edge,
    mul W (tr W) i j = 16*one i j ∧
    mul W P16 i j = 16 * (if i.val < 3 then 0 else W i j) ∧
    mul W Q16 i j = 16 * (if i.val < 3 then W i j else 0) :=
  by decide
theorem sectorReadout : ∀ i j : Edge,
    mul (mul W P16) (tr W) i j = 256 * space i j ∧
    mul (mul W Q16) (tr W) i j = 256 * mixed i j :=
  by decide

-- Undoing the two row scalings gives 16/9 and 16/3, respectively.
-- Their contraction with 9/8 and -9c/8 gives 2 and -6c.
def reading (d p s n : Int) : Int := 2*d*s - 6*p*n
theorem detuning (d p s n : Int) :
    reading d p s n = d*(2*s-2*n) + 2*leak4 d p*n := by
  unfold reading leak4
  grind
-- Invariant spatial-minus-mixed trace under a change of observer.
theorem observerAgreement (d p : Int) :
    (∀ s n u v, s-n = u-v → reading d p s n = reading d p u v)
    ↔ leak4 d p = 0 := by
  constructor
  · intro h
    have witness := h 4 8 5 9 (by decide)
    unfold reading at witness
    unfold leak4
    omega
  · intro h s n u v eq
    rw [detuning,detuning d p u v,h]
    grind
theorem sameCoefficient (d p : Int) :
    (∀ i j, mul (mix d p P16 Q16) M9 i j = 256*d*one i j) ↔
    (∀ s n u v, s-n = u-v → reading d p s n = reading d p u v) :=
  (fullRecovery d p).trans (observerAgreement d p).symm


/- Integer spinor calculation. The six unnormalized directions w_e are
   differences of sign rows, so the physical unit vectors are w_e / sqrt 8.
   A complex entry is a pair of integers. -/
abbrev Axis := Fin 3
abbrev Bit := Fin 2
abbrev Gauss := Int × Int
local instance : Add Gauss := ⟨fun x y => (x.1+y.1,x.2+y.2)⟩
local instance : Sub Gauss := ⟨fun x y => (x.1-y.1,x.2-y.2)⟩
local instance : Neg Gauss := ⟨fun x => (-x.1,-x.2)⟩
def w (e : Edge) (k : Axis) : Int :=
  t (edge e).2 k.val - t (edge e).1 k.val
def pair (a b : Axis) (i : Edge) : Int := w i a * w i b
theorem edgeFrame : ∀ a b : Axis,
    pair a b 0 + pair a b 1 + pair a b 2 +
    pair a b 3 + pair a b 4 + pair a b 5 =
      if a=b then 16 else 0 :=
  by decide
def times (x y : Gauss) : Gauss :=
  (x.1*y.1-x.2*y.2, x.1*y.2+x.2*y.1)
def bar (x : Gauss) : Gauss := (x.1,-x.2)
def timesI (x : Gauss) : Gauss := (-x.2,x.1)
def scale (r : Int) (x : Gauss) : Gauss := (r*x.1,r*x.2)
def sigma (a : Axis) (i j : Bit) : Gauss :=
  match a.val with
  | 0 => if i=j then (0,0) else (1,0)
  | 1 => if i=j then (0,0) else if i=0 then (0,-1) else (0,1)
  | _ => if i ≠ j then (0,0) else if i=0 then (1,0) else (-1,0)
def sigmaW (e : Edge) (i j : Bit) : Gauss :=
  scale (w e 0) (sigma 0 i j) + scale (w e 1) (sigma 1 i j) +
  scale (w e 2) (sigma 2 i j)
-- Coefficient of a matrix entry in row a, column k of the boost.
def column (a k : Axis) (i j : Bit) (e : Edge) : Gauss :=
  scale (w e k) (times (sigmaW e i 0) (sigma a 0 j) +
                 times (sigmaW e i 1) (sigma a 1 j))
def spin (a k : Axis) (i j : Bit) : Gauss :=
  let f := column a k i j
  f 0 + f 1 + f 2 + f 3 + f 4 + f 5
def orient (k a : Axis) (i j : Bit) : Gauss :=
  if k=a then (0,0)
  else scale (if (k.val+1)%3=a.val then 1 else -1)
             (sigma ⟨(3-k.val-a.val)%3, by omega⟩ i j)
-- Twice the Hermitian imaginary part of C and of -iC, respectively.
-- Divide by 16 for the physical responses, including normalization of w.
theorem spinorRead : ∀ a k : Axis, ∀ i j : Bit,
    -timesI (spin a k i j - bar (spin a k j i)) =
        scale 32 (orient k a i j) ∧
    -(spin a k i j + bar (spin a k j i)) =
        (if k=a ∧ i=j then (-32,0) else (0,0)) :=
  by decide

#print axioms nullGram
#print axioms projections
#print axioms spectra
#print axioms areaInverse
#print axioms distribute
#print axioms recoveryDefect
#print axioms fullRecovery
#print axioms areaFrame
#print axioms sectorReadout
#print axioms detuning
#print axioms observerAgreement
#print axioms sameCoefficient
#print axioms edgeFrame
#print axioms spinorRead
end Preprint.Areas
