module
public import Mathlib
@[expose] public section
noncomputable section

namespace Preprint.Recovery
def f (x : ℝ) := (1/3+x)*(1-(1/3+x))^2
def s2 (x y z : ℝ) := x^2+y^2+z^2
def s3 (x y z : ℝ) := x^3+y^3+z^3
def total (x y z : ℝ) := f x+f y+f z

theorem flat (x : ℝ) : f x=4/27-x^2+x^3 := by
  unfold f
  ring

theorem success (x y z : ℝ) :
    total x y z=4/9-s2 x y z+s3 x y z := by
  unfold total s2 s3
  rw [flat,flat,flat]
  ring

theorem centred (x y z : ℝ) (h : x+y+z=0) :
    f x-total x y z/3= -(x^2-s2 x y z/3)+s2 x y z*x/2 := by
  have hz : z = -x-y := by linarith
  rw [hz]
  unfold total f s2
  ring

theorem normIdentity (x y z : ℝ) (h : x+y+z=0) :
    let p := total x y z
    let u := s2 x y z
    (f x-p/3)^2+(f y-p/3)^2+(f z-p/3)^2 =
       u^2/6-u*s3 x y z+u^3/4 := by
  have hz : z = -x-y := by linarith
  rw [hz]
  dsimp [total,f,s2,s3]
  ring

theorem areaStep (x y z : ℝ) (h : x+y+z=0) (hp : total x y z ≠ 0) :
    let p := total x y z
    let u := s2 x y z
    let e := fun w => 2*(f w/p-1/3)
    p^2*(e x^2+e y^2+e z^2)=
      4*(u^2/6-u*s3 x y z+u^3/4) := by
  dsimp only
  have g := normIdentity x y z h
  dsimp only at g
  rw [←g]
  field_simp
  ring

#print axioms flat
#print axioms success
#print axioms centred
#print axioms normIdentity
#print axioms areaStep
end Preprint.Recovery
