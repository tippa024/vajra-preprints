import Std

/-!
Unit vector flows, with all scalar products scaled by four.
Only the scalar consequences of a Hilbert space are needed. Even a symmetric
indefinite kernel satisfying these relations obeys the obstruction.
All graph variables range over arbitrary types. No cardinality cutoff is used.
-/

namespace UnitFlows
open Lean.Grind

structure Network (V : Type) where
  Adj : V → V → Prop
  flip : ∀ {x y}, Adj x y → Adj y x
  noLoop : ∀ x, ¬ Adj x x
  cubic : ∀ x, ∃ a b c, Adj x a ∧ Adj x b ∧ Adj x c ∧ a ≠ b ∧ a ≠ c ∧ b ≠ c ∧
    ∀ y, Adj x y → (y = a ∨ y = b ∨ y = c)
  connected : ∀ (S : V → Prop) (x : V), S x →
    (∀ i j, S i → Adj i j → S j) → ∀ j, S j

variable {V R : Type}
def Complete (g : Network V) : Prop := ∀ i j, i ≠ j → g.Adj i j

theorem wedge (g : Network V) (h : ¬ Complete g) :
    ∃ a b c, g.Adj a b ∧ g.Adj a c ∧ b ≠ c ∧ ¬ g.Adj b c := by
  apply Classical.byContradiction
  intro no
  apply h
  intro i j ij
  have reach := g.connected (fun t => i = t ∨ g.Adj i t) i (Or.inl rfl)
  have step : ∀ x y, (i=x ∨ g.Adj i x) → g.Adj x y → (i=y ∨ g.Adj i y) := by
    intro x y hx xy
    rcases hx with eq | hix
    · exact Or.inr (eq.symm ▸ xy)
    · by_cases he : i = y
      · exact Or.inl he
      · exact Or.inr (Classical.byContradiction fun hi =>
          no ⟨x,i,y,g.flip hix,xy,he,hi⟩)
  exact (reach step j).resolve_left ij

theorem completeSize (g : Network V) (h : Complete g) (x : V) :
    ∃ a b c, x ≠ a ∧ x ≠ b ∧ x ≠ c ∧ a ≠ b ∧ a ≠ c ∧ b ≠ c ∧
      ∀ y, y=x ∨ y=a ∨ y=b ∨ y=c := by
  obtain ⟨a,b,c,ha,hb,hc,ab,ac,bc,all⟩ := g.cubic x
  refine ⟨a,b,c,?_,?_,?_,ab,ac,bc,?_⟩
  · exact fun eq => g.noLoop x (eq.symm ▸ ha)
  · exact fun eq => g.noLoop x (eq.symm ▸ hb)
  · exact fun eq => g.noLoop x (eq.symm ▸ hc)
  · intro y
    by_cases eq : y = x
    · exact Or.inl eq
    · exact Or.inr (all y (h x y (Ne.symm eq)))

theorem pairAt (g : Network V) {a b c : V} (hb : g.Adj a b)
    (hc : g.Adj a c) (_bc : b ≠ c) : ∃ d, g.Adj a d ∧ b ≠ d ∧ c ≠ d := by
  obtain ⟨i,j,k,ai,aj,ak,ij,ik,jk,all⟩ := g.cubic a
  have hi := all b hb
  have hj := all c hc
  by_cases h : b ≠ i ∧ c ≠ i
  · exact ⟨i,ai,h⟩
  by_cases h' : b ≠ j ∧ c ≠ j
  · exact ⟨j,aj,h'⟩
  exact ⟨k,ak,by grind⟩

theorem restAt (g : Network V) {c a : V} (ha : g.Adj c a) :
    ∃ d e, g.Adj c d ∧ g.Adj c e ∧ a ≠ d ∧ a ≠ e ∧ d ≠ e := by
  obtain ⟨i,j,k,ci,cj,ck,ij,ik,jk,all⟩ := g.cubic c
  rcases all a ha with rfl | rfl | rfl
  · exact ⟨j,k,cj,ck,ij,ik,jk⟩
  · exact ⟨i,k,ci,ck,Ne.symm ij,jk,ik⟩
  · exact ⟨i,j,ci,cj,Ne.symm ik,Ne.symm jk,ij⟩

variable [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
  [Std.LawfulOrderLT R] [OrderedRing R]

structure Kernel (g : Network V) (R : Type) [CommRing R] where
  K : V → V → V → V → R
  diag : ∀ a b, g.Adj a b → K a b a b = 4
  sym : ∀ a b c d, g.Adj a b → g.Adj c d → K a b c d = K c d a b
  rev : ∀ a b c d, g.Adj a b → g.Adj c d → K a b d c = -K a b c d
  flow : ∀ u v a b c d, g.Adj u v → g.Adj a b → g.Adj a c → g.Adj a d →
    b ≠ c → b ≠ d → c ≠ d → K u v a b + K u v a c + K u v a d = 0

variable {g : Network V} (F : Kernel g R)
theorem angle {a b c : V} (ab : g.Adj a b) (ac : g.Adj a c)
    (bc : b ≠ c) : F.K a b a c = -2 := by
  obtain ⟨d,ad,bd,cd⟩ := pairAt g ab ac bc
  have h1 := F.flow a b a b c d ab ab ac ad bc bd cd
  have h2 := F.flow a c a b c d ac ab ac ad bc bd cd
  have h3 := F.flow a d a b c d ad ab ac ad bc bd cd
  rw [F.diag a b ab] at h1
  rw [F.diag a c ac,F.sym a c a b ac ab] at h2
  rw [F.diag a d ad,F.sym a d a b ad ab,F.sym a d a c ad ac] at h3
  grind

def Apart (a b c d : V) : Prop := a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d

theorem split {a b c : V} (ab : g.Adj a b) (ac : g.Adj a c)
    (bc : b ≠ c) (missing : ¬ g.Adj b c) :
    ∃ d e, g.Adj c d ∧ g.Adj c e ∧ Apart a b c d ∧ Apart a b c e ∧ d ≠ e ∧
       F.K a b c d + F.K a b c e = -2 := by
  obtain ⟨d,e,cd,ce,ad,ae,de⟩ := restAt g (g.flip ac)
  have hac : a ≠ c := fun eq => g.noLoop a (eq.symm ▸ ac)
  have bd : b ≠ d := fun eq => missing (eq.symm ▸ g.flip cd)
  have be : b ≠ e := fun eq => missing (eq.symm ▸ g.flip ce)
  refine ⟨d,e,cd,ce,⟨hac,ad,bc,bd⟩,⟨hac,ae,bc,be⟩,de,?_⟩
  have h := F.flow a b c a d e ab (g.flip ac) cd ce ad ae de
  rw [F.rev a b a c ab ac,angle F ab ac bc] at h
  grind

theorem disjointBound (h : ¬ Complete g) :
    ∃ a b c d, g.Adj a b ∧ g.Adj c d ∧ Apart a b c d ∧ F.K a b c d ≤ -1 := by
  obtain ⟨a,b,c,ab,ac,bc,miss⟩ := wedge g h
  obtain ⟨d,e,cd,ce,ap,ap',_,he⟩ := split F ab ac bc miss
  by_cases low : F.K a b c d ≤ -1
  · exact ⟨a,b,c,d,ab,cd,ap,low⟩
  · exact ⟨a,b,c,e,ab,ce,ap',by grind⟩

theorem completeZero (h : Complete g) {a b c d : V}
    (ab : g.Adj a b) (cd : g.Adj c d) (ap : Apart a b c d) :
    F.K a b c d = 0 := by
  obtain ⟨an,ad,bn,bd⟩ := ap
  have ac := h a c an
  have bc := h b c bn
  have hab : a ≠ b := fun eq => g.noLoop a (eq.symm ▸ ab)
  have fr := F.flow a b c a b d ab (g.flip ac) (g.flip bc) cd hab ad bd
  have r1 := F.rev a b a c ab ac
  have r2 := F.rev a b b c ab bc
  have r3 := F.rev b c b a bc (g.flip ab)
  have r4 := F.sym b c a b bc ab
  have r5 := angle F ab ac bn
  have r6 := angle F bc (g.flip ab) (Ne.symm an)
  grind


theorem rigidity (small : ∀ a b c d, g.Adj a b → g.Adj c d →
    Apart a b c d → -1 < F.K a b c d) (x : V) :
    Complete g ∧ (∃ a b c, x ≠ a ∧ x ≠ b ∧ x ≠ c ∧ a ≠ b ∧ a ≠ c ∧ b ≠ c ∧
      ∀ y, y=x ∨ y=a ∨ y=b ∨ y=c) := by
  have hc : Complete g := by
    apply Classical.byContradiction
    intro h
    obtain ⟨a,b,c,d,ab,cd,ap,le⟩ := disjointBound F h
    have := small a b c d ab cd ap
    grind
  exact ⟨hc, completeSize g hc x⟩

-- The two simultaneous response families on any pair with no shared
-- endpoint. plus8, minus8 are the two powers divided by the baseline
-- and then scaled by eight. The power formula is derived in section 2.
def plus8 (a b c d : V) := 8 + F.K a b c d
def minus8 (a b c d : V) := 8 - F.K a b c d

theorem powerGap (h : ¬ Complete g) :
    ∃ a b c d, g.Adj a b ∧ g.Adj c d ∧ Apart a b c d ∧
      plus8 F a b c d ≤ 7 ∧ 9 ≤ minus8 F a b c d := by
  obtain ⟨a,b,c,d,ab,cd,ap,le⟩ := disjointBound F h
  refine ⟨a,b,c,d,ab,cd,ap,?_,?_⟩
  · unfold plus8
    grind
  · unfold minus8
    grind

theorem flatPower (h : Complete g) {a b c d : V}
    (ab : g.Adj a b) (cd : g.Adj c d) (ap : Apart a b c d) :
    plus8 F a b c d = 8 ∧ minus8 F a b c d = 8 := by
  have hz := completeZero F h ab cd ap
  unfold plus8 minus8
  grind

-- The scalar stability step. These variables are UNSCALED products.
-- x,y,z are the three pairings in one star. r,s are the two disjoint ones.
theorem robust {x y z r s η : R} (h1 : x+y+1 ≤ η) (h2 : x+z+1 ≤ η)
    (h3 : -η ≤ y+z+1) (h4 : r+s-x ≤ η) :
    4*r ≤ 5*η-1 ∨ 4*s ≤ 5*η-1 := by grind

-- The high-girth tail estimate in units of 1/16.
-- t is the magnitude on an edge past shell 4, a and b are the two
-- neighboring signed magnitudes at one end. Paid edges are in the tail.
private theorem endpoint {t a b : R} (ht : 4 < t) (hs : a+b=t)
    (A B : Bool) (ha : A = false → a ≤ 1) (hb : B = false → b ≤ 1) :
    8 < (if A then a^2 else 0) + (if B then b^2 else 0) := by
  have p : 0 ≤ (t-4)^2 := OrderedRing.sq_nonneg
  have v : 0 ≤ (a-b)^2 := OrderedRing.sq_nonneg
  have q : 0 ≤ (a-3)^2 := OrderedRing.sq_nonneg
  have w : 0 ≤ (b-3)^2 := OrderedRing.sq_nonneg
  have ht2 : 16 < t^2 := by grind
  have id : t^2 + (a-b)^2 = 2*(a^2+b^2) := by rw [← hs]; grind
  cases A <;> cases B <;> simp_all <;> grind

theorem tail {t a b c d : R} (h : a+b=t) (h' : c+d=t)
    (A B C D : Bool) (ha : A = false → a ≤ 1) (hb : B = false → b ≤ 1)
    (hc : C = false → c ≤ 1) (hd : D = false → d ≤ 1)
    (budget : t^2 + ((if A then a^2 else 0) + (if B then b^2 else 0)) +
      ((if C then c^2 else 0) + (if D then d^2 else 0)) < 32) :
    t ≤ 4 := by
  by_cases ht : 4 < t
  · have h1 := endpoint ht h A B ha hb
    have h2 := endpoint ht h' C D hc hd
    have : 0 ≤ (t-4)^2 := OrderedRing.sq_nonneg
    grind
  · grind

-- K3,3. A left-right edge (i,j) is a product of two equilateral triples.
-- The signed row vectors b_i have squared norm six and sum to zero.
def b (i p : Fin 3) : Int := if i=p then 2 else -1
def tri (i k : Fin 3) : Int := b i 0*b k 0 + b i 1*b k 1 + b i 2*b k 2
def K33 (i j k l : Fin 3) := tri i k * tri j l

theorem realizes :
    (∀ p : Fin 3, b 0 p + b 1 p + b 2 p = 0) ∧
    (∀ i j : Fin 3, K33 i j i j = 36) ∧
    (∀ i j k l : Fin 3, i ≠ k → j ≠ l → K33 i j k l = 9) ∧
    (∀ i j k : Fin 3, K33 i j k 0 + K33 i j k 1 + K33 i j k 2 = 0) ∧
    (∀ i j k : Fin 3, K33 i j 0 k + K33 i j 1 k + K33 i j 2 k = 0) := by
  decide +kernel

#print axioms disjointBound
#print axioms completeZero
#print axioms rigidity
#print axioms realizes
#print axioms powerGap
#print axioms flatPower
#print axioms robust
#print axioms tail
end UnitFlows
