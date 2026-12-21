import Std
namespace Preprint.Pivot
set_option maxHeartbeats 5000000
set_option maxRecDepth 6000

-- The Jacobian from pivot.py scaled on the left by
-- diag(18,18,18,18/sqrt(2),18/sqrt(2),18/sqrt(2)).
abbrev Idx := Fin 6
def row (a b c d e f : Int) (i : Idx) : Int :=
  match i.val with
  | 0 => a | 1 => b | 2 => c | 3 => d | 4 => e | _ => f
def A (i : Idx) : Idx → Int :=
  match i.val with
  | 0 => row (-13) 5 5 (-4) 13 4
  | 1 => row (-13) (-4) 5 (-13) 4 (-5)
  | 2 => row (-4) 5 (-4) (-13) 13 (-5)
  | 3 => row (-4) (-4) (-4) 5 (-5) 4
  | 4 => row 5 (-4) (-4) 5 4 4
  | _ => row 5 (-4) (-4) (-4) (-5) 4
def B (i : Idx) : Idx → Int :=
  match i.val with
  | 0 => row (-2) (-2) (-2) (-13) 5 5
  | 1 => row 5 (-13) 5 1 (-17) 1
  | 2 => row 5 5 (-13) (-17) 1 1
  | 3 => row (-2) (-2) (-2) 5 5 (-13)
  | 4 => row 2 2 2 (-5) 13 (-5)
  | _ => row 13 (-5) (-5) (-1) (-1) 17

def prod (M N : Idx → Idx → Int) (i j : Idx) : Int :=
  ((List.finRange 6).map fun k => M i k * N k j).sum

theorem bothInverses : ∀ i j : Idx,
  prod A B i j = (if i = j then 162 else 0) ∧
  prod B A i j = (if i = j then 162 else 0) := by decide

-- Laplace expansion along the next row. list.erase removes one column.
def det : List Idx → List Idx → Int
  | [], _ => 1
  | i :: is, cols =>
    (cols.zipIdx.map fun (j,k) =>
      (if k % 2 = 0 then 1 else -1) * A i j * det is (cols.erase j)).sum

theorem determinant : det (List.finRange 6) (List.finRange 6) = -2125764 :=
  by decide

#print axioms bothInverses
#print axioms determinant
end Preprint.Pivot
