import Wanless

/-! Concrete sharpness checks. Each number is a row mask with bit j denoting
column j (zero based). The matrices are independent of the abstract proof. -/
namespace Witnesses
open Wanless
set_option autoImplicit false
set_option maxHeartbeats 18000000
set_option maxRecDepth 12000

def masks (rows : List Nat) : Matrix := fun i j => (rows[i]?.getD 0).testBit j

/-- Start with a 19 by 19 deficient matrix. Append a chain passing
through row and column zero, with columns 19 through 24 on the support.
The patched matrix deletes (8,8) and inserts (0,8) and (8,0). -/
def before := masks [524319,126,125,123,119,111,126,16128,8064,8064,8064,8064,8064,
  516096,516096,516096,516096,516096,508032,33030144,33030144,33030144,33030144,33030144,32505857]
def after := masks [287,126,125,123,119,111,126,16128,7809,8064,8064,8064,8064,
  516096,516096,516096,516096,516096,508032]
def four := masks [63,63,63,63,2079,2079,4032,4032,4032,4032,2016,2016]
def five := masks [63,63,63,63,63,3087,4032,4032,4032,4032,4032,1008]

def lines (n : Nat) (A : Matrix) :=
  (∀ i ∈ List.range n, total n (bit A i) = 6) ∧
  (∀ j ∈ List.range n, total n (fun i => bit A i j) = 6)
instance (n : Nat) (A : Matrix) : Decidable (lines n A) := by unfold lines; infer_instance

theorem regular {n : Nat} {A : Matrix} (h : lines n A) : Regular n 6 A :=
  ⟨fun i hi => h.1 i (List.mem_range.mpr hi), fun j hj => h.2 j (List.mem_range.mpr hj)⟩

theorem no_block {n : Nat} {A : Matrix} (r : Regular n 6 A) (hn : 6 ≤ n)
    (h : ∀ i ∈ List.range n, multiplicity n A i ≤ 5) : ¬ HasBlock n A := by
  rintro ⟨B,p,q,e⟩
  let i := p.inv 0
  have hi : i < n := p.backward _ (by omega)
  have pi : p.toFun i = 0 := p.right _ (by omega)
  have low : ∀ j, j < 6 → cls n A i (p.inv j) = 1 := by
    intro j hj
    apply if_pos
    rw [← common_self r hi]
    apply total_congr
    intro k hk
    unfold joint bit
    have bj : j < n := by omega
    rw [e i hi k hk,e _ (p.backward j bj) k hk,p.right _ bj,pi]
    simp [prepend,diag,hj]
  have t : total 6 (fun j => cls n A i (p.inv j)) = 6 :=
    (total_congr low).trans (by rw [total_const])
  have limit : total n (cls n A i) ≤ 5 := h i (List.mem_range.mpr hi)
  rw [← perm_sum p.rev] at limit
  change total n (fun j => cls n A i (p.inv j)) ≤ 5 at limit
  conv at limit => lhs; arg 1; rw [← Nat.add_sub_of_le hn]
  rw [total_split,t] at limit
  omega

theorem sharp_edit : Regular 25 6 before ∧ ¬HasBlock 25 before ∧ HasChain 25 before ∧
    damage 25 before 8 8 = 24 ∧ Regular 19 6 after ∧
    squares 25 before = 791 ∧ squares 19 after = 567 ∧
    squares 25 before = squares 19 after + 224 := by
  have r := regular (n := 25) (A := before) (by decide +kernel)
  have s := regular (n := 19) (A := after) (by decide +kernel)
  have c : cost 25 before = 586 := by decide +kernel
  have d : cost 19 after = 582 := by decide +kernel
  have x := cost_identity r
  have y := cost_identity s
  refine ⟨r, no_block r (by decide) (by decide +kernel), ?_, by decide +kernel, s,
    by omega, by omega, by omega⟩
  exact ⟨19, by decide, by decide +kernel, 24, by decide, by decide +kernel⟩

def testcase (A : Matrix) := lines 12 A ∧ cost 12 A = 320 ∧
  (∀ i ∈ List.range 12, multiplicity 12 A i ≤ 5) ∧
  (∀ i ∈ List.range 12, multiplicity 12 A i = 5 →
    ∀ j ∈ List.range 12, common 12 A i j ≠ 5)
instance (A : Matrix) : Decidable (testcase A) := by unfold testcase; infer_instance

theorem sharp_transfer (A : Matrix) (pick : A = four ∨ A = five) :
    Regular 12 6 A ∧ ¬HasBlock 12 A ∧ ¬HasChain 12 A ∧ 3*cost 12 A = 80*12 := by
  have t : testcase A := by rcases pick with rfl|rfl <;> decide +kernel
  obtain ⟨l,e,m,nc⟩ := t
  have r := regular l
  refine ⟨r,no_block r (by decide) m,?_,by omega⟩
  rintro ⟨i,hi,h,j,hj,c⟩
  exact nc i (List.mem_range.mpr hi) h j (List.mem_range.mpr hj) c

end Witnesses
