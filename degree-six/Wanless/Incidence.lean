import Wanless.Assembly
namespace Wanless
set_option autoImplicit false
variable {n i j k p : Nat} {A B : Matrix}

def unitAt (i j : Nat) := if i = j then 1 else 0
theorem unit_sum (n : Nat) {i : Nat} (hi : i < n) : total n (unitAt i) = 1 :=
  (point_sum n i (fun _ => 1)).trans (if_pos hi)
theorem unit_eval {i : Nat} (hi : i < n) (u : Nat → Nat) :
    total n (fun k => unitAt i k * u k) = u i := by
  have := point_sum n i u
  rw [if_pos hi] at this
  rw [← this]
  exact total_congr fun k _ => by unfold unitAt; split <;> simp

theorem find_more {f g : Nat → Nat} (h : total n f < total n g) :
    ∃ i, i < n ∧ f i < g i := by
  apply Classical.byContradiction
  intro neg
  have bad : total n g ≤ total n f := total_mono fun i hi =>
    Nat.le_of_not_gt fun lt => neg ⟨i,hi,lt⟩
  omega

theorem find_pos {f : Nat → Nat} (h : 0 < total n f) : ∃ i, i < n ∧ 0 < f i := by
  apply find_more (f := fun _ => 0)
  simpa only [total_const,Nat.mul_zero]

theorem one_at {f : Nat → Nat} (h : total n f = 1) :
    ∃ i, i < n ∧ ∀ j, j < n → f j = unitAt i j := by
  obtain ⟨i,hi,e⟩ := find_pos (n := n) (f := f) (by omega)
  refine ⟨i, hi, fun j hj => (tight (u := unitAt i) (v := f) ?_ ((unit_sum n hi).trans h.symm) j hj).symm⟩
  intro k _
  unfold unitAt
  split
  · subst k; exact e
  · exact Nat.zero_le _

def cls (n : Nat) (A : Matrix) (p j : Nat) := if common n A p j = 6 then 1 else 0
theorem cls_le (n : Nat) (A : Matrix) (p j : Nat) : cls n A p j ≤ 1 := by
  unfold cls; split <;> decide
theorem cls_yes (r : Regular n 6 A) (hp : p < n) : cls n A p p = 1 :=
  if_pos (common_self r hp)
theorem cls_row (r : Regular n 6 A) (hp : p < n) (hi : i < n)
    (h : cls n A p i = 1) (j : Nat) (hj : j < n) : bit A i j = bit A p j := by
  have e : common n A p i = 6 := by unfold cls at h; split at h <;> omega
  exact congrArg Bool.toNat (same_row r hp hi e j hj)
theorem cls_common (r : Regular n 6 A) (hp : p < n) (hi : i < n)
    (h : cls n A p i = 1) (j : Nat) : common n A i j = common n A p j := by
  exact total_congr fun k hk => by unfold joint; rw [cls_row r hp hi h k hk]

theorem col_member (r : Regular n 6 A) (hp : p < n) (hk : k < n)
    (occ : bit A p k = 1) (hi : i < n) : cls n A p i ≤ bit A i k := by
  by_cases h : cls n A p i = 1
  · rw [cls_row r hp hi h k hk,h,occ]; exact Nat.le_refl _
  · have := cls_le n A p i; omega

theorem common_mem (hk : k < n)
    (a : bit A i k = 1) (b : bit A j k = 1) : 0 < common n A i j := by
  have h := point_le hk (joint A i j)
  change joint A i j k ≤ common n A i j at h
  unfold joint at h
  rw [a,b] at h
  omega

def Below (A B : Matrix) : Prop := ∀ i j, bit A i j ≤ bit B i j

theorem Below.trans {C : Matrix} (h : Below A B) (k : Below B C) : Below A C :=
  fun i j => Nat.le_trans (h i j) (k i j)

theorem Below.common_le (h : Below A B) (n i j : Nat) :
    common n A i j ≤ common n B i j :=
  total_mono fun k _ => Nat.mul_le_mul (h i k) (h j k)

end Wanless
