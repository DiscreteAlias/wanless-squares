import Wanless.Budgets
namespace Wanless
set_option autoImplicit false
variable {n d p i : Nat} {A : Matrix}

/-- At order ten, a row disjoint from the pivot costs at least 16 minus
the pivot cost. The only input beyond regularity is the three-row union bound. -/
theorem disjoint_four (r : Regular 10 4 A) (hp : p < 10) (hi : i < 10)
    (eq : common 10 A p i = 0) : 16 ≤ weight 10 4 A i + weight 10 4 A p := by
  have check : ∀ a ∈ List.range 5, ∀ b ∈ List.range 5,
      2 ≤ a+b → 8 ≤ q 4 a + 2*a + 2*b + q 4 b := by decide +kernel
  have h : total 10 (fun _ => 8) ≤ total 10 (fun j =>
      q 4 (common 10 A i j) + 2*common 10 A i j + 2*common 10 A p j + q 4 (common 10 A p j)) := by
    apply total_mono
    intro j hj
    have t := three_rows r hp hi hj
    rw [eq] at t
    exact check _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le r hi j)))
      _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le r hp j))) (by omega)
  simp only [total_const, total_add, total_scale, common_total r hi, common_total r hp] at h
  unfold weight
  omega

theorem eight_floor (r : Regular n d A) (hp : p < n) (hd : d = 4 ∨ d = 5)
    (hg : twins n d A p = d-1) (least : ∀ i, i < n → weight n d A p ≤ weight n d A i)
    (hm : 8 ≤ weight n d A p) :
    n*8 + (2*(d-1)-3)*weight n d A p ≤ loss n d A := by
  unfold weight loss
  rw [← total_const, ← total_scale, ← total_add]
  apply total_mono
  intro i hi
  have base := least i hi
  have top := common_le r hp i
  by_cases eq : common n A p i = d
  · rw [eq, show q d d = 0 by simp [q]]
    omega
  have hc := attachment r hp hd hg hi (Nat.lt_of_le_of_ne top eq)
  have check : ∀ k ∈ [4,5], ∀ a ∈ List.range k,
      q k a = 0 ∨ 8 + (2*(k-1)-3)*q k a ≤ 2*(k-1)*q k a := by decide +kernel
  rcases check d (by simp; omega) _ (List.mem_range.mpr (Nat.lt_of_le_of_ne top eq)) with h|h
  · rw [h]; omega
  · exact Nat.le_trans h hc

theorem low_four (r : Regular 10 4 A) (hp : p < 10)
    (hg : twins 10 4 A p = 3) (least : ∀ i, i < 10 → weight 10 4 A p ≤ weight 10 4 A i)
    (hm : 6 ≤ weight 10 4 A p) (hb : weight 10 4 A p < 8) : 99 ≤ loss 10 4 A := by
  have h : total 10 (fun i => 9 + 3*q 4 (common 10 A p i)) ≤
      total 10 (fun i => weight 10 4 A i + 3*full 4 (common 10 A p i)) := by
    apply total_mono
    intro i hi
    have top := common_le r hp i
    by_cases eq : common 10 A p i = 4
    · have := least i hi
      rw [eq, show q 4 4 = 0 by decide, show full 4 4 = 1 by decide]
      omega
    by_cases zero : common 10 A p i = 0
    · have := disjoint_four r hp hi zero
      rw [zero, show q 4 0 = 0 by decide]; omega
    have t := attachment r hp (Or.inl rfl) hg hi (Nat.lt_of_le_of_ne top eq)
    have e : 3 ≤ q 4 (common 10 A p i) := by
      have h : common 10 A p i = 1 ∨ common 10 A p i = 2 ∨ common 10 A p i = 3 := by omega
      rcases h with h|h|h <;> rw [h] <;> decide
    omega
  simp only [total_add, total_const, total_scale] at h
  change 10*9 + 3*weight 10 4 A p ≤ loss 10 4 A + 3*twins 10 4 A p at h
  omega

theorem bounded_complement (hd : d = 4 ∨ d = 5) (r : Regular (d+6) d A)
    (lim : loss (d+6) d A ≤ floorCost 6 d) :
    ∃ B, Equivalent (d+6) A (diag d B) := by
  obtain ⟨p,hp,least⟩ := least_index (d+6) (by omega) (weight (d+6) d A)
  by_cases big : d ≤ twins (d+6) d A p
  · exact isolate (by omega) r hp big
  have avg : (d+6) * weight (d+6) d A p ≤ loss (d+6) d A :=
    (total_const _ _).symm ▸ total_mono least
  have small : weight (d+6) d A p ≤ 2*d+1 := by
    rcases hd with rfl|rfl
    · rw [show floorCost 6 4 = 96 by decide] at lim; omega
    · rw [show floorCost 6 5 = 120 by decide] at lim; omega
  obtain ⟨hg,hm⟩ := budget r hp hd (by omega) small
  by_cases e : 8 ≤ weight (d+6) d A p
  · have v := eight_floor r hp hd hg least e
    rcases hd with rfl|rfl
    · rw [show floorCost 6 4 = 96 by decide] at lim; omega
    · rw [show floorCost 6 5 = 120 by decide] at lim; omega
  have ed : d = 4 := by omega
  subst d
  have v : 99 ≤ loss (4+6) 4 A := low_four r hp hg least hm (Nat.lt_of_not_ge e)
  rw [show floorCost 6 4 = 96 by decide] at lim
  omega

theorem hard_tail (hd : d = 4 ∨ d = 5) (r : Regular (d+6) d A)
    (lim : loss (d+6) d A ≤ floorCost 6 d) : Equivalent (d+6) A (E (d+6) d) := by
  obtain ⟨B,h⟩ := bounded_complement hd r lim
  have rb : Regular 6 d B := regular_diag.mp (h.symm.regular r)
  obtain ⟨lb,eq⟩ := dense rb (by omega) (by omega)
  rw [h.loss_eq d, loss_diag] at lim
  rw [E_diag 6 (by omega) (by omega)]
  exact h.trans ((eq (by omega)).extend d)

end Wanless
