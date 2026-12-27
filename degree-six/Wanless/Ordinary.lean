import Wanless.Payments
namespace Wanless
set_option autoImplicit false
variable {n i : Nat} {A : Matrix}

def atFive (a : Nat) := if a = 5 then 1 else 0

theorem ordinary_single : ∀ s ∈ List.range 6, ∀ a ∈ List.range 7,
    (a = 5 → s < 3) → (a = 4 → s ≠ 5) →
    6*part a + rate 1 s a ≤ 6*fee a := by decide +kernel

theorem ordinary_pair : ∀ s ∈ List.range 6, ∀ a ∈ List.range 7,
    (a = 5 → s < 3) → (0 < a → a < 6 → 2+s ≤ 6) →
    10*part a + rate 2 s a ≤ 6*fee a + 20*atFive a := by decide +kernel

/-- Without the two special contact types, a singleton keeps at least
six units per contact incidence. A twin keeps ten with a discount of
twenty for each of at most four five-overlaps. -/
theorem ordinary_sender (w : Free n A) (hi : i < n) (small : multiplicity n A i ≤ 2)
    (low5 : ∀ j, j < n → common n A i j = 5 → multiplicity n A j < 3)
    (low4 : ∀ j, j < n → common n A i j = 4 → multiplicity n A j ≠ 5) :
    reserve n A i := by
  apply small_sender small
  have mass := part_total w.r hi
  have pos := mult_pos w.r hi
  have sizes : multiplicity n A i = 1 ∨ multiplicity n A i = 2 := by omega
  unfold outgoing rowCost
  rcases sizes with e|e
  · have h : ∀ j, j < n → 6*part (common n A i j) + pay n A i j ≤ 6*fee (common n A i j) := by
      intro j hj
      unfold pay
      rw [e]
      exact ordinary_single _ (List.mem_range.mpr (Nat.lt_succ_of_le (w.small _ hj)))
        _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le w.r hi j))) (low5 j hj) (low4 j hj)
    have t := total_mono h
    rw [total_add,total_scale,total_scale] at t
    omega
  · have h : ∀ j, j < n → 10*part (common n A i j) + pay n A i j ≤
        6*fee (common n A i j) + 20*atFive (common n A i j) := by
      intro j hj
      unfold pay
      rw [e]
      exact ordinary_pair _ (List.mem_range.mpr (Nat.lt_succ_of_le (w.small _ hj)))
        _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le w.r hi j))) (low5 j hj)
        (by rw [← e]; exact w.cap hi hj)
    have count : ∀ j, j < n → 5*atFive (common n A i j) ≤ part (common n A i j) := by
      intro j _
      unfold atFive part
      split <;> split <;> omega
    have c := total_mono count
    rw [total_scale] at c
    have t := total_mono h
    rw [total_add,total_add,total_scale,total_scale,total_scale] at t
    omega

/-- The donor uses four columns of a class of five. Those columns
are full, so every other external partner has overlap at most two. -/
theorem four_to_five (w : Free n A) (hi : i < n) {j : Nat} (hj : j < n)
    (a : common n A i j = 4) (s : multiplicity n A j = 5) : reserve n A i := by
  have tc := w.cap hi hj (by omega) (by omega)
  have ht : multiplicity n A i = 1 := by have := mult_pos w.r hi; omega
  apply small_sender (by omega)
  have h : ∀ v, v < n → 20*part (common n A i v) + pay n A i v ≤
      6*fee (common n A i v) + 88*cls n A j v := by
    intro v hv
    unfold pay
    rw [ht]
    by_cases tv : cls n A j v = 1
    · have he : common n A i v = 4 := by
        rw [common_symm n A i v, cls_common w.r hj hv tv,common_symm n A j i,a]
      rw [cls_mult w.r hj hv tv,s,he,tv]; decide
    have z : cls n A j v = 0 := by have := cls_le n A j v; omega
    have t : common n A i v ≤ 2 ∨ common n A i v = 6 := by
      by_cases e : common n A i v = 6
      · exact Or.inr e
      have cap := separate_contacts w.r hi hj hv (cls_zero (by omega : common n A i j ≠ 6))
        (cls_zero e) z (by have := mult_pos w.r hv; omega)
      omega
    have check : ∀ u ∈ List.range 6, ∀ b ∈ List.range 7, b ≤ 2 ∨ b = 6 →
        20*part b + rate 1 u b ≤ 6*fee b := by decide +kernel
    rw [z,Nat.mul_zero,Nat.add_zero]
    exact check _ (List.mem_range.mpr (Nat.lt_succ_of_le (w.small _ hv)))
      _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le w.r hi v))) t
  have sum := total_mono h
  rw [total_add,total_add,total_scale,total_scale,total_scale] at sum
  change total n (cls n A j) = 5 at s
  have mass := part_total w.r hi
  unfold outgoing rowCost
  omega

end Wanless
