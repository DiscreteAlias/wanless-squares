import Wanless.Ordinary
namespace Wanless
set_option autoImplicit false
variable {n i j : Nat} {A : Matrix}

/-- A five-overlap partner leaves one column of i outside its support.
Count the users of this column in addition to the entire partner class.
Only twins of i can contribute zero among those six users. -/
theorem five_floor (r : Regular n 6 A) (hi : i < n) (hj : j < n)
    (e : common n A i j = 5) :
    5*multiplicity n A j + 30 ≤ rowCost n A i + 5*multiplicity n A i := by
  have t : total n (outside A j i) = 1 := by rw [outside_total r hi,common_symm,e]
  obtain ⟨k,hk,occ⟩ := find_pos (n := n) (f := outside A j i) (by omega)
  have pair : bit A i k = 1 ∧ bit A j k = 0 := by
    unfold outside joint bit at occ
    unfold bit
    cases b : A i k <;> cases c : A j k <;> simp [b,c] at *
  have chk : ∀ a ∈ List.range 7, 0 < a → 5 ≤ fee a + 5*(if a = 6 then 1 else 0) := by
    decide +kernel
  have le : ∀ v, v < n → 5*cls n A j v + 5*bit A v k ≤
      fee (common n A i v) + 5*cls n A i v := by
    intro v hv
    by_cases tv : cls n A j v = 1
    · have he : common n A i v = 5 := by
        rw [common_symm n A i v, cls_common r hj hv tv, common_symm n A j i,e]
      rw [tv,he,cls_row r hj hv tv k hk,pair.2,show fee 5 = 5 by decide]
      omega
    have z : cls n A j v = 0 := by have := cls_le n A j v; omega
    have l := bit_bound A v k
    rw [z,Nat.mul_zero,Nat.zero_add]
    by_cases b : bit A v k = 0
    · omega
    have b1 : bit A v k = 1 := by omega
    rw [b1,Nat.mul_one]
    exact chk _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le r hi v)))
      (common_mem hk pair.1 b1)
  have all := total_mono le
  rw [total_add,total_add,total_scale,total_scale,total_scale,r.2 k hk] at all
  exact all

theorem rate_positive : ∀ t ∈ List.range 6, ∀ s ∈ List.range 6, ∀ a ∈ List.range 7,
    0 < rate t s a → 3 ≤ s ∧ 2 ≤ a ∧ a < 6 := by decide +kernel

/-- A payment at overlap five precludes payment to a second class. -/
theorem five_pay (w : Free n A) (hi : i < n) (hj : j < n)
    (e : common n A i j = 5) (big : 3 ≤ multiplicity n A j) :
    outgoing n A i ≤ rate (multiplicity n A i) (multiplicity n A j) 5 * multiplicity n A j := by
  change total n (pay n A i) ≤ _ * total n (cls n A j)
  rw [← total_scale]
  apply total_mono
  intro v hv
  by_cases tv : cls n A j v = 1
  · have he : common n A i v = 5 := by
      rw [common_symm n A i v,cls_common w.r hj hv tv,common_symm n A j i,e]
    unfold pay
    rw [he,cls_mult w.r hj hv tv,tv,Nat.mul_one]
    exact Nat.le_refl _
  by_cases positive : 0 < pay n A i v
  · obtain ⟨sv,low,top⟩ := rate_positive _
      (List.mem_range.mpr (Nat.lt_succ_of_le (w.small _ hi))) _
      (List.mem_range.mpr (Nat.lt_succ_of_le (w.small _ hv))) _
      (List.mem_range.mpr (Nat.lt_succ_of_le (common_le w.r hi v))) positive
    have sep := separate_contacts w.r hi hj hv
      (cls_zero (by omega : common n A i j ≠ 6)) (cls_zero (Nat.ne_of_lt top))
      (by have := cls_le n A j v; omega) (by have := mult_pos w.r hi; omega)
    omega
  · omega

theorem five_sender (w : Free n A) (hi : i < n) (small : multiplicity n A i ≤ 2)
    (hj : j < n) (e : common n A i j = 5) (big : 3 ≤ multiplicity n A j) :
    reserve n A i := by
  apply small_sender small
  have lower := five_floor w.r hi hj e
  have upper := five_pay w hi hj e big
  have s := w.small j hj
  have nt := (w.bounded hi hj).2
  have m := mult_pos w.r hi
  have u : multiplicity n A i = 1 ∨ multiplicity n A i = 2 := by omega
  have v : multiplicity n A j = 3 ∨ multiplicity n A j = 4 := by omega
  rcases u with a|a <;> rcases v with b|b <;>
    rw [a,b] at upper <;> simp [rate] at upper <;> omega

theorem sender (w : Free n A) (hi : i < n) (small : multiplicity n A i ≤ 2) :
    reserve n A i := by
  by_cases e : ∃ j, j < n ∧ common n A i j = 5 ∧ 3 ≤ multiplicity n A j
  · obtain ⟨j,hj,hc,hb⟩ := e
    exact five_sender w hi small hj hc hb
  by_cases f : ∃ j, j < n ∧ common n A i j = 4 ∧ multiplicity n A j = 5
  · obtain ⟨j,hj,hc,hb⟩ := f
    exact four_to_five w hi hj hc hb
  exact ordinary_sender w hi small
    (fun j hj hc => Nat.lt_of_not_ge fun hb => e ⟨j,hj,hc,hb⟩)
    (fun j hj hc hb => f ⟨j,hj,hc,hb⟩)

end Wanless
