import Wanless.Payments
namespace Wanless
set_option autoImplicit false
variable {n i j : Nat} {A : Matrix}

/-- The concentrated list with total contact mass b has as many maximum
digits as possible and one remainder. A checked one-digit comparison
will extend this lower bound to lists of arbitrary length. -/
def topDigit (s : Nat) := if s = 5 then 4 else 5
def credit (s a : Nat) := 6*fee a + rate 1 s a
def potential (s b : Nat) :=
  b / topDigit s * credit s (topDigit s) + credit s (b % topDigit s)

set_option maxHeartbeats 4000000 in
theorem credit_step : ∀ s ∈ [3,4,5], ∀ b ∈ List.range 19, ∀ a ∈ List.range 7,
    part a ≤ topDigit s → b + part a ≤ 18 →
    potential s (b+part a) ≤ potential s b + credit s a := by decide +kernel

theorem concentrated {s : Nat} (hs : s ∈ [3,4,5]) (c : Nat → Nat) (m : Nat)
    (h : ∀ j, j < m → c j ≤ 6 ∧ part (c j) ≤ topDigit s)
    (limit : total m (fun j => part (c j)) ≤ 18) :
    potential s (total m (fun j => part (c j))) ≤ total m (fun j => credit s (c j)) := by
  induction m with
  | zero =>
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hs
    simp only [total_zero]
    rcases hs with rfl|rfl|rfl <;> decide
  | succ m ih =>
    rw [total_succ] at limit
    rw [total_succ,total_succ]
    have h' := ih (fun j hj => h j (by omega)) (by omega)
    have t := h m (by omega)
    have v := credit_step s hs _ (List.mem_range.mpr (by
      change total m (fun j => part (c j)) < 19
      omega)) (c m) (List.mem_range.mpr (Nat.lt_succ_of_le t.1)) t.2 limit
    exact Nat.le_trans v (Nat.add_le_add_right h' _)

/-- Ordinary contacts receive the full rate. The only possible discounts
at overlap five arise when the two classes fill the shared columns. -/
theorem ordinary_credit : ∀ s ∈ [3,4,5], ∀ t ∈ List.range 6, ∀ a ∈ List.range 7,
    1 ≤ t → (0 < a → a < 6 → s+t ≤ 6) → (s = 5 → a ≠ 5) →
    (a = 5 → s+t ≠ 6) → part a ≤ topDigit s ∧ credit s a ≤ 6*fee a + rate t s a := by
  decide +kernel

theorem ordinary_receiver (w : Free n A) (hi : i < n) (big : 3 ≤ multiplicity n A i)
    (normal : ¬ ∃ j, j < n ∧ common n A i j = 5 ∧ multiplicity n A i + multiplicity n A j = 6) :
    reserve n A i := by
  apply large_receiver big
  have upper := w.small i hi
  have hs : multiplicity n A i ∈ [3,4,5] := by simp; omega
  have h : ∀ j, j < n →
      part (common n A i j) ≤ topDigit (multiplicity n A i) ∧
      credit (multiplicity n A i) (common n A i j) ≤ 6*fee (common n A i j) + pay n A j i := by
    intro j hj
    rw [received]
    exact ordinary_credit _ hs _
      (List.mem_range.mpr (Nat.lt_succ_of_le (w.small j hj)))
      _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le w.r hi j)))
      (mult_pos w.r hj) (w.cap hi hj) (w.bounded hi hj).1
      (fun e t => normal ⟨j,hj,e,t⟩)
  have mass := part_total w.r hi
  have lower := concentrated hs (common n A i) n
    (fun j hj => ⟨common_le w.r hi j,(h j hj).1⟩) (by omega)
  have known : ∀ s ∈ [3,4,5], 160 ≤ potential s (36-6*s) := by decide +kernel
  have k := known _ hs
  rw [show 36-6*multiplicity n A i = total n (fun j => part (common n A i j)) by omega] at k
  have step := total_mono (n := n) fun j hj => (h j hj).2
  rw [total_add,total_scale] at step
  exact Nat.le_trans k (Nat.le_trans lower step)

/-- Special contacts. Each copy of the five-overlap partner may lower
the 30-per-unit benchmark by the following amount. -/
def discount (s : Nat) := if s = 3 then 120 else 100

theorem saturated_receiver (w : Free n A) (hi : i < n) (big : 3 ≤ multiplicity n A i)
    (hj : j < n) (five : common n A i j = 5)
    (sat : multiplicity n A i + multiplicity n A j = 6) : reserve n A i := by
  apply large_receiver big
  have ns := (w.bounded hi hj).1
  have top := w.small i hi
  have casesS : multiplicity n A i = 3 ∨ multiplicity n A i = 4 := by omega
  have h : ∀ v, v < n → 30 * part (common n A i v) ≤
      6*fee (common n A i v) + pay n A v i + discount (multiplicity n A i)*cls n A j v := by
    intro v hv
    by_cases tv : cls n A j v = 1
    · have same : common n A i v = 5 := by
        rw [common_symm n A i v,cls_common w.r hj hv tv,common_symm n A j i,five]
      rw [received,cls_mult w.r hj hv tv,same,tv]
      rcases casesS with e|e
      · rw [e, show multiplicity n A j = 3 by omega]; decide
      · rw [e, show multiplicity n A j = 2 by omega]; decide
    by_cases ti : common n A i v = 6
    · rw [ti,show part 6 = 0 by decide]; omega
    have hcap := separate_contacts w.r hi hj hv
      (cls_zero (by omega : common n A i j ≠ 6)) (cls_zero ti)
      (by have := cls_le n A j v; omega) (by have := mult_pos w.r hv; omega)
    have small : common n A i v = 0 ∨ common n A i v = 1 := by omega
    rcases small with e|e <;> rw [e] <;> simp [fee,part] <;> omega
  have t := total_mono h
  rw [total_scale,total_add,total_add,total_scale,total_scale] at t
  change 30*total n (fun v => part (common n A i v)) ≤
    6*rowCost n A i + incoming n A i + discount (multiplicity n A i)*multiplicity n A j at t
  have mass := part_total w.r hi
  rcases casesS with e|e <;> rw [e] at t <;> simp [discount] at t <;> omega

theorem receiver (w : Free n A) (hi : i < n) (big : 3 ≤ multiplicity n A i) :
    reserve n A i := by
  by_cases h : ∃ j, j < n ∧ common n A i j = 5 ∧ multiplicity n A i + multiplicity n A j = 6
  · obtain ⟨j,hj,e,t⟩ := h
    exact saturated_receiver w hi big hj e t
  · exact ordinary_receiver w hi big h

end Wanless
