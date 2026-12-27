import Wanless.Permutation
import Wanless.Small

namespace Wanless
set_option autoImplicit false
variable {A B : Matrix} {m n i j d : Nat}

@[simp] theorem high_index (d k : Nat) : ¬ d+k < d := by omega
@[simp] theorem low_offset (d k : Nat) : d+k-d = k := by omega

def diag (d : Nat) (A : Matrix) : Matrix := fun i j =>
  if i < d then decide (j < d) else if j < d then false else A (i-d) (j-d)

theorem E_diag (m : Nat) (hd : 0 < d) (hm : d ≤ m) :
    E (d+m) d = diag d (E m d) := by
  rw [E, if_neg (by omega), if_pos (by omega)]
  rw [low_offset]
  rfl

theorem line_split (d m c : Nat) (u v : Nat → Nat)
    (hl : ∀ i, i < d → u i = c) (hr : ∀ i, u (d+i) = v i) :
    total (d+m) u = d*c + total m v := by
  rw [total_split, total_congr hl, total_const]
  exact congrArg _ (total_congr fun i _ => hr i)

theorem top_row (m : Nat) (A : Matrix) (hi : i < d) :
    total (d+m) (bit (diag d A) i) = d := by
  rw [line_split d m 1 _ (fun _ => 0) (by
    intro j hj; simp [bit, diag, hi, hj]) (by intro j; simp [bit, diag, hi])]
  simp [total_const]

theorem bottom_row (m : Nat) (A : Matrix) (i : Nat) :
    total (d+m) (bit (diag d A) (d+i)) = total m (bit A i) := by
  rw [line_split d m 0 _ (bit A i) (by
    intro j hj; simp [bit, diag, hj]) (by intro j; simp [bit, diag])]
  simp

theorem left_col (m : Nat) (A : Matrix) (hj : j < d) :
    total (d+m) (fun i => bit (diag d A) i j) = d := by
  rw [line_split d m 1 _ (fun _ => 0) (by
    intro i hi; simp [bit, diag, hi, hj]) (by intro i; simp [bit, diag, hj])]
  simp [total_const]

theorem right_col (m : Nat) (A : Matrix) (j : Nat) :
    total (d+m) (fun i => bit (diag d A) i (d+j)) = total m (fun i => bit A i j) := by
  rw [line_split d m 0 _ (fun i => bit A i j) (by
    intro i hi; simp [bit, diag, hi]) (by intro i; simp [bit, diag])]
  simp

theorem regular_diag : Regular (d+m) d (diag d A) ↔ Regular m d A := by
  constructor
  · intro r
    constructor
    · intro i hi
      rw [← bottom_row]
      exact r.1 _ (by omega)
    · intro j hj
      rw [← right_col]
      exact r.2 _ (by omega)
  · intro r
    constructor
    · intro i hi
      by_cases h : i < d
      · exact top_row _ _ h
      · obtain ⟨k, rfl⟩ : ∃ k, i = d+k := ⟨i-d, by omega⟩
        rw [bottom_row, r.1 _ (by omega)]
    · intro j hj
      by_cases h : j < d
      · exact left_col _ _ h
      · obtain ⟨k, rfl⟩ : ∃ k, j = d+k := ⟨j-d, by omega⟩
        rw [right_col, r.2 _ (by omega)]

theorem common_top (m : Nat) (A : Matrix) (hi : i < d) (hj : j < d) :
    common (d+m) (diag d A) i j = d := by
  unfold common
  rw [line_split d m 1 _ (fun _ => 0) (by
    intro k hk; simp [joint, bit, diag, hi, hj, hk])
    (by intro k; simp [joint, bit, diag, hi, hj])]
  simp [total_const]

theorem common_cross (m : Nat) (A : Matrix) (hi : i < d) (j : Nat) :
    common (d+m) (diag d A) i (d+j) = 0 := by
  unfold common
  rw [line_split d m 0 _ (fun _ => 0) (by
    intro k hk; simp [joint, bit, diag, hi, hk])
    (by intro k; simp [joint, bit, diag, hi])]
  simp [total_const]

theorem common_bottom (m : Nat) (A : Matrix) (i j : Nat) :
    common (d+m) (diag d A) (d+i) (d+j) = common m A i j := by
  unfold common
  rw [line_split d m 0 _ (joint A i j) (by
    intro k hk; simp [joint, bit, diag, hk])
    (by intro k; simp [joint, bit, diag])]
  simp


abbrev prepend := diag 6

theorem candidate_step (m : Nat) (hm : 6 ≤ m) :
    E (6+m) 6 = prepend (E m 6) := E_diag m (by decide) hm

theorem cost_prepend (m : Nat) (A : Matrix) : cost (6+m) (prepend A) = cost m A := by
  have hh : ∀ i, i < 6 → rowCost (6+m) (prepend A) i = 0 := by
    intro i hi
    unfold rowCost
    rw [line_split 6 m 0 _ (fun _ => 0) (by
      intro j hj; rw [common_top m A hi hj]; rfl)
      (by intro j; rw [common_cross m A hi j]; rfl)]
    simp [total_const]
  have ht : ∀ i, rowCost (6+m) (prepend A) (6+i) = rowCost m A i := by
    intro i
    unfold rowCost
    rw [line_split 6 m 0 _ (fun j => fee (common m A i j)) (by
      intro j hj; rw [common_symm, common_cross m A hj i]; rfl)
      (by intro j; rw [common_bottom])]
    simp
  unfold cost
  rw [line_split 6 m 0 _ _ hh ht]
  simp

end Wanless
