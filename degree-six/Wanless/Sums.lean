import Wanless.Statement

namespace Wanless
set_option autoImplicit false

theorem total_congr {n : Nat} {u v : Nat → Nat}
    (h : ∀ i, i < n → u i = v i) : total n u = total n v := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [total_succ, total_succ, ih (fun i hi => h i (by omega)), h n (by omega)]

theorem total_mono {n : Nat} {u v : Nat → Nat}
    (h : ∀ i, i < n → u i ≤ v i) : total n u ≤ total n v := by
  induction n with
  | zero => exact Nat.le_refl _
  | succ n ih =>
    rw [total_succ, total_succ]
    exact Nat.add_le_add (ih (fun i hi => h i (by omega))) (h n (by omega))

theorem total_add (n : Nat) (u v : Nat → Nat) :
    total n (fun i => u i + v i) = total n u + total n v := by
  induction n with
  | zero => rfl
  | succ n ih => rw [total_succ, ih, total_succ, total_succ]; omega

theorem total_const (n c : Nat) : total n (fun _ => c) = n*c := by
  induction n with
  | zero => simp
  | succ n ih => rw [total_succ, ih, Nat.succ_mul]

theorem total_scale (n c : Nat) (u : Nat → Nat) :
    total n (fun i => c * u i) = c * total n u := by
  induction n with
  | zero => simp
  | succ n ih => rw [total_succ, ih, total_succ, Nat.mul_add]

theorem total_scale' (n c : Nat) (u : Nat → Nat) :
    total n (fun i => u i * c) = total n u * c := by
  induction n with
  | zero => simp
  | succ n ih => rw [total_succ, ih, total_succ, Nat.add_mul]

theorem total_swap (n m : Nat) (u : Nat → Nat → Nat) :
    total n (fun i => total m (u i)) =
    total m (fun j => total n fun i => u i j) := by
  induction n with
  | zero => simp [total_const]
  | succ n ih =>
    rw [total_succ, ih]
    simp only [total_succ, total_add]

theorem total_split (k m : Nat) (u : Nat → Nat) :
    total (k+m) u = total k u + total m (fun i => u (k+i)) := by
  induction m with
  | zero => simp
  | succ m ih => rw [Nat.add_succ, total_succ, ih, total_succ, Nat.add_assoc]

/-- Pair up the upper and lower triangles. The diagonal remains separate. -/
theorem triangle (n : Nat) (u : Nat → Nat → Nat) (hs : ∀ i j, u i j = u j i) :
    total n (fun i => total n (u i)) =
    2 * pairs n u + total n (fun i => u i i) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    unfold pairs at *
    have hr : total n (u n) = total n (fun i => u i n) :=
      total_congr fun i _ => hs n i
    rw [total_succ, total_succ n (u n)]
    simp only [total_succ, total_add, ih, hr]
    omega

end Wanless
