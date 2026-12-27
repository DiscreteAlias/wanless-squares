import Wanless.Counting
namespace Wanless
set_option autoImplicit false

def s (l : List Nat) (f : Nat → Nat) := (l.map f).sum
variable {l : List Nat} {u v : Nat → Nat}

@[simp] theorem s0 (u : Nat → Nat) : s [] u = 0 := rfl
@[simp] theorem sc (i : Nat) (l : List Nat) (u : Nat → Nat) :
    s (i::l) u = u i + s l u := by simp [s]

theorem s_congr (h : ∀ i ∈ l, u i = v i) : s l u = s l v := by
  induction l with
  | nil => rfl
  | cons i l ih => rw [sc, sc, h i (by simp), ih (fun j hj => h j (by simp [hj]))]

theorem s_le (h : ∀ i ∈ l, u i ≤ v i) : s l u ≤ s l v := by
  induction l with
  | nil => exact Nat.le_refl _
  | cons i l ih =>
    rw [sc, sc]
    exact Nat.add_le_add (h i (by simp)) (ih (fun j hj => h j (by simp [hj])))

theorem s_const (l : List Nat) (c : Nat) : s l (fun _ => c) = l.length*c := by
  induction l with
  | nil => simp
  | cons i l ih => rw [sc, ih, List.length_cons, Nat.succ_mul, Nat.add_comm]

theorem s_add (l : List Nat) (u v : Nat → Nat) :
    s l (fun i => u i + v i) = s l u + s l v := by
  induction l with
  | nil => rfl
  | cons i l ih => rw [sc, ih, sc, sc]; omega

theorem s_mul (l : List Nat) (c : Nat) (u : Nat → Nat) :
    s l (fun i => c * u i) = c * s l u := by
  induction l with
  | nil => simp
  | cons i l ih => rw [sc, ih, sc, Nat.mul_add]

theorem s_mul' (l : List Nat) (c : Nat) (u : Nat → Nat) :
    s l (fun i => u i * c) = s l u * c := by
  induction l with
  | nil => simp
  | cons i l ih => rw [sc, ih, sc, Nat.add_mul]

theorem s_swap (l r : List Nat) (u : Nat → Nat → Nat) :
    s l (fun i => s r (u i)) = s r (fun j => s l fun i => u i j) := by
  induction l with
  | nil => simp [s_const]
  | cons i l ih => simp only [sc, ih, s_add]

theorem s_map (l : List Nat) (u v : Nat → Nat) :
    s (l.map u) v = s l (fun i => v (u i)) := by
  simp [s, List.map_map, Function.comp_def]

theorem s_append (l r : List Nat) (f : Nat → Nat) :
    s (l ++ r) f = s l f + s r f := by
  induction l with
  | nil => simp
  | cons i xs ih => simp only [List.cons_append, sc, ih, Nat.add_assoc]

theorem s_range (n : Nat) (u : Nat → Nat) : s (List.range n) u = total n u := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.range_succ, s_append, ih, total_succ]
    simp

theorem s_single (i : Nat) (h : i ∈ l) (u : Nat → Nat) : u i ≤ s l u := by
  induction l with
  | nil => simp at h
  | cons a l ih =>
    rw [sc]
    rcases List.mem_cons.mp h with rfl|ht
    · omega
    · have := ih ht; omega

theorem total_s (n : Nat) (l : List Nat) (f : Nat → Nat → Nat) :
    total n (fun j => s l (fun i => f i j)) = s l (fun i => total n (f i)) := by
  simp only [← s_range, s_swap l (List.range n) f]

end Wanless
