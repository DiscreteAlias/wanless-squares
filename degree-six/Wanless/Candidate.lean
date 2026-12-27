import Wanless.Block
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A B : Matrix}

def liftIndex (d : Nat) (p : Nat → Nat) (i : Nat) := if i < d then i else d + p (i-d)

theorem lift_bound {d : Nat} {p : Nat → Nat} (h : ∀ i, i < n → p i < n)
    (i : Nat) (hi : i < d+n) : liftIndex d p i < d+n := by
  unfold liftIndex
  split
  · omega
  · have := h (i-d) (by omega); omega

theorem lift_inverse {d : Nat} {p q : Nat → Nat} (h : ∀ i, i < n → q (p i) = i)
    (i : Nat) (hi : i < d+n) : liftIndex d q (liftIndex d p i) = i := by
  by_cases hl : i < d
  · simp [liftIndex, hl]
  · simp [liftIndex, hl, h (i-d) (by omega)]
    omega

def Perm.extend (d : Nat) (p : Perm n) : Perm (d+n) :=
  ⟨liftIndex d p.toFun, liftIndex d p.inv, lift_bound p.forward, lift_bound p.backward,
   lift_inverse p.left, lift_inverse p.right⟩

theorem Equivalent.extend (d : Nat) (h : Equivalent n A B) :
    Equivalent (d+n) (diag d A) (diag d B) := by
  obtain ⟨p,q,e⟩ := h
  refine ⟨p.extend d,q.extend d, fun i hi j hj => ?_⟩
  change diag d A i j = diag d B (liftIndex d p.toFun i) (liftIndex d q.toFun j)
  by_cases h1 : i < d <;> by_cases h2 : j < d <;> simp [diag, liftIndex, h1, h2]
  exact e _ (by omega) _ (by omega)

theorem same_residue (m : Nat) : (6+m) % 6 = m % 6 := by omega

theorem candidate (n : Nat) (hn : 6 ≤ n) :
    Regular n 6 (E n 6) ∧ cost n (E n 6) = H (n%6) := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases small : n < 12
    · exact candidate_small hn small
    · obtain ⟨m, hm, rfl⟩ : ∃ m, 6 ≤ m ∧ n = 6+m := ⟨n-6, by omega, by omega⟩
      rw [candidate_step m hm, regular_diag, cost_prepend, same_residue]
      exact ih m (by omega) hm

theorem optimum_balance (n : Nat) (hn : 6 ≤ n) :
    H (n%6) + 4 * optimum n = 150*n := by
  unfold optimum
  have hx : n%6 = 0 ∨ n%6 = 1 ∨ n%6 = 2 ∨ n%6 = 3 ∨ n%6 = 4 ∨ n%6 = 5 := by omega
  rcases hx with h|h|h|h|h|h <;> rw [h] <;> simp only [H, M] <;> omega

theorem candidate_score (n : Nat) (hn : 6 ≤ n) :
    squares n (E n 6) = optimum n := by
  obtain ⟨r, h⟩ := candidate n hn
  have := optimum_balance n hn
  have hi := cost_identity r
  omega

theorem equality_if_equivalent (hn : 6 ≤ n) (h : Equivalent n A (E n 6)) :
    Regular n 6 A ∧ squares n A = optimum n := by
  have r := h.regular (candidate n hn).1
  exact ⟨r, (h.squares_eq r).trans (candidate_score n hn)⟩

/-- Moving an isolated six-by-six block to the first coordinates is
built into this predicate. No ordering of either index set is assumed. -/
def HasBlock (n : Nat) (A : Matrix) := ∃ B, Equivalent n A (prepend B)

theorem delete_block {m : Nat} (hm : 6 ≤ m) (r : Regular (6+m) 6 A)
    (b : HasBlock (6+m) A) :
    ∃ B, Regular m 6 B ∧ cost (6+m) A = cost m B ∧
      (Equivalent m B (E m 6) → Equivalent (6+m) A (E (6+m) 6)) := by
  obtain ⟨B,h⟩ := b
  refine ⟨B, regular_diag.mp (h.symm.regular r),
    h.cost_eq.trans (cost_prepend m B), fun w => ?_⟩
  rw [candidate_step m hm]
  exact h.trans (w.extend 6)

end Wanless
