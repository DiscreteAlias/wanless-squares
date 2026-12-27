import Wanless.Counting
namespace Wanless
set_option autoImplicit false
set_option maxHeartbeats 8000000
set_option maxRecDepth 8000

/-- A structurally recursive evaluator, proved equivalent before it is used. -/
def runE : Nat → Nat → Nat → Matrix
  | 0, _, _ => fun _ _ => false
  | t+1, m, d =>
    if d = 0 ∨ m < d then fun _ _ => false
    else if 2*d ≤ m then
      fun i j => if i < d then decide (j < d)
                 else if j < d then false else runE t (m-d) d (i-d) (j-d)
    else fun i j => !(runE t m (m-d) i j)

theorem runE_correct {t m d : Nat} (h : m+d < t) : runE t m d = E m d := by
  induction t generalizing m d with
  | zero => omega
  | succ t ih =>
    rw [runE, E]
    split
    · rfl
    · split
      · rw [ih (m := m-d) (d := d) (by omega)]
      · rw [ih (m := m) (d := m-d) (by omega)]

/-- Finite base checks concern only the candidate. They do not compare it to arbitrary inputs. -/
def candidateTest (n : Nat) : Prop :=
  (∀ i ∈ List.range n, total n (bit (runE 18 n 6) i) = 6) ∧
  (∀ j ∈ List.range n, total n (fun i => bit (runE 18 n 6) i j) = 6) ∧
  cost n (runE 18 n 6) = H (n%6)

instance (n : Nat) : Decidable (candidateTest n) := by unfold candidateTest; infer_instance

theorem candidate_small {n : Nat} (h : 6 ≤ n) (b : n < 12) :
    Regular n 6 (E n 6) ∧ cost n (E n 6) = H (n%6) := by
  have hx : candidateTest n := by
    have he : n = 6 ∨ n = 7 ∨ n = 8 ∨ n = 9 ∨ n = 10 ∨ n = 11 := by omega
    rcases he with rfl|rfl|rfl|rfl|rfl|rfl <;> decide +kernel
  unfold candidateTest at hx
  rw [runE_correct (by omega)] at hx
  exact ⟨⟨fun i hi => hx.1 i (List.mem_range.mpr hi),
    fun j hj => hx.2.1 j (List.mem_range.mpr hj)⟩, hx.2.2⟩

end Wanless
