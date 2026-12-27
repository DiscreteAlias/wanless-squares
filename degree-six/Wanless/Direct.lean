import Wanless.Complete

/-! A second assembly with no reference to the list of fourteen orders.
The induction uses the same-order gain before deletion and only the
three local exceptions from the original global estimate. -/
namespace Wanless
set_option autoImplicit false

theorem strict_cutoff {n : Nat} (hn : 12 ≤ n)
    (apart : ¬ (n = 14 ∨ n = 15 ∨ n = 16)) :
    3*H (n%6) < 80*n := by
  have casesR : n%6 = 0 ∨ n%6 = 1 ∨ n%6 = 2 ∨ n%6 = 3 ∨ n%6 = 4 ∨ n%6 = 5 := by omega
  rcases casesR with e|e|e|e|e|e <;> rw [e] <;> simp only [H] <;> omega

theorem direct_force (n : Nat) (hn : 6 ≤ n) : Force n := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases small : n < 12
    · exact force_small hn small
    have large : 12 ≤ n := by omega
    have prev := ih (n-6) (by omega) (by omega)
    intro A r lim
    by_cases block : HasBlock n A
    · exact force_block large r lim block prev
    by_cases chain : HasChain n A
    · obtain ⟨M,rM,bM,better⟩ := repair_gain large r block chain
      have old := cost_identity r
      have new := cost_identity rM
      have e := force_block large rM (by omega) bM prev
      have equal := e.cost_eq.trans (candidate n hn).2
      omega
    by_cases localOrder : n = 14 ∨ n = 15 ∨ n = 16
    · have strict := three_orders r (small_of_no_block r block) localOrder
      omega
    have bound := transfer_uniform r block chain
    have cutoff := strict_cutoff large localOrder
    omega

theorem degreeSix_direct : DegreeSix := fun n hn => finish_at hn (direct_force n hn)

end Wanless
