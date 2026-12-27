import Wanless.Reduction
namespace Wanless
set_option autoImplicit false

/-- Geometry premise, proved by repair_proved in Repair.lean. A repaired smaller matrix must lose at most
224 squares. The allowed orders are listed by residual. -/
def Repair : Prop :=
  ∀ n ∈ residual, ∀ A, Regular n 6 A → ¬ HasBlock n A → HasChain n A →
    ∃ B, Regular (n-6) 6 B ∧ squares n A ≤ squares (n-6) B + 224

/-- Transfer premise, proved by transfer_proved in Complete.lean.
The induction uses only orders 21, 22 and 28. -/
def Transfer : Prop :=
  ∀ n ∈ residualFree, ∀ A, Regular n 6 A → ¬ HasBlock n A → ¬ HasChain n A →
     80*n ≤ 3*cost n A

theorem repair_improves {n : Nat} {A B : Matrix} (hn : 12 ≤ n)
    (r : Regular n 6 A) (rb : Regular (n-6) 6 B)
    (h : squares n A ≤ squares (n-6) B + 224) : cost (n-6) B + 4 ≤ cost n A := by
  have x := cost_identity r
  have y := cost_identity rb
  omega

theorem transfer_strict {n : Nat} {A : Matrix} (hn : n ∈ residualFree)
    (t : 80*n ≤ 3*cost n A) : H (n%6) < cost n A := by
  have lim : ∀ k ∈ residualFree, 3*H (k%6) < 80*k := by decide
  have := lim n hn
  omega

/-- Complete.lean applies this induction to both proved premises. -/
theorem conditional_degreeSix (repair : Repair) (transfer : Transfer) : DegreeSix := by
  intro n hn
  apply finish_at hn
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases low : n < 12
    · exact force_small hn low
    by_cases mid : n < 18
    · exact force_near (by omega) mid
    intro A r h
    have ih' := ih (n-6) (by omega) (by omega)
    by_cases b : HasBlock n A
    · exact force_block (by omega) r h b ih'
    obtain ⟨inside,why⟩ := obstruction (by omega) r b h
    by_cases c : HasChain n A
    · obtain ⟨B,rb,score⟩ := repair n inside A r b c
      have strict := repair_improves (by omega) r rb score
      have e : (n-6)%6 = n%6 := by omega
      have sb : cost (n-6) B ≤ H ((n-6)%6) := by rw [e]; omega
      have eq := (ih' B rb sb).cost_eq
      rw [(candidate (n-6) (by omega)).2,e] at eq
      omega
    · have free := why.resolve_left c
      have := transfer_strict free (transfer n free A r b c)
      omega

end Wanless
