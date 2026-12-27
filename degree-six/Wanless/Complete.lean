import Wanless.Repair
import Wanless.Receivers
import Wanless.Five

namespace Wanless
set_option autoImplicit false

/-- The transfer inequality for every order, with no connectivity assumption. -/
theorem transfer_uniform {n : Nat} {A : Matrix} (r : Regular n 6 A)
    (b : ¬ HasBlock n A) (c : ¬ HasChain n A) : 80*n ≤ 3*cost n A := by
  have w : Free n A := ⟨r, small_of_no_block r b, c⟩
  apply conserve
  intro i hi
  by_cases small : multiplicity n A i ≤ 2
  · exact sender w hi small
  · exact receiver w hi (by omega)

theorem transfer_proved : Transfer := by
  intro n _ A r b c
  exact transfer_uniform r b c

/-- The all-order degree-six assertion, including both directions of equality. -/
theorem degreeSix : DegreeSix :=
  conditional_degreeSix repair_proved transfer_proved

/-- The numerical maximum and all its maximizers. -/
theorem degreeSix_exact (n : Nat) (hn : 6 ≤ n) (A : Matrix) (r : Regular n 6 A) :
    squares n A ≤ 225*(n/6-1) + M (n%6) ∧
    (squares n A = 225*(n/6-1) + M (n%6) ↔ Equivalent n A (E n 6)) := by
  have e := degreeSix n hn A r
  rw [candidate_score n hn] at e
  exact e

end Wanless
