import Wanless.Patterns
namespace Wanless
set_option autoImplicit false

/-- All residual orders for a block-free input at or above the candidate score. -/
def residual : List Nat := [20,21,22,23,26,27,28,29,33,34,35,39,40,46]
def residualFree : List Nat := [21,22,28]

set_option maxRecDepth 12000
set_option maxHeartbeats 20000000

theorem min_charge : ∀ a ∈ candidates, 10 ≤ charge a := by decide +kernel

/-- Exhaust the short interval left by the coarse 10n estimate, using
the weaker mixed bound in all orders above 16. -/
theorem narrow : ∀ a ∈ candidates, ∀ n ∈ List.range 58,
    18 ≤ n → n * charge a ≤ H (n%6) → bound n (groupSize a) a ≤ H (n%6) →
    n ∈ residual ∧ ((groupSize a = 5 ∧ a = [5,1]) ∨ n ∈ residualFree) := by
  decide +kernel

theorem small_H (n : Nat) : H (n%6) ≤ 576 := by
  have t : ∀ j ∈ List.range 6, H j ≤ 576 := by decide
  exact t _ (List.mem_range.mpr (by omega))

end Wanless
