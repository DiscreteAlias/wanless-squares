import Wanless
open Wanless
namespace Controls

/-! Ground truth controls. verify.py checks eight false variants in a separate file. -/
theorem singleBlock : squares 6 (runE 18 6 6) = 225 := by decide +kernel
theorem singletonCorner : bound 16 1 corner = 534 := by decide +kernel
theorem secondProfile : bound 16 2 [5,5,5,5,2,2] = 584 := by decide +kernel
theorem residual46 : 46 ∈ residual := by decide +kernel
theorem survivor46 : bound 46 5 [5,1] ≤ H (46%6) := by decide +kernel
theorem exclusion17 : H (17%6) < bound 17 5 [5,1] := by decide +kernel

/-! Check theorem shapes against the unfolded target. -/
theorem through19 (n : Nat) (lo : 6 ≤ n) (hi : n ≤ 19) (A : Matrix) (h : Regular n 6 A) :
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔
      ∃ p q : Perm n, ∀ i, i < n → ∀ j, j < n → A i j = E n 6 (p.toFun i) (q.toFun j)) :=
  through_nineteen lo hi A h

theorem reduction (h : ∀ n ∈ residual, ∀ A, Regular n 6 A → ¬ HasBlock n A →
    H (n%6) < cost n A) (n : Nat) (lo : 6 ≤ n) (A : Matrix) (r : Regular n 6 A) :
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔ Equivalent n A (E n 6)) :=
  finite_reduction.mpr h n lo A r

/-! Both closed proofs supply the original assertion with no extra inputs. -/
theorem repair : Repair := repair_proved
theorem transfer : Transfer := transfer_proved
theorem original : DegreeSix := degreeSix
theorem direct : DegreeSix := degreeSix_direct

theorem unfolded (n : Nat) (hn : 6 ≤ n) (A : Nat → Nat → Bool)
    (hr : ∀ i, i < n → total n (fun j => (A i j).toNat) = 6)
    (hc : ∀ j, j < n → total n (fun i => (A i j).toNat) = 6) :
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔
      ∃ p q : Perm n, ∀ i, i < n → ∀ j, j < n → A i j = E n 6 (p.toFun i) (q.toFun j)) :=
  degreeSix n hn A ⟨hr,hc⟩

theorem twinBudget : 6*40 = 160 + 4*rate 2 4 5 := by decide +kernel
theorem fiveBudget : 6*80 = 160 + 5*(rate 1 5 4 + rate 1 5 2) := by decide +kernel
theorem singleBudget : 160 ≤ 6*(fee 5 + fee 5 + fee 2) + 2*rate 1 4 5 := by decide +kernel

end Controls
