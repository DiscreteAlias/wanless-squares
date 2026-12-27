import Wanless
import Controls
import Witnesses
open Wanless
namespace Independent
set_option autoImplicit false

/- Fix the numerical maximum, all six constants and the full equality condition in one type. -/
def expected (r : Nat) : Nat :=
  match r with
  | 0 => 225
  | 1 => 210
  | 2 => 204
  | 3 => 216
  | 4 => 231
  | _ => 300
def maxN (n : Nat) : Nat := 225*(n / 6 - 1) + expected (n%6)

theorem numeric (n : Nat) (hn : 6 ≤ n) (A : Nat → Nat → Bool)
  (hr : ∀ i, i < n → Wanless.total n (fun j => (A i j).toNat) = 6)
  (hc : ∀ j, j < n → Wanless.total n (fun i => (A i j).toNat) = 6) :
  Wanless.squares n A ≤ maxN n ∧
  (Wanless.squares n A = maxN n ↔ ∃ p q : Wanless.Perm n, ∀ i, i < n →
    ∀ j, j < n → A i j = Wanless.E n 6 (p.toFun i) (q.toFun j)) :=
  Wanless.degreeSix_exact n hn A ⟨hr,hc⟩

/- Each name below must have the expected type. -/
theorem singleBlock : squares 6 (runE 18 6 6) = 225 := Controls.singleBlock

theorem singletonCorner : bound 16 1 corner = 534 := Controls.singletonCorner

theorem secondProfile : bound 16 2 [5,5,5,5,2,2] = 584 := Controls.secondProfile

theorem residual46 : 46 ∈ residual := Controls.residual46

theorem survivor46 : bound 46 5 [5,1] ≤ H (46%6) := Controls.survivor46

theorem exclusion17 : H (17%6) < bound 17 5 [5,1] := Controls.exclusion17

theorem through19 (n : Nat) (lo : 6 ≤ n) (hi : n ≤ 19) (A : Matrix) (h : Regular n 6 A) :
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔
      ∃ p q : Perm n, ∀ i, i < n → ∀ j, j < n → A i j = E n 6 (p.toFun i) (q.toFun j)) := Controls.through19 n lo hi A h

theorem reduction (h : ∀ n ∈ residual, ∀ A, Regular n 6 A → ¬ HasBlock n A →
    H (n%6) < cost n A) (n : Nat) (lo : 6 ≤ n) (A : Matrix) (r : Regular n 6 A) :
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔ Equivalent n A (E n 6)) := Controls.reduction h n lo A r

theorem repair : Repair := Controls.repair

theorem transfer : Transfer := Controls.transfer

theorem original : DegreeSix := Controls.original

theorem direct : DegreeSix := Controls.direct

theorem unfolded (n : Nat) (hn : 6 ≤ n) (A : Nat → Nat → Bool)
    (hr : ∀ i, i < n → total n (fun j => (A i j).toNat) = 6)
    (hc : ∀ j, j < n → total n (fun i => (A i j).toNat) = 6) :
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔
      ∃ p q : Perm n, ∀ i, i < n → ∀ j, j < n → A i j = E n 6 (p.toFun i) (q.toFun j)) := Controls.unfolded n hn A hr hc

theorem twinBudget : 6*40 = 160 + 4*rate 2 4 5 := Controls.twinBudget

theorem fiveBudget : 6*80 = 160 + 5*(rate 1 5 4 + rate 1 5 2) := Controls.fiveBudget

theorem singleBudget : 160 ≤ 6*(fee 5 + fee 5 + fee 2) + 2*rate 1 4 5 := Controls.singleBudget

open Witnesses
theorem patchWitness : Regular 25 6 before ∧ ¬HasBlock 25 before ∧ HasChain 25 before ∧
    damage 25 before 8 8 = 24 ∧ Regular 19 6 after ∧
    squares 25 before = 791 ∧ squares 19 after = 567 ∧
    squares 25 before = squares 19 after + 224 := sharp_edit

theorem transferWitness (A : Matrix) (h : A = four ∨ A = five) :
    Regular 12 6 A ∧ ¬HasBlock 12 A ∧ ¬HasChain 12 A ∧ 3*cost 12 A = 80*12 :=
  sharp_transfer A h

theorem finiteBound (n : Nat) (h : 6 ≤ n) (A : Fin n → Fin n → Fin 2)
    (r : ∀ i, ((List.finRange n).filter fun j => A i j == 1).length = 6)
    (c : ∀ j, ((List.finRange n).filter fun i => A i j == 1).length = 6) :
    (FiniteSix.rectangles A).length ≤ maxN n ∧
    ((FiniteSix.rectangles A).length = maxN n ↔
      ∃ p q, FiniteSix.bijective p ∧ FiniteSix.bijective q ∧
        ∀ i j, A i j = FiniteSix.C n 6 h (p i) (q j)) := by
  have u := FiniteSix.checked n h A ⟨r,c⟩
  have same : FiniteSix.N (FiniteSix.C n 6 h) = maxN n := by
    rw [← FiniteSix.C_eq, FiniteSix.count_ok]
    exact candidate_score n h
  rw [same] at u
  exact u

end Independent

#print axioms Independent.numeric
#print axioms Independent.singleBlock
#print axioms Independent.singletonCorner
#print axioms Independent.secondProfile
#print axioms Independent.residual46
#print axioms Independent.survivor46
#print axioms Independent.exclusion17
#print axioms Independent.through19
#print axioms Independent.reduction
#print axioms Independent.repair
#print axioms Independent.transfer
#print axioms Independent.original
#print axioms Independent.direct
#print axioms Independent.unfolded
#print axioms Independent.twinBudget
#print axioms Independent.fiveBudget
#print axioms Independent.singleBudget
#print axioms Independent.patchWitness
#print axioms Independent.transferWitness
#print axioms Independent.finiteBound
