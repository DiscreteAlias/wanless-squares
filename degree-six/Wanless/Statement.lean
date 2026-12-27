import Init

/-! Matrices are read on the prefix [0,n) × [0,n). Values outside it are immaterial. -/
namespace Wanless
set_option autoImplicit false

abbrev Matrix := Nat → Nat → Bool

def bit (A : Matrix) (i j : Nat) : Nat := (A i j).toNat

def total (n : Nat) (u : Nat → Nat) : Nat :=
  Nat.rec 0 (fun i s => s + u i) n

@[simp] theorem total_zero (u : Nat → Nat) : total 0 u = 0 := rfl
theorem total_succ (n : Nat) (u : Nat → Nat) :
    total (n+1) u = total n u + u n := rfl

/-- The outer variable is the larger of the two distinct indices. -/
def pairs (n : Nat) (u : Nat → Nat → Nat) : Nat :=
  total n fun j => total j fun i => u i j

def Regular (n d : Nat) (A : Matrix) : Prop :=
  (∀ i, i < n → total n (bit A i) = d) ∧
  (∀ j, j < n → total n (fun i => bit A i j) = d)

def joint (A : Matrix) (i j k : Nat) : Nat := bit A i k * bit A j k

/-- Actual unordered row pairs and column pairs, with the product of all four bits. -/
def squares (n : Nat) (A : Matrix) : Nat :=
  pairs n fun i j => pairs n fun k l => joint A i j k * joint A i j l

/-- The two recursive calls decrease the sum of the order and degree.
The zero extension at invalid arguments will never be needed. -/
def E (m k : Nat) : Matrix :=
  if k = 0 ∨ m < k then fun _ _ => false
  else if 2*k ≤ m then
    fun i j => if i < k then decide (j < k)
               else if j < k then false else E (m-k) k (i-k) (j-k)
  else fun i j => !(E m (m-k) i j)
termination_by m + k
decreasing_by all_goals omega

/-- Forward and inverse maps restrict to inverse bijections on the first n indices. -/
structure Perm (n : Nat) where
  toFun : Nat → Nat
  inv : Nat → Nat
  forward : ∀ i, i < n → toFun i < n
  backward : ∀ i, i < n → inv i < n
  left : ∀ i, i < n → inv (toFun i) = i
  right : ∀ i, i < n → toFun (inv i) = i

def Equivalent (n : Nat) (A B : Matrix) : Prop :=
  ∃ p q : Perm n, ∀ i, i < n → ∀ j, j < n → A i j = B (p.toFun i) (q.toFun j)

/-- The exact external target, including both directions of equality. -/
def DegreeSix : Prop :=
  ∀ n, 6 ≤ n → ∀ A, Regular n 6 A →
    squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔ Equivalent n A (E n 6))

def M : Nat → Nat
  | 0 => 225 | 1 => 210 | 2 => 204 | 3 => 216 | 4 => 231 | _ => 300

def H : Nat → Nat
  | 0 => 0 | 1 => 210 | 2 => 384 | 3 => 486 | 4 => 576 | _ => 450

def optimum (n : Nat) : Nat := 225 * (n / 6 - 1) + M (n % 6)
def common (n : Nat) (A : Matrix) (i j : Nat) : Nat := total n (joint A i j)
def fee (c : Nat) := c * (6 - c)
def rowCost (n : Nat) (A : Matrix) (i : Nat) : Nat :=
  total n fun j => fee (common n A i j)
def cost (n : Nat) (A : Matrix) : Nat := total n (rowCost n A)

end Wanless
