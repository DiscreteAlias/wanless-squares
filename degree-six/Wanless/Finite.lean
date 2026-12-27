import Init

/-! Finite matrix formulation. The rectangle list is complete and duplicate-free.
Translation.lean relates these definitions to the prefix formulation.
This module imports only Init. -/

namespace FiniteSix
set_option autoImplicit false

abbrev Grid (n : Nat) := Fin n → Fin n → Fin 2

def good {n : Nat} (A : Grid n) : Prop :=
  (∀ i, ((List.finRange n).filter fun j => A i j == 1).length = 6) ∧
  (∀ j, ((List.finRange n).filter fun i => A i j == 1).length = 6)

def cart {α : Type} (s : List α) : List (α × α) :=
  s.flatMap fun x => s.map fun y => (x,y)

def increasing (n : Nat) :=
  (cart (List.finRange n)).filter fun p => decide (p.1 < p.2)

def rectangles {n : Nat} (A : Grid n) :=
  (cart (increasing n)).filter fun ((r,s),(c,d)) =>
    decide (A r c = 1 ∧ A r d = 1 ∧ A s c = 1 ∧ A s d = 1)

def N {n : Nat} (A : Grid n) : Nat := (rectangles A).length

def bijective {n : Nat} (p : Fin n → Fin n) : Prop :=
  (∀ x y, p x = p y → x = y) ∧ (∀ y, ∃ x, p x = y)

def orbit {n : Nat} (A B : Grid n) : Prop :=
  ∃ p q, bijective p ∧ bijective q ∧ ∀ i j, A i j = B (p i) (q j)

/-- The degree cannot exceed the order. Subtraction in Fin 2 complements each bit. -/
def C (m k : Nat) (hk : k ≤ m) : Grid m :=
  if hz : k = 0 then fun _ _ => 0
  else if hd : m < k + k then
    fun i j => 1 - (C m (m-k) (by omega) i j)
  else fun i j =>
    if hi : k ≤ i.val then
      if hj : k ≤ j.val then
        C (m-k) k (by omega) ⟨i.val-k, by omega⟩ ⟨j.val-k, by omega⟩
      else 0
    else if k ≤ j.val then 0 else 1
termination_by m + k
decreasing_by all_goals omega

def Claim : Prop :=
  ∀ n, ∀ h : 6 ≤ n, ∀ A : Grid n, good A →
    N A ≤ N (C n 6 h) ∧ (N A = N (C n 6 h) ↔ orbit A (C n 6 h))

/- Coverage and uniqueness use only the finite definitions. -/
private theorem cart_mem {α : Type} (l : List α) (x y : α) :
    (x,y) ∈ cart l ↔ x ∈ l ∧ y ∈ l := by
  simp [cart, List.mem_flatMap, List.mem_map]

private theorem cart_nodup {α : Type} (l : List α) (hl : l.Nodup) : (cart l).Nodup := by
  apply List.pairwise_flatMap.mpr
  constructor
  · intro a _
    apply List.pairwise_map.mpr
    exact hl.imp fun h e => h (congrArg Prod.snd e)
  · apply hl.imp
    intro a b h x hx y hy e
    obtain ⟨u, _, rfl⟩ := List.mem_map.mp hx
    obtain ⟨v, _, rfl⟩ := List.mem_map.mp hy
    exact h (congrArg Prod.fst e)

theorem rectangles_nodup {n : Nat} (A : Grid n) : (rectangles A).Nodup := by
  have h : (List.finRange n).Nodup := by
    apply List.pairwise_iff_getElem.mpr
    intro i j hi hj hij e
    rw [List.getElem_finRange, List.getElem_finRange] at e
    exact Nat.ne_of_lt hij (congrArg Fin.val e)
  have p : (increasing n).Nodup := List.Pairwise.filter _ (cart_nodup _ h)
  exact List.Pairwise.filter _ (cart_nodup _ p)

theorem rectangles_mem {n : Nat} (A : Grid n) (r s c d : Fin n) :
    ((r,s),(c,d)) ∈ rectangles A ↔
      (r < s ∧ c < d) ∧ (A r c = 1 ∧ A r d = 1 ∧ A s c = 1 ∧ A s d = 1) := by
  have all (i : Fin n) : i ∈ List.finRange n := List.mem_ofFn.mpr ⟨i,rfl⟩
  simp [rectangles, List.mem_filter, cart_mem, increasing, all]

end FiniteSix
