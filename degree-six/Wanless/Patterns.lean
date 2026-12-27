import Wanless.Statement

/-! Exhaust the possible minimum-row contact lists. The search permits seven
digits, independent of any parity shortcut. -/
namespace Wanless
set_option autoImplicit false

def Sorted : Nat → List Nat → Prop
  | _, [] => True
  | cap, x :: xs => 1 ≤ x ∧ x ≤ cap ∧ Sorted x xs

def words : Nat → Nat → List (List Nat)
  | 0, _ => [[]]
  | t+1, cap => [] :: (List.range cap).flatMap (fun j =>
      (words t (j+1)).map (fun xs => (j+1) :: xs))

theorem covered {xs : List Nat} {t cap : Nat}
    (h : Sorted cap xs) (l : xs.length ≤ t) : xs ∈ words t cap := by
  induction t generalizing cap xs with
  | zero => cases xs <;> simp_all [words]
  | succ t ih =>
    cases xs with
    | nil => simp [words]
    | cons x xs =>
      simp only [Sorted, List.length_cons] at h l
      obtain ⟨hx, hcap, hs⟩ := h
      cases x with
      | zero => omega
      | succ j =>
        rw [words, List.mem_cons]
        exact Or.inr (List.mem_flatMap.mpr ⟨j, List.mem_range.mpr (by omega),
          List.mem_map.mpr ⟨xs, ih hs (by omega), rfl⟩⟩)

def charge (a : List Nat) : Nat := (a.map fee).sum

theorem few {cap : Nat} {a : List Nat} (hs : Sorted cap a) (hc : cap ≤ 5) :
    5 * a.length ≤ charge a := by
  induction a generalizing cap with
  | nil => simp
  | cons x xs ih =>
    simp only [Sorted] at hs
    obtain ⟨hx, hcap, h⟩ := hs
    have h1 := ih h (by omega)
    have h2 : 5 ≤ fee x := by
      have u : x = 1 ∨ x = 2 ∨ x = 3 ∨ x = 4 ∨ x = 5 := by omega
      rcases u with rfl|rfl|rfl|rfl|rfl <;> decide
    simp only [charge, List.map_cons, List.sum_cons, List.length_cons] at *
    omega

def groupSize (a : List Nat) := 6 - a.sum / 6

def candidates : List (List Nat) := (words 7 5).filter (fun a =>
  decide (charge a ≤ 36 ∧ 1 ≤ groupSize a ∧ groupSize a ≤ 5 ∧
          a.sum = 6 * (6 - groupSize a)))

theorem eligible {a : List Nat} {g : Nat} (hs : Sorted 5 a)
    (hg : 1 ≤ g ∧ g ≤ 5) (ha : a.sum = 6 * (6-g)) (hm : charge a ≤ 36) :
    a ∈ candidates ∧ groupSize a = g := by
  have h := few hs (Nat.le_refl 5)
  have e : groupSize a = g := by unfold groupSize; omega
  refine ⟨List.mem_filter.mpr ⟨covered hs (by omega), ?_⟩, e⟩
  apply decide_eq_true
  exact ⟨hm, by omega, by omega, by omega⟩

def L (a : List Nat) (x : Nat) :=
  (6 - a.length) * (6 - x) + (a.map fun y => y - x).sum
def K (n z : Nat) (a : List Nat) (x : Nat) :=
  if x = 1 ∧ n ≤ 16 then 5*z else x * L a x

/-- Subtract 36kz only at the end. For z < 6 the isolated correction
6kz(z-6) can be negative. The max with zm makes truncation here exact. -/
def bound (n g : Nat) (a : List Nat) : Nat :=
  let m := charge a
  let z := n - g - a.length
  let k := 18 - n
  let Y := (a.map fun x => max m (g * fee x + K n z a x)).sum
  let U := (a.map fun x => k * L a x + K n z a x).sum
  g*m + Y + max (z*m) (6*k*z*z + U - 36*k*z)

def corner : List Nat := [5,5,5,5,5,5]

set_option maxHeartbeats 12000000
set_option maxRecDepth 10000

theorem table_size : candidates.length = 43 := by decide +kernel

theorem table : ∀ a ∈ candidates,
    a.length ≤ 6 ∧
    (14 * charge a ≤ 384 → 472 ≤ bound 14 (groupSize a) a) ∧
    (15 * charge a ≤ 486 → 498 ≤ bound 15 (groupSize a) a) ∧
    (584 ≤ bound 16 (groupSize a) a ∨ a = corner) := by
  decide +kernel

theorem nearby : ∀ a ∈ candidates,
    (13 * charge a ≤ 210 → 210 < bound 13 (groupSize a) a) ∧
    (17 * charge a ≤ 450 → 450 < bound 17 (groupSize a) a) := by
  decide +kernel

end Wanless
