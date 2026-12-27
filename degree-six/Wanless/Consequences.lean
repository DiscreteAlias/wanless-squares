import Wanless.Paper
import Wanless.Translation

namespace FiniteSix
set_option autoImplicit false
open Wanless
variable {n : Nat}

/- Applications to the original theorems start here. -/
theorem candidate_good (n : Nat) (h : 6 ≤ n) : good (C n 6 h) := by
  rw [← C_eq n 6 h, good_iff]
  exact (candidate n h).1

theorem checked : Claim := semantic_equivalence.mpr degreeSix
theorem checked_direct : Claim := semantic_equivalence.mpr degreeSix_direct

/-- A maximum defined by quantifying over all finite competitors. -/
def best (A : Grid n) : Prop := good A ∧ ∀ B : Grid n, good B → N B ≤ N A

theorem best_iff (h : 6 ≤ n) (A : Grid n) :
    best A ↔ orbit A (C n 6 h) := by
  constructor
  · rintro ⟨g,optimal⟩
    obtain ⟨bound,eq⟩ := checked n h A g
    exact eq.mp (Nat.le_antisymm bound (optimal _ (candidate_good n h)))
  · intro e
    have w : Equivalent n (extend A) (E n 6) := by
      rw [← orbit_iff, extend_ok, C_eq n 6 h]
      exact e
    have g := (good_iff n _).mpr (w.regular (candidate n h).1)
    rw [extend_ok] at g
    refine ⟨g,fun B r => ?_⟩
    rw [(checked n h A g).2.mpr e]
    exact (checked n h B r).1

/-- All six rows and columns are distinct, and these are their exact neighborhoods. -/
theorem component (hn : 12 ≤ n) (A : Grid n) (opt : best A) :
    ∃ rows cols : Fin 6 → Fin n,
    (∀ i j, rows i = rows j → i = j) ∧
    (∀ i j, cols i = cols j → i = j) ∧
    (∀ i y, A (rows i) y = 1 ↔ ∃ j, cols j = y) ∧
    (∀ j x, A x (cols j) = 1 ↔ ∃ i, rows i = x) := by
  have h : 6 ≤ n := by omega
  have m : Maximizes n (extend A) := by
    rw [maximizes_iff h, ← orbit_iff, extend_ok, C_eq n 6 h]
    exact (best_iff h A).mp opt
  obtain ⟨r,c,hr,hc,u,v⟩ := conjectureOneSix hn m
  exact ⟨r,c,hr,hc,
    fun i y => by simpa [extend] using u i y,
    fun j x => by simpa [extend] using v j x⟩

abbrev Vertex (n : Nat) := Sum (Fin n) (Fin n)

/-- The associated simple bipartite graph, with no edges within a side. -/
def adjacent (A : Grid n) : Vertex n → Vertex n → Prop
  | .inl i, .inr j => A i j = 1
  | .inr j, .inl i => A i j = 1
  | _, _ => False

/-- This definition does not require the isomorphism to preserve the two sides. -/
def graphIso (A B : Grid n) : Prop :=
  ∃ f : Vertex n → Vertex n, (∀ x y, f x = f y → x = y) ∧
    (∀ y, ∃ x, f x = y) ∧ ∀ x y, adjacent A x y ↔ adjacent B (f x) (f y)

theorem graph_of_orbit {A B : Grid n} (h : orbit A B) : graphIso A B := by
  obtain ⟨p,q,hp,hq,e⟩ := h
  refine ⟨Sum.map p q,?_,?_,?_⟩
  · intro x y
    cases x <;> cases y <;> simp [Sum.map]
    · exact hp.1 _ _
    · exact hq.1 _ _
  · rintro (y|y)
    · obtain ⟨i,rfl⟩ := hp.2 y
      exact ⟨.inl i,rfl⟩
    · obtain ⟨j,rfl⟩ := hq.2 y
      exact ⟨.inr j,rfl⟩
  · intro x y
    cases x <;> cases y <;> simp [Sum.map,adjacent,e]

theorem graph_of_best (h : 6 ≤ n) (A : Grid n) (opt : best A) :
    graphIso A (C n 6 h) := graph_of_orbit ((best_iff h A).mp opt)

end FiniteSix
