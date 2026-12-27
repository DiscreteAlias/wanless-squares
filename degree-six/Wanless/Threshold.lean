import Wanless.HardBases
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A : Matrix}

/-- "Match or beat the candidate" implies membership in its orbit. -/
def Force (n : Nat) : Prop :=
  ∀ A, Regular n 6 A → cost n A ≤ H (n%6) → Equivalent n A (E n 6)

def DegreeAt (n : Nat) : Prop :=
  ∀ A, Regular n 6 A → squares n A ≤ squares n (E n 6) ∧
    (squares n A = squares n (E n 6) ↔ Equivalent n A (E n 6))

theorem finish_at (hn : 6 ≤ n) (f : Force n) : DegreeAt n := by
  intro A r
  have x := cost_identity r
  obtain ⟨reg,eq⟩ := candidate n hn
  have y := cost_identity reg
  have good : squares n (E n 6) ≤ squares n A → Equivalent n A (E n 6) :=
    fun _ => f A r (by omega)
  constructor
  · by_cases h : squares n (E n 6) ≤ squares n A
    · exact Nat.le_of_eq ((good h).squares_eq r)
    · omega
  · exact ⟨fun h => good (Nat.le_of_eq h.symm), fun h => h.squares_eq r⟩

theorem force_zero (hn : 6 ≤ n) (h : n%6 = 0) : Force n := by
  intro A r b
  rw [h] at b
  change cost n A ≤ 0 at b
  have z : loss n 6 A = 0 := Nat.eq_zero_of_le_zero b
  exact uniform_class (by omega) (by decide) r (zero_loss r z)

theorem force_small (hn : 6 ≤ n) (h : n < 12) : Force n := by
  by_cases l : n = 6
  · subst n; exact force_zero hn rfl
  intro A r hb
  by_cases e : n ≤ 9
  · have he : H (n%6) = floorCost n 6 := by
      have t : n = 7 ∨ n = 8 ∨ n = 9 := by omega
      rcases t with rfl|rfl|rfl <;> decide
    rw [he] at hb
    obtain ⟨low,choose⟩ := dense r (by omega) (by omega)
    exact choose (Nat.le_antisymm hb low)
  · have num : H (n%6) = floorCost n 6 + floorCost 6 (n-6) := by
      have t : n = 10 ∨ n = 11 := by omega
      rcases t with rfl|rfl <;> decide
    change loss n 6 A ≤ H (n%6) at hb
    rw [negative_loss r (by omega), num] at hb
    have lim := Nat.le_of_add_le_add_left hb
    apply from_negative (by decide) hn h
    have hh := negative_regular r
    have t : n = 10 ∨ n = 11 := by omega
    rcases t with rfl|rfl
    · exact hard_tail (d := 4) (Or.inl rfl) hh lim
    · exact hard_tail (d := 5) (Or.inr rfl) hh lim

theorem force_block (hn : 12 ≤ n) (r : Regular n 6 A) (h : cost n A ≤ H (n%6))
    (b : HasBlock n A) (ih : Force (n-6)) : Equivalent n A (E n 6) := by
  obtain ⟨m,hm,rfl⟩ : ∃ m, 6 ≤ m ∧ n = 6+m := ⟨n-6, by omega,by omega⟩
  obtain ⟨B,rb,eq,lift⟩ := delete_block hm r b
  rw [low_offset] at ih
  rw [eq, same_residue] at h
  exact lift (ih _ rb h)

theorem force_near {n : Nat} (hn : 12 ≤ n) (ht : n < 18) : Force n := by
  intro A r h
  by_cases b : HasBlock n A
  · exact force_block hn r h b (force_small (by omega) (by omega))
  have s := small_of_no_block r b
  have casesN : n = 12 ∨ n = 13 ∨ n = 17 ∨ (n = 14 ∨ n = 15 ∨ n = 16) := by omega
  rcases casesN with rfl|rfl|rfl|mid
  · exact force_zero (by decide) rfl A r h
  · obtain ⟨w⟩ := select_view (by decide) r s
    change cost 13 A ≤ 210 at h
    have hm := w.minimum
    obtain ⟨c,g⟩ := w.in_table (by omega)
    have t := (nearby _ c).1
    rw [g, ← w.price] at t
    have := w.local_bound (table _ c).1
    have := t (by omega)
    omega
  · obtain ⟨w⟩ := select_view (by decide) r s
    change cost 17 A ≤ 450 at h
    have hm := w.minimum
    obtain ⟨c,g⟩ := w.in_table (by omega)
    have t := (nearby _ c).2
    rw [g, ← w.price] at t
    have := w.local_bound (table _ c).1
    have := t (by omega)
    omega
  · have := three_orders r s mid
    omega

theorem through_seventeen (hn : 6 ≤ n) (hb : n ≤ 17) : DegreeAt n := by
  apply finish_at hn
  by_cases h : n < 12
  · exact force_small hn h
  · exact force_near (by omega) (by omega)

end Wanless
