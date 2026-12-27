import Wanless.Threshold
import Wanless.Narrow
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A : Matrix}

def HasChain (n : Nat) (A : Matrix) : Prop :=
  ∃ p, p < n ∧ multiplicity n A p = 5 ∧ ∃ i, i < n ∧ common n A p i = 5

theorem View.copies (w : View n A) : multiplicity n A w.p = w.C.length := by
  let f := fun i => if common n A w.p i = 6 then 1 else 0
  have a : s w.C f = w.C.length*1 := by
    rw [← s_const]; exact s_congr fun i hi => if_pos (w.hc _ hi).2
  have b : s w.Y f = w.Y.length*0 := by
    rw [← s_const]; apply s_congr; intro i hi; have := (w.hy i hi).2.2; exact if_neg (by omega)
  have c : s w.Z f = w.Z.length*0 := by
    rw [← s_const]; apply s_congr; intro i hi; have := (w.hz i hi).2; exact if_neg (by omega)
  change total n f = _
  rw [w.splitSum, a,b,c]
  simp

theorem View.spotted (w : View n A) (cg : w.C.length = 5) (ca : w.a = [5,1]) :
    HasChain n A := by
  have h : 5 ∈ w.a := by simp [ca]
  obtain ⟨i,hi,e⟩ := List.mem_map.mp h
  exact ⟨w.p,w.hp,w.copies.trans cg,i,(w.hy _ hi).1,e⟩

/-- No global transfer or repair is used. This is a reduction from an arbitrary
block-free matrix of any order at least 18. -/
theorem obstruction (hn : 18 ≤ n) (r : Regular n 6 A) (b : ¬ HasBlock n A)
    (h : cost n A ≤ H (n%6)) :
    n ∈ residual ∧ (HasChain n A ∨ n ∈ residualFree) := by
  obtain ⟨w⟩ := select_view (by omega) r (small_of_no_block r b)
  have t := w.minimum
  have lim := small_H n
  have m1 := Nat.mul_le_mul_right w.m hn
  obtain ⟨c,g⟩ := w.in_table (by omega)
  have q := min_charge w.a c
  rw [← w.price] at q
  have n1 := Nat.mul_le_mul_left n q
  have z := narrow w.a c n (List.mem_range.mpr (by omega)) hn
  rw [← w.price, g] at z
  have low := w.local_bound (table _ c).1
  obtain ⟨inside,why⟩ := z (by omega) (by omega)
  refine ⟨inside, ?_⟩
  rcases why with ⟨gc,ca⟩|other
  · exact Or.inl (w.spotted gc ca)
  · exact Or.inr other

/-- If no unresolved order in this residue occurs at or below n, the
classification follows without any extra mathematical assumptions. -/
theorem avoiding (hn : 6 ≤ n) (safe : ∀ k ∈ residual, k ≤ n → k%6 ≠ n%6) : Force n := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases low : n < 12
    · exact force_small hn low
    by_cases mid : n < 18
    · exact force_near (by omega) mid
    intro A r h
    by_cases b : HasBlock n A
    · apply force_block (by omega) r h b
      apply ih _ (by omega) (by omega)
      intro k hk kle
      have := safe k hk (by omega)
      omega
    · have hx := (obstruction (by omega) r b h).1
      exact False.elim (safe n hx (Nat.le_refl _) rfl)

theorem through_nineteen (hn : 6 ≤ n) (ht : n ≤ 19) : DegreeAt n := by
  have t : ∀ k ∈ residual, 20 ≤ k := by decide
  refine finish_at hn (avoiding hn ?_)
  intro k hk _
  have := t k hk
  omega

theorem residues_zero_one (hn : 6 ≤ n) (hr : n%6 = 0 ∨ n%6 = 1) : DegreeAt n := by
  have t : ∀ k ∈ residual, 2 ≤ k%6 := by decide
  refine finish_at hn (avoiding hn ?_)
  intro k hk _
  have := t k hk
  omega

/-- Each residual order only needs strictness for matrices without a block. -/
def Exclusion (n : Nat) : Prop :=
  ∀ A, Regular n 6 A → ¬ HasBlock n A → H (n%6) < cost n A

theorem from_exclusions (proofs : ∀ n ∈ residual, Exclusion n) : DegreeSix := by
  intro n hn
  apply finish_at hn
  induction n using Nat.strongRecOn with
  | ind n ih =>
    by_cases low : n < 12
    · exact force_small hn low
    by_cases mid : n < 18
    · exact force_near (by omega) mid
    intro A r h
    by_cases b : HasBlock n A
    · exact force_block (by omega) r h b (ih _ (by omega) (by omega))
    have t := proofs n (obstruction (by omega) r b h).1 A r b
    omega

/-- An unconditional finite equivalence, distinct from a proof of DegreeSix. -/
theorem finite_reduction : DegreeSix ↔ ∀ n ∈ residual, Exclusion n := by
  refine ⟨?_,from_exclusions⟩
  intro all n hn A r b
  have t : ∀ k ∈ residual, 20 ≤ k := by decide
  have large := t n hn
  have hi := cost_identity r
  have ⟨reg,eq⟩ := candidate n (by omega)
  have he := cost_identity reg
  obtain ⟨ub,iff⟩ := all n (by omega) A r
  by_cases h : H (n%6) < cost n A
  · exact h
  have e := iff.mp (by omega)
  obtain ⟨m,hm,rfl⟩ : ∃ m, 6 ≤ m ∧ n = 6+m := ⟨n-6,by omega,by omega⟩
  rw [candidate_step m hm] at e
  exact False.elim (b ⟨E m 6,e⟩)

end Wanless
