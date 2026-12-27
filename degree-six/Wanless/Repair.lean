import Wanless.Surgery
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A B : Matrix}

theorem ChainData.restore (w : ChainData n A) (g : w.Ready B) :
    ∃ M, Regular n 6 M ∧ HasBlock n M ∧ ordered n M = ordered n B + 4*25 := by
  obtain ⟨f,rows,cols⟩ := g
  obtain ⟨M,h⟩ := add_edge ((f.edge w.a w.ha).trans w.notA)
  have r : Regular n 6 M := by
    constructor
    · intro i hi; rw [h.row w.hx]; exact rows i hi
    · intro j hj; rw [h.col w.ha]; exact cols j hj
  have ra : ∀ k, k < n → bit M w.a k = bit A w.p k := by
    intro k hk
    rw [h w.a k,show unitAt w.a w.a = 1 from if_pos rfl,Nat.one_mul]
    exact f.short k hk
  have twins : ∀ i, i < n → cls n A w.p i = 1 → common n M w.a i = 6 := by
    intro i hi ci
    have ai : w.a ≠ i := by intro e; subst i; have := w.notA; omega
    rw [← common_self r w.ha]
    exact total_congr fun k hk => by
      unfold joint; rw [h.elsewhere ai, f.fixed i hi ci k hk,ra k hk]
  have extra : total n (cls n A w.p) + total n (unitAt w.a) ≤ total n (cls n M w.a) := by
    rw [← total_add]
    apply total_mono
    intro i hi
    by_cases e : w.a = i
    · subst i; rw [w.notA,cls_yes r w.ha]; simp [unitAt]
    rw [show unitAt w.a i = 0 from if_neg e,Nat.add_zero]
    by_cases ci : cls n A w.p i = 1
    · rw [ci,show cls n M w.a i = 1 from if_pos (twins i hi ci)]
      exact Nat.le_refl _
    · have := cls_le n A w.p i; omega
  rw [w.copies,unit_sum _ w.ha] at extra
  have good : ∀ i, i < n → hit n M w.a w.x i = 5*cls n A w.p i := by
    intro i hi
    by_cases e : w.a = i
    · subst i; simp [hit,w.notA]
    unfold hit
    rw [if_neg e,h.elsewhere e, f.edge i hi]
    by_cases ci : cls n A w.p i = 1
    · rw [twins i hi ci,ci]
    · rw [show cls n A w.p i = 0 by have := cls_le n A w.p i; omega]
      simp
  have gain : damage n M w.a w.x = 25 := by
    unfold damage
    rw [total_congr good,total_scale,w.copies]
  refine ⟨M,r,extract r w.ha extra,?_⟩
  rw [h.delta w.ha w.hx,gain]

/-- In the original matrix replace two or three edges, isolating J₆ with
a strict gain. This lemma exposes the gain before any block is removed. -/
theorem repair_gain (hn : 12 ≤ n) (r : Regular n 6 A) (nb : ¬HasBlock n A)
    (ch : HasChain n A) :
    ∃ M, Regular n 6 M ∧ HasBlock n M ∧ squares n A + 1 ≤ squares n M := by
  obtain ⟨w⟩ := get_chain r ch
  obtain ⟨B,g,b,e⟩ := w.disconnect
  obtain ⟨C,c,lim⟩ := w.patch hn nb g b
  obtain ⟨M,rM,block,gain⟩ := w.restore c
  rw [ordered_eq r] at e
  rw [ordered_eq rM] at gain
  exact ⟨M,rM,block,by omega⟩

theorem repair_large (hn : 12 ≤ n) (r : Regular n 6 A) (nb : ¬HasBlock n A)
    (ch : HasChain n A) :
    ∃ B, Regular (n-6) 6 B ∧ squares n A ≤ squares (n-6) B + 224 := by
  obtain ⟨M,reg,block,gain⟩ := repair_gain hn r nb ch
  obtain ⟨m,hm,rfl⟩ : ∃ m, 6 ≤ m ∧ n = 6+m := ⟨n-6,by omega,by omega⟩
  obtain ⟨B,rb,e,_⟩ := delete_block hm reg block
  rw [low_offset]
  have h1 := cost_identity reg
  have h2 := cost_identity rb
  exact ⟨B,rb,by omega⟩

theorem repair_proved : Repair := by
  intro n hn A r nb ch
  have lim : ∀ k ∈ residual, 12 ≤ k := by decide
  exact repair_large (lim n hn) r nb ch

end Wanless
