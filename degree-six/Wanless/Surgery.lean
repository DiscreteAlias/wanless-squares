import Wanless.Crossing
namespace Wanless.ChainData
set_option autoImplicit false
variable {n : Nat} {A B C : Matrix} (w : ChainData n A)

/-- The first five rows of the future block (in their original positions)
and the exceptional row with its last hole are protected during the patch. -/
structure Protected (M : Matrix) : Prop where
  fixed : ∀ i, i < n → cls n A w.p i = 1 → ∀ k, k < n → bit M i k = bit A w.p k
  short : ∀ k, k < n → bit M w.a k + unitAt w.x k = bit A w.p k
  edge : ∀ i, i < n → bit M i w.x = cls n A w.p i

def Gap (M : Matrix) := w.Protected M ∧
    (∀ i, i < n → total n (bit M i) + unitAt w.a i + unitAt w.b i = 6) ∧
    (∀ j, j < n → total n (fun i => bit M i j) + unitAt w.x j + unitAt w.y j = 6)

def Ready (M : Matrix) := w.Protected M ∧
    (∀ i, i < n → total n (bit M i) + unitAt w.a i = 6) ∧
    (∀ j, j < n → total n (fun i => bit M i j) + unitAt w.x j = 6)

theorem protect {i k : Nat} (h : Step B C i k) (e : i ≠ w.a)
    (z : cls n A w.p i = 0) (t : k ≠ w.x) : w.Protected B ↔ w.Protected C := by
  have f : ∀ j, cls n A w.p j = 1 → ∀ v, bit B j v = bit C j v := by
    intro j hj
    exact h.elsewhere (by intro eq; subst j; omega)
  have g : ∀ j, bit B j w.x = bit C j w.x := by
    intro j; rw [h j w.x]; simp [unitAt,t]
  constructor
  · intro p
    exact ⟨fun j hj a v hv => (f j a v).symm.trans (p.fixed j hj a v hv),
      fun v hv => by rw [← h.elsewhere e]; exact p.short v hv,
      fun j hj => (g j).symm.trans (p.edge j hj)⟩
  · intro p
    exact ⟨fun j hj a v hv => (f j a v).trans (p.fixed j hj a v hv),
      fun v hv => by rw [h.elsewhere e]; exact p.short v hv,
      fun j hj => (g j).trans (p.edge j hj)⟩

theorem disconnect : ∃ M, w.Gap M ∧ Below M A ∧ ordered n A = ordered n M := by
  obtain ⟨P,h⟩ := erase_edge w.ay
  obtain ⟨M,t⟩ := erase_edge ((h.elsewhere w.ab w.x).symm.trans w.bx)
  have le := damage_mono h.sub n w.b w.x
  rw [w.loss_b] at le
  have e := h.delta w.ha w.hy
  have g := t.delta w.hb w.hx
  rw [w.loss_a] at e
  refine ⟨M,⟨⟨?_,?_,?_⟩,?_,?_⟩,t.sub.trans h.sub,by omega⟩
  · intro i hi ci k hk
    have a : w.a ≠ i := by intro eq; subst i; have := w.notA; omega
    have b : w.b ≠ i := by intro eq; subst i; have := w.notB; omega
    rw [← t.elsewhere b,← h.elsewhere a,cls_row w.r w.hp hi ci k hk]
  · intro k hk
    have r := w.rowA k hk
    rw [h w.a k,t.elsewhere (Ne.symm w.ab),show unitAt w.a w.a = 1 from if_pos rfl,Nat.one_mul] at r
    omega
  · intro i hi
    have r := w.colX i hi
    rw [h i w.x,t i w.x,show unitAt w.y w.x = 0 from if_neg (Ne.symm w.xy),
        show unitAt w.x w.x = 1 from if_pos rfl,Nat.mul_one,Nat.mul_zero] at r
    omega
  · intro i hi
    have r := w.r.1 i hi
    rw [h.row w.hy, t.row w.hx] at r
    omega
  · intro j hj
    have r := w.r.2 j hj
    rw [h.col w.ha,t.col w.hb] at r
    omega

theorem patch (hn : 12 ≤ n) (nb : ¬ HasBlock n A)
    (g : w.Gap B) (sub : Below B A) :
    ∃ M, w.Ready M ∧ ordered n B ≤ ordered n M + 4*24 := by
  obtain ⟨fixed,rows,cols⟩ := g
  by_cases missing : bit B w.b w.y = 0
  · obtain ⟨M,h⟩ := add_edge missing
    refine ⟨M,⟨(w.protect h (Ne.symm w.ab) w.notB (Ne.symm w.xy)).mpr fixed,?_,?_⟩,?_⟩
    · intro i hi; rw [h.row w.hy]; have := rows i hi; omega
    · intro j hj; rw [h.col w.hb]; have := cols j hj; omega
    · have := h.delta w.hb w.hy; omega
  have cy := cols w.y w.hy
  simp [unitAt,w.xy] at cy
  let avoid := fun i => bit B i w.y + cls n A w.p i + unitAt w.a i
  have lt : total n avoid < total n (fun _ => 1) := by
    unfold avoid
    rw [total_add,total_add,w.copies,unit_sum n w.ha,total_const]
    omega
  obtain ⟨u,hu,u0⟩ := find_more lt
  unfold avoid at u0
  have ua : w.a ≠ u := by intro e; subst u; simp [unitAt] at u0
  have ub : w.b ≠ u := by intro e; subst u; apply missing; omega
  have uy : bit B u w.y = 0 := by omega
  have uc : cls n A w.p u = 0 := by omega
  have ru := rows u hu
  have rb := rows w.b w.hb
  simp [unitAt,ua,ub,w.ab] at ru rb
  obtain ⟨v,hv,v0⟩ := find_more (n := n) (f := bit B w.b) (g := bit B u) (by exact (show total n (bit B w.b) < total n (bit B u) by omega))
  have vv := bit_bound B u v
  have uv : bit B u v = 1 := by omega
  have bv : bit B w.b v = 0 := by omega
  have vy : v ≠ w.y := by intro e; subst v; omega
  have vx : v ≠ w.x := by intro e; subst v; rw [fixed.edge u hu] at uv; omega
  obtain ⟨M1,h1⟩ := erase_edge uv
  obtain ⟨M2,h2⟩ := add_edge (show bit M1 u w.y = 0 by have := h1.sub u w.y; omega)
  obtain ⟨M3,h3⟩ := add_edge (show bit M2 w.b v = 0 by
    rw [h2.elsewhere (Ne.symm ub),← h1.elsewhere (Ne.symm ub),bv])
  have f1 := (w.protect h1 (Ne.symm ua) uc vx).mp fixed
  have f2 := (w.protect h2 (Ne.symm ua) uc (Ne.symm w.xy)).mpr f1
  have f3 := (w.protect h3 (Ne.symm w.ab) w.notB vx).mpr f2
  refine ⟨M3,⟨f3,?_,?_⟩,?_⟩
  · intro i hi
    rw [h3.row hv,h2.row w.hy]
    have := h1.row hv i
    have r := rows i hi
    omega
  · intro j hj
    rw [h3.col w.hb,h2.col hu]
    have := h1.col hu j
    have r := cols j hj
    omega
  · have l := sub u v
    have t := bit_bound A u v
    have ubound := damage_bound w.r nb hu hv (by omega)
    have smaller := damage_mono sub n u v
    have one := h1.delta hu hv
    have two := h2.delta hu w.hy
    have three := h3.delta w.hb hv
    omega

end Wanless.ChainData
