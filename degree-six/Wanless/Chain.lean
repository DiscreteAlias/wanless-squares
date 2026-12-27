import Wanless.Edge
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A : Matrix}

/-- Equality at 25 would force six identical rows through the occupied column. -/
theorem damage_bound (r : Regular n 6 A) (nb : ¬HasBlock n A) {i k : Nat}
    (hi : i < n) (hk : k < n) (occ : bit A i k = 1) : damage n A i k ≤ 24 := by
  let f := fun j => hit n A i k j + 5 * unitAt i j
  let g := fun j => 5 * bit A j k
  have step : ∀ j, j < n → f j ≤ g j := by
    intro j _
    by_cases e : i = j
    · subst j; simp [f,g,hit,unitAt,occ]
    have h := common_le r hi j
    have t := bit_bound A j k
    simp only [f,g,hit,unitAt,if_neg e,Nat.mul_zero,Nat.add_zero]
    rcases (show bit A j k = 0 ∨ bit A j k = 1 by omega) with b|b <;> rw [b] <;> omega
  have hf : total n f = damage n A i k + 5 := by
    unfold f damage; rw [total_add,total_scale,unit_sum n hi]
  have hg : total n g = 30 := by unfold g; rw [total_scale,r.2 k hk]
  have le := total_mono step
  by_cases h : damage n A i k ≤ 24
  · exact h
  have eq := tight step (by omega)
  have cap : total n (fun j => bit A j k) ≤ total n (cls n A i) := by
    apply total_mono
    intro j hj
    by_cases e : i = j
    · subst j; rw [occ, cls_yes r hi]; exact Nat.le_refl _
    have w := eq j hj
    simp only [f,g,hit,unitAt,if_neg e,Nat.mul_zero,Nat.add_zero] at w
    have t := bit_bound A j k
    rcases (show bit A j k = 0 ∨ bit A j k = 1 by omega) with b|b
    · rw [b]; exact Nat.zero_le _
    rw [b,Nat.one_mul,Nat.mul_one] at w
    rw [b]
    exact Nat.le_of_eq (if_pos (by omega : common n A i j = 6) : cls n A i j = 1).symm
  rw [r.2 _ hk] at cap
  exact False.elim (nb (extract r hi cap))

/-- p represents the five copies, a is the exceptional row, b uses the
missing column x, and y is the exterior column of a. -/
structure ChainData (n : Nat) (A : Matrix) where
  r : Regular n 6 A
  p : Nat
  a : Nat
  b : Nat
  x : Nat
  y : Nat
  hp : p < n
  ha : a < n
  hb : b < n
  hx : x < n
  hy : y < n
  copies : total n (cls n A p) = 5
  pa : common n A p a = 5
  px : bit A p x = 1
  py : bit A p y = 0
  ax : bit A a x = 0
  ay : bit A a y = 1
  bx : bit A b x = 1
  shape : ∀ j, j < n → common n A p j = 6 * cls n A p j + 5*unitAt a j + unitAt b j
  outY : ∀ j, j < n → outside A p a j = unitAt y j

theorem get_chain (r : Regular n 6 A) (ch : HasChain n A) : Nonempty (ChainData n A) := by
  obtain ⟨p,hp,m,a,ha,pa⟩ := ch
  change total n (cls n A p) = 5 at m
  have wx : total n (outside A a p) = 1 := by rw [outside_total r hp,common_symm,pa]
  have wy : total n (outside A p a) = 1 := by rw [outside_total r ha,pa]
  obtain ⟨x,hx,xe⟩ := one_at wx
  obtain ⟨y,hy,ye⟩ := one_at wy
  have xt := xe x hx
  have yt := ye y hy
  have xx : bit A p x = 1 ∧ bit A a x = 0 := by
    unfold outside joint bit at xt
    unfold bit; cases he : A p x <;> cases hf : A a x <;> simp [he,hf,unitAt] at *
  have yy : bit A a y = 1 ∧ bit A p y = 0 := by
    unfold outside joint bit at yt
    unfold bit; cases he : A p y <;> cases hf : A a y <;> simp [he,hf,unitAt] at *
  obtain ⟨b,hb,hb'⟩ := find_more (f := cls n A p) (g := fun j => bit A j x)
    (n := n) (by rw [m,r.2 _ hx]; decide)
  have tx := bit_bound A b x
  have bx : bit A b x = 1 := by omega
  have ab : a ≠ b := by intro e; subst b; have := xx.2; omega
  have pb := common_mem hx xx.1 bx
  have f : ∀ j, j < n → 6*cls n A p j + 5*unitAt a j + unitAt b j ≤ common n A p j := by
    intro j hj
    by_cases h : a = j
    · subst j; simp [unitAt,cls,pa,Ne.symm ab]
    by_cases h' : b = j
    · subst j; simp [unitAt,ab]; omega
    simp only [unitAt, if_neg h, if_neg h', cls]
    split <;> omega
  refine ⟨⟨r,p,a,b,x,y,hp,ha,hb,hx,hy,m,pa,xx.1,yy.2,xx.2,yy.1,bx,?_,ye⟩⟩
  have e : total n (fun j => 6*cls n A p j + 5*unitAt a j + unitAt b j) =
      total n (common n A p) := by
    rw [total_add,total_add,total_scale,total_scale,m,unit_sum _ ha,unit_sum _ hb,common_total r hp]
  exact fun j hj => (tight f e _ hj).symm

end Wanless
