import Wanless.Chain
namespace Wanless.ChainData
set_option autoImplicit false
variable {n : Nat} {A : Matrix} (w : ChainData n A)

theorem xy : w.x ≠ w.y := by
  have := w.px; have h := w.py
  intro e; rw [e] at this; omega

theorem ab : w.a ≠ w.b := by
  have := w.ax; have h := w.bx
  intro e; rw [e] at this; omega

theorem notA : cls n A w.p w.a = 0 := by simp [cls,w.pa]

theorem notB : cls n A w.p w.b = 0 := by
  have h := w.shape w.b w.hb
  have u := common_le w.r w.hp w.b
  simp [unitAt,w.ab] at h; omega

theorem pb : common n A w.p w.b = 1 := by
  rw [w.shape w.b w.hb,w.notB]; simp [unitAt,w.ab]

theorem colX (j : Nat) (hj : j < n) :
    bit A j w.x = cls n A w.p j + unitAt w.b j := by
  have le : ∀ i, i < n → cls n A w.p i + unitAt w.b i ≤ bit A i w.x := by
    intro i hi
    by_cases e : w.b = i
    · subst i; simp [unitAt,w.notB,w.bx]
    · rw [unitAt, if_neg e,Nat.add_zero]
      exact col_member w.r w.hp w.hx w.px hi
  have count : total n (fun i => cls n A w.p i + unitAt w.b i) =
      total n (fun i => bit A i w.x) := by
    rw [total_add,w.copies,unit_sum n w.hb,w.r.2 _ w.hx]
  exact (tight le count j hj).symm

theorem rowA (k : Nat) (hk : k < n) :
    bit A w.a k + unitAt w.x k = bit A w.p k + unitAt w.y k := by
  have same : ∀ j, j < n → joint A w.p w.a j + unitAt w.x j ≤ bit A w.p j := by
    intro j _
    by_cases e : w.x = j
    · subst j; simp [joint,w.ax,w.px,unitAt]
    · simp only [unitAt,if_neg e,Nat.add_zero,joint]
      unfold bit; cases A w.a j <;> simp
  have hs : total n (fun j => joint A w.p w.a j + unitAt w.x j) = total n (bit A w.p) := by
    rw [total_add,unit_sum n w.hx,w.r.1 _ w.hp]
    change common n A w.p w.a + 1 = 6
    rw [w.pa]
  have he := tight same hs k hk
  have hv := w.outY k hk
  unfold outside at hv
  have le : joint A w.p w.a k ≤ bit A w.a k := by
    unfold joint bit; cases A w.p k <;> simp
  omega

theorem overlap_a (j : Nat) :
    common n A w.a j + bit A j w.x = common n A w.p j + bit A j w.y := by
  have h := total_congr (n := n) fun k hk => congrArg (· * bit A j k) (w.rowA k hk)
  simp only [Nat.add_mul,total_add,unit_eval w.hx,unit_eval w.hy] at h
  exact h

theorem loss_a : damage n A w.a w.y = 0 := by
  have h : ∀ j, j < n → hit n A w.a w.y j = 0 := by
    intro j hj
    unfold hit
    split
    · rfl
    rename_i ne
    by_cases e : cls n A w.p j = 1
    · rw [cls_row w.r w.hp hj e w.y w.hy,w.py,Nat.zero_mul]
    have z : cls n A w.p j = 0 := by have := cls_le n A w.p j; omega
    have t := w.overlap_a j
    rw [w.colX j hj,w.shape j hj,z,show unitAt w.a j = 0 from if_neg ne] at t
    have := bit_bound A j w.y
    rw [show common n A w.a j - 1 = 0 by omega, Nat.mul_zero]
  unfold damage
  rw [total_congr h,total_const,Nat.mul_zero]

theorem loss_b : damage n A w.b w.x = 0 := by
  have h : ∀ j, j < n → hit n A w.b w.x j = 0 := by
    intro j hj
    unfold hit
    split
    · rfl
    rename_i ne
    rw [w.colX j hj,show unitAt w.b j = 0 from if_neg ne]
    by_cases e : cls n A w.p j = 1
    · rw [common_symm n A w.b j,cls_common w.r w.hp hj e w.b,w.pb]
      simp
    have z : cls n A w.p j = 0 := by have := cls_le n A w.p j; omega
    simp [z]
  unfold damage
  rw [total_congr h,total_const,Nat.mul_zero]

end Wanless.ChainData
