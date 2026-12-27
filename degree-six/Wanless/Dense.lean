import Wanless.Uniform
namespace Wanless
set_option autoImplicit false
variable {n d i : Nat} {A B : Matrix}

def q (d x : Nat) := x*(d-x)
def weight (n d : Nat) (A : Matrix) (i : Nat) :=
  total n (fun j => q d (common n A i j))
def loss (n d : Nat) (A : Matrix) := total n (weight n d A)
def floorCost (n d : Nat) := n*((2*d-n)*(n*d-d*d))

theorem negative_loss (r : Regular n d A) (h : n ≤ 2*d) :
    loss n d A = floorCost n d + loss n (n-d) (negative A) := by
  unfold loss floorCost
  rw [← total_const n, ← total_add]
  apply total_congr
  intro i hi
  have count : total n (fun j => d - common n A i j) = n*d-d*d := by
    have e : total n (fun j => d - common n A i j) + total n (common n A i) = n*d := by
      rw [← total_add, ← total_const]
      exact total_congr fun j _ => Nat.sub_add_cancel (common_le r hi j)
    rw [common_total r hi] at e
    omega
  unfold weight
  rw [← count, ← total_scale, ← total_add]
  apply total_congr
  intro j hj
  have c := negative_common r i hi j hj
  have hl := degree_le r (by omega)
  unfold q
  rw [show n-d-common n (negative A) i j = d-common n A i j by omega,
    ← Nat.add_mul, show 2*d-n+common n (negative A) i j = common n A i j by omega]

theorem zero_loss (r : Regular n d A) (e : loss n d A = 0) : Uniform n d A := by
  intro i hi j hj
  have h := point_le hi (weight n d A)
  have w := point_le hj (fun j => q d (common n A i j))
  change q d (common n A i j) ≤ weight n d A i at w
  have b := common_le r hi j
  unfold loss at e
  have v : q d (common n A i j) = 0 := by omega
  by_cases z : common n A i j = 0
  · exact Or.inl z
  by_cases y : common n A i j = d
  · exact Or.inr y
  have : 0 < q d (common n A i j) := Nat.mul_pos (by omega) (by omega)
  omega

theorem from_negative (hd : 0 < d) (hn : d ≤ n) (h : n < 2*d)
    (e : Equivalent n (negative A) (E n (n-d))) : Equivalent n A (E n d) := by
  obtain ⟨p,t,he⟩ := e
  rw [E, if_neg (by omega), if_neg (by omega)]
  refine ⟨p,t, fun i hi j hj => ?_⟩
  change A i j = !(E n (n-d) (p.toFun i) (t.toFun j))
  rw [← he _ hi _ hj]
  simp [negative]

theorem dense (r : Regular n d A) (hd : d < n) (h : n < 2*d) :
    floorCost n d ≤ loss n d A ∧ (loss n d A = floorCost n d → Equivalent n A (E n d)) := by
  have he := negative_loss r (by omega)
  refine ⟨by omega, fun e => ?_⟩
  have z := zero_loss (negative_regular r) (by omega)
  exact from_negative (by omega) (by omega) h (uniform_class (by omega) (by omega) (negative_regular r) z)

theorem loss_diag (m d : Nat) (A : Matrix) :
    loss (d+m) d (diag d A) = loss m d A := by
  have hh : ∀ i, i < d → weight (d+m) d (diag d A) i = 0 := by
    intro i hi
    unfold weight
    rw [line_split d m 0 _ (fun _ => 0) (by
      intro j hj; rw [common_top m A hi hj]; simp [q])
      (by intro j; rw [common_cross m A hi j]; simp [q])]
    simp [total_const]
  have ht : ∀ i, weight (d+m) d (diag d A) (d+i) = weight m d A i := by
    intro i
    unfold weight
    rw [line_split d m 0 _ (fun j => q d (common m A i j)) (by
      intro j hj; rw [common_symm, common_cross m A hj i]; simp [q])
      (by intro j; rw [common_bottom])]
    simp
  unfold loss
  rw [line_split d m 0 _ _ hh ht]
  simp

theorem Equivalent.loss_eq (h : Equivalent n A B) (d : Nat) : loss n d A = loss n d B := by
  obtain ⟨p,t,e⟩ := h
  unfold loss
  rw [← perm_sum p (weight n d B)]
  apply total_congr
  intro i hi
  unfold weight
  rw [← perm_sum p (fun j => q d (common n B (p.toFun i) j))]
  apply total_congr
  intro j hj
  apply congrArg (q d)
  unfold common
  rw [← perm_sum t (joint B (p.toFun i) (p.toFun j))]
  exact total_congr fun k hk => by
    unfold joint bit
    rw [e i hi k hk, e j hj k hk]

end Wanless
