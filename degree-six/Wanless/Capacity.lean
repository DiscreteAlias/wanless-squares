import Wanless.Incidence
namespace Wanless
set_option autoImplicit false

structure Free (n : Nat) (A : Matrix) : Prop where
  r : Regular n 6 A
  small : SmallClasses n A
  nc : ¬ HasChain n A

variable {n i j u : Nat} {A : Matrix}

theorem cls_symm (n : Nat) (A : Matrix) (i j : Nat) :
    cls n A i j = cls n A j i := by unfold cls; rw [common_symm]

theorem cls_zero (h : common n A i j ≠ 6) : cls n A i j = 0 := if_neg h

theorem cls_mult (r : Regular n 6 A) (hi : i < n) (hj : j < n)
    (eq : cls n A i j = 1) : multiplicity n A j = multiplicity n A i := by
  apply total_congr
  intro k _
  rw [cls_common r hi hj eq k]

theorem mult_pos (r : Regular n 6 A) (hi : i < n) : 1 ≤ multiplicity n A i := by
  have h := point_le hi (cls n A i)
  rw [cls_yes r hi] at h
  exact h

theorem cls_disjoint (r : Regular n 6 A) (hi : i < n)
    (hne : cls n A i j = 0) (hu : u < n) : cls n A i u + cls n A j u ≤ 1 := by
  have ht := cls_le n A i u
  have hs := cls_le n A j u
  by_cases e : cls n A i u = 1
  · have h : cls n A j u = cls n A i j := by
      rw [cls_symm n A j u]
      unfold cls
      rw [cls_common r hi hu e j]
    omega
  · omega

theorem occupied (h : 0 < common n A i j) :
    ∃ k, k < n ∧ bit A i k = 1 ∧ bit A j k = 1 := by
  obtain ⟨k,hk,e⟩ := find_pos h
  unfold joint bit at e
  refine ⟨k,hk,?_⟩
  unfold bit; cases t : A i k <;> cases v : A j k <;> simp [t,v] at *

theorem two_capacity (r : Regular n 6 A) (hi : i < n) (hj : j < n)
    (pos : 0 < common n A i j) (ne : cls n A i j = 0) :
    multiplicity n A i + multiplicity n A j ≤ 6 := by
  obtain ⟨k,hk,x,y⟩ := occupied pos
  change total n (cls n A i) + total n (cls n A j) ≤ 6
  rw [← total_add,← r.2 k hk]
  apply total_mono
  intro v hv
  have h := cls_disjoint r hi ne hv
  have l := col_member r hi hk x hv
  have l' := col_member r hj hk y hv
  omega

/-- If three distinct classes all meet in one column, their combined
multiplicity is at most six. -/
theorem three_capacity {k : Nat} (r : Regular n 6 A) (hi : i < n) (hj : j < n) (hu : u < n)
    (ij : cls n A i j = 0) (iu : cls n A i u = 0) (ju : cls n A j u = 0)
    (hk : k < n) (ei : bit A i k = 1) (ej : bit A j k = 1) (eu : bit A u k = 1) :
    multiplicity n A i + multiplicity n A j + multiplicity n A u ≤ 6 := by
  change total n (cls n A i) + total n (cls n A j) + total n (cls n A u) ≤ 6
  rw [← total_add,← total_add,← r.2 k hk]
  apply total_mono
  intro v hv
  have a := cls_disjoint r hi ij hv
  have b := cls_disjoint r hi iu hv
  have c := cls_disjoint r hj ju hv
  have d := col_member r hi hk ei hv
  have e := col_member r hj hk ej hv
  have f := col_member r hu hk eu hv
  omega

theorem separate_contacts (r : Regular n 6 A) (hi : i < n) (hj : j < n) (hu : u < n)
    (ij : cls n A i j = 0) (iu : cls n A i u = 0) (ju : cls n A j u = 0)
    (large : 6 < multiplicity n A i + multiplicity n A j + multiplicity n A u) :
    common n A i j + common n A i u ≤ 6 := by
  unfold common
  rw [← total_add,← r.1 i hi]
  apply total_mono
  intro k hk
  have h := three_capacity r hi hj hu ij iu ju hk
  unfold joint bit at *
  cases x : A i k <;> cases y : A j k <;> cases z : A u k <;>
    simp [x,y,z] at h ⊢
  omega

def part (x : Nat) := if x = 6 then 0 else x

theorem part_total (r : Regular n 6 A) (hi : i < n) :
    total n (fun j => part (common n A i j)) + 6*multiplicity n A i = 36 := by
  change _ + 6*total n (cls n A i) = _
  rw [← total_scale,← total_add,← show total n (common n A i) = 36 from common_total r hi]
  apply total_congr
  intro j _
  unfold part cls
  split <;> omega

end Wanless
