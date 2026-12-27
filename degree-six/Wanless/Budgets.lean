import Wanless.Dense
namespace Wanless
set_option autoImplicit false
variable {n d p i : Nat} {A : Matrix}

def full (d x : Nat) := if x = d then 1 else 0
def near (d x : Nat) := if x+1 = d then 1 else 0
def twins (n d : Nat) (A : Matrix) (p : Nat) :=
  total n (fun i => full d (common n A p i))

/-- At degrees four and five, each overlap is either d, d-1, 0, or
it contributes at least d-2 slack above the linear lower bound. -/
theorem budget (r : Regular n d A) (hp : p < n) (hd : d = 4 ∨ d = 5)
    (hg : twins n d A p < d) (hm : weight n d A p ≤ 2*d+1) :
    twins n d A p = d-1 ∧ 2*(d-1) ≤ weight n d A p := by
  let c := common n A p
  let err := fun i => q d (c i) + d*full d (c i) - c i
  have check : ∀ k ∈ [4,5], ∀ a ∈ List.range (k+1),
      a ≤ q k a + k*full k a ∧
      (q k a + k*full k a - a < k-2 → a = k*full k a + (k-1)*near k a) := by
    decide +kernel
  have step := fun i => check d (by simp; omega) (c i) (List.mem_range.mpr (by
    have : c i ≤ d := common_le r hp i
    omega))
  have e : total n err + d*d = weight n d A p + d * twins n d A p := by
    conv => lhs; rhs; rw [← common_total r hp]
    unfold twins weight
    rw [← total_scale, ← total_add, ← total_add]
    exact total_congr fun i _ => Nat.sub_add_cancel (step i).1
  by_cases low : total n err < d-2
  · have h : total n c = total n (fun i => d*full d (c i) + (d-1)*near d (c i)) :=
      total_congr fun i hi => (step i).2 (Nat.lt_of_le_of_lt (point_le hi err) low)
    rw [total_add,total_scale,total_scale] at h
    change total n c = d * twins n d A p + (d-1)*total n (fun i => near d (c i)) at h
    have hf : total n c = d*d := common_total r hp
    rw [hf] at h
    rcases hd with rfl|rfl <;> simp only [Nat.reduceSub] at * <;> omega
  · rcases hd with rfl|rfl <;> omega

set_option maxHeartbeats 3000000 in
theorem attachment (r : Regular n d A) (hp : p < n) (hd : d = 4 ∨ d = 5)
    (hg : twins n d A p = d-1) (hi : i < n) (ha : common n A p i < d) :
    2*(d-1)*q d (common n A p i) ≤ weight n d A i := by
  let a := common n A p i
  let c := common n A i
  let b := fun j => full d (common n A p j)
  let t := ext n A p i
  have ar : ∀ k ∈ [4,5], ∀ x ∈ List.range k,
      (∀ y ∈ List.range (k+1), ∀ z ∈ List.range (k+1), z ≤ y → z ≤ k-x →
        (k+x)*z ≤ q k y + k*y) ∧
      (k+x)*(k-x) + x*x = k*k ∧
      (k+x)*(k*(k-x)) + (q k x + k*x)*(k-1) + x*x =
        2*(k-1)*q k x + k*(k*k) := by decide +kernel
  obtain ⟨num,self,final⟩ := ar d (by simp; omega) a (List.mem_range.mpr ha)
  have h : ∀ j, j < n →
      (d+a)*t j + (q d a + d*a) * b j + (if i = j then a*a else 0)
      ≤ q d (c j) + d*c j := by
    intro j hj
    have hcap : t j ≤ min (d-a) (d-common n A p j) := ext_le r hi hj p
    have ht : t j ≤ d-a := Nat.le_trans hcap (Nat.min_le_left _ _)
    by_cases he : i = j
    · subst j
      have h1 : c i = d := common_self r hi
      have h2 : b i = 0 := if_neg (Nat.ne_of_lt ha)
      have h3 := Nat.mul_le_mul_left (d+a) ht
      rw [if_pos rfl, h1,h2]
      omega
    rw [if_neg he]
    by_cases eq : common n A p j = d
    · have h1 : c j = a := by
        unfold c a
        rw [common_symm n A i j]
        apply total_congr
        intro k hk
        unfold joint bit
        rw [same_row r hp hj eq k hk]
      have h2 : b j = 1 := if_pos eq
      have h3 : t j = 0 := by omega
      rw [h1,h2,h3]; simp
    · have h2 : b j = 0 := if_neg eq
      simp only [h2, Nat.mul_zero, Nat.add_zero]
      exact num _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le r hi j)))
        (t j) (List.mem_range.mpr (by omega)) (ext_common n A p i j) ht
  have e := total_mono h
  rw [total_add, total_add, total_add, total_scale, total_scale, total_scale,
    point_sum n i (fun _ => a*a), if_pos hi] at e
  have ec : total n c = d*d := common_total r hi
  have et : total n t = d*(d-a) := ext_total r hi p
  have eb : total n b = d-1 := hg
  rw [ec, et, eb, final] at e
  exact Nat.le_of_add_le_add_right e

end Wanless
