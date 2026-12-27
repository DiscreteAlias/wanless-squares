import Wanless.Incidence
namespace Wanless
set_option autoImplicit false
variable {A B : Matrix} {n i j k : Nat}

/-- A is B with exactly one new 1 at (i,k). -/
def Step (A B : Matrix) (i k : Nat) :=
  ∀ u v, bit A u v = bit B u v + unitAt i u * unitAt k v

theorem erase_edge (h : bit A i k = 1) : ∃ B, Step A B i k := by
  refine ⟨fun u v => if i = u ∧ k = v then false else A u v, ?_⟩
  intro u v
  by_cases e : i = u <;> by_cases f : k = v <;> simp [bit,unitAt,e,f]
  subst u; subst v; simpa [bit] using h

theorem add_edge (h : bit A i k = 0) : ∃ B, Step B A i k := by
  refine ⟨fun u v => if i = u ∧ k = v then true else A u v, ?_⟩
  intro u v
  by_cases e : i = u <;> by_cases f : k = v <;> simp [bit,unitAt,e,f]
  subst u; subst v; simpa [bit] using h

namespace Step
theorem sub (h : Step A B i k) : Below B A := by
  intro u v; rw [h]; exact Nat.le_add_right _ _

theorem present (h : Step A B i k) : bit A i k = 1 := by
  have e := h i k
  simp [unitAt] at e
  have := bit_bound A i k
  omega

theorem elsewhere (h : Step A B i k) (hne : i ≠ j) (v : Nat) :
    bit A j v = bit B j v := by simp [h j v, unitAt, hne]

theorem row (h : Step A B i k) (hk : k < n) (u : Nat) :
    total n (bit A u) = total n (bit B u) + unitAt i u := by
  have eq := total_congr (n := n) fun j _ => h u j
  rwa [total_add,total_scale,unit_sum n hk,Nat.mul_one] at eq

theorem col (h : Step A B i k) (hi : i < n) (v : Nat) :
    total n (fun u => bit A u v) = total n (fun u => bit B u v) + unitAt k v := by
  have eq := total_congr (n := n) fun j _ => h j v
  rwa [total_add,total_scale',unit_sum n hi,Nat.one_mul] at eq

theorem diff (h : Step A B i k) (hk : k < n) (hne : i ≠ j) :
    common n A i j = common n B i j + bit A j k := by
  unfold common
  rw [← unit_eval hk (bit A j), ← total_add]
  apply total_congr
  intro v _
  unfold joint
  rw [h i v, h.elsewhere hne v]
  simp [unitAt, Nat.add_mul]
end Step

def doublets (x : Nat) := x * (x-1)
def rect (n : Nat) (A : Matrix) (u v : Nat) :=
  if u = v then 0 else doublets (common n A u v)
def ordered (n : Nat) (A : Matrix) := total n (fun u => total n (rect n A u))
def hit (n : Nat) (A : Matrix) (i k j : Nat) :=
  if i = j then 0 else bit A j k * (common n A i j - 1)
def damage (n : Nat) (A : Matrix) (i k : Nat) := total n (hit n A i k)

theorem ordered_eq (r : Regular n 6 A) : ordered n A = 4*squares n A := by
  have h : ∀ i, i < n → ∀ j, j < n →
      rect n A i j + fee (common n A i j) + 30*unitAt i j = 5 * common n A i j := by
    intro u hu v _
    by_cases e : u = v
    · subst v; rw [common_self r hu]; simp [rect,unitAt]
      rfl
    have check : ∀ x ∈ List.range 7, doublets x + fee x = 5*x := by decide
    simpa [rect,unitAt,e] using check _ (List.mem_range.mpr (Nat.lt_succ_of_le (common_le r hu v)))
  have step : ∀ u, u < n → total n (rect n A u) + rowCost n A u = 150 := by
    intro u hu
    have t := total_congr (h u hu)
    rw [total_add,total_add,total_scale,total_scale,unit_sum n hu,common_total r hu] at t
    unfold rowCost; omega
  have all := total_congr step
  rw [total_add,total_const] at all
  have t := cost_identity r
  unfold ordered cost at *
  omega

theorem damage_mono (b : Below B A) (n i k : Nat) : damage n B i k ≤ damage n A i k := by
  apply total_mono
  intro v _
  unfold hit
  split
  · exact Nat.le_refl _
  · exact Nat.mul_le_mul (b v k) (Nat.sub_le_sub_right (b.common_le n i v) 1)

theorem Step.delta (h : Step A B i k) (hi : i < n) (hk : k < n) :
    ordered n A = ordered n B + 4*damage n A i k := by
  let d := hit n A i k
  have one : ∀ v, rect n A i v = rect n B i v + 2*d v := by
    intro v
    by_cases e : i = v
    · simp [rect,d,hit,e]
    unfold d hit rect
    rw [if_neg e,if_neg e,if_neg e,h.diff hk e]
    have l := bit_bound A v k
    have hv : bit A v k = 0 ∨ bit A v k = 1 := by omega
    rcases hv with b|b
    · simp [b]
    rw [b]
    simp only [doublets,Nat.add_sub_cancel,Nat.one_mul]
    generalize common n B i v = x
    cases x with
    | zero => rfl
    | succ x =>
      simp only [Nat.succ_eq_add_one,Nat.add_sub_cancel,Nat.add_mul,Nat.mul_add,
        Nat.one_mul,Nat.mul_one]
      omega
  have pair : ∀ u v, rect n A u v = rect n B u v +
      2*(unitAt i u * d v) + 2*(unitAt i v * d u) := by
    intro u v
    by_cases x : i = u
    · subst u; have z : d i = 0 := if_pos rfl
      simp [one v,unitAt,z]
    by_cases y : i = v
    · subst v
      have z : d i = 0 := if_pos rfl
      have sym : ∀ M, rect n M u i = rect n M i u := by
        intro M; simp [rect,x,Ne.symm x,common_symm n M u i]
      rw [sym A, sym B, one]
      simp [unitAt,z]
    have same : common n A u v = common n B u v :=
      total_congr fun j _ => by unfold joint; rw [h.elsewhere x, h.elsewhere y]
    simp [rect,same,unitAt,x,y]
  have both := total_congr (n := n) fun u _ => total_congr (n := n) fun v _ => pair u v
  simp only [total_add, total_scale, total_scale', unit_sum n hi, Nat.one_mul, Nat.mul_one] at both
  change ordered n A = ordered n B + 4*total n d
  unfold ordered
  omega

end Wanless
