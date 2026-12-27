import Wanless.Segments
import Wanless.Patterns
namespace Wanless
set_option autoImplicit false
variable {n d p i j u v : Nat} {A : Matrix}

theorem three_rows (r : Regular n d A) (hp : p < n) (hu : u < n) (hv : v < n) :
    3*d ≤ n + common n A p u + common n A p v + common n A u v := by
  have h : total n (fun k => bit A p k + bit A u k + bit A v k) ≤
      total n (fun k => 1 + joint A p u k + joint A p v k + joint A u v k) := by
    apply total_mono
    intro k _
    unfold joint bit
    cases A p k <;> cases A u k <;> cases A v k <;> decide
  simp only [total_add, total_const, r.1 _ hp, r.1 _ hu, r.1 _ hv] at h
  unfold common
  omega

theorem four_rows (r : Regular n 6 A) (hp : p < n) (hi : i < n)
    (hu : u < n) (hv : v < n) :
    24 ≤ n + common n A p i + common n A p u + common n A p v +
       common n A i u + common n A i v + common n A u v := by
  have h : total n (fun k => bit A p k + bit A i k + bit A u k + bit A v k) ≤
      total n (fun k => 1 + joint A p i k + joint A p u k + joint A p v k
        + joint A i u k + joint A i v k + joint A u v k) := by
    apply total_mono
    intro k _
    unfold joint bit
    cases A p k <;> cases A i k <;> cases A u k <;> cases A v k <;> decide
  simp only [total_add, total_const, r.1 _ hp, r.1 _ hi, r.1 _ hu, r.1 _ hv] at h
  unfold common
  omega

theorem intersect_cap (r : Regular n 6 A) (hi : i < n) (p j : Nat) :
    common n A p i + common n A i j ≤ 6 + common n A p j := by
  have h : total n (fun k => joint A p i k + joint A i j k) ≤
      total n (fun k => bit A i k + joint A p j k) := by
    apply total_mono
    intro k _
    unfold joint bit
    cases A p k <;> cases A i k <;> cases A j k <;> decide
  rw [total_add, total_add, r.1 _ hi] at h
  exact h

theorem same_common (r : Regular n 6 A) (hp : p < n) (hi : i < n)
    (eq : common n A p i = 6) (j : Nat) :
    common n A i j = common n A p j := by
  have h := intersect_cap r hi p j
  have h' := intersect_cap r hp i j
  rw [common_symm n A i p] at h'
  omega

def outside (A : Matrix) (p i k : Nat) := bit A i k - joint A p i k
def ext (n : Nat) (A : Matrix) (p i j : Nat) :=
  total n fun k => outside A p i k * bit A j k

theorem outside_total (r : Regular n d A) (hi : i < n) (p : Nat) :
    total n (outside A p i) = d - common n A p i := by
  have e : total n (outside A p i) + common n A p i = total n (bit A i) := by
    unfold common
    rw [← total_add]
    apply total_congr
    intro k _
    unfold outside joint bit
    cases A p k <;> cases A i k <;> rfl
  rw [r.1 _ hi] at e
  omega

theorem ext_total (r : Regular n d A) (hi : i < n) (p : Nat) :
    total n (ext n A p i) = d * (d - common n A p i) := by
  unfold ext
  rw [total_swap]
  calc
    _ = total n (fun k => outside A p i k * d) := by
      apply total_congr
      intro k hk
      rw [total_scale, r.2 _ hk]
    _ = _ := by rw [total_scale', outside_total r hi, Nat.mul_comm]

theorem ext_le (r : Regular n d A) (hi : i < n) (hj : j < n) (p : Nat) :
    ext n A p i j ≤ min (d - common n A p i) (d - common n A p j) := by
  rw [← outside_total r hi, ← outside_total r hj, Nat.le_min]
  constructor <;> apply total_mono <;> intro k _ <;> unfold outside joint bit <;>
    cases A p k <;> cases A i k <;> cases A j k <;> decide

theorem ext_common (n : Nat) (A : Matrix) (p i j : Nat) :
    ext n A p i j ≤ common n A i j := by
  apply total_mono
  intro k _
  unfold outside joint bit
  cases A p k <;> cases A i k <;> cases A j k <;> decide

end Wanless
