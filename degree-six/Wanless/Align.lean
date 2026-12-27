import Wanless.Candidate
import Wanless.Local
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A : Matrix}

def keepLast (n : Nat) (f : Nat → Nat) (i : Nat) := if i < n then f i else i

theorem keep_bound {f : Nat → Nat} (h : ∀ i, i < n → f i < n)
    (i : Nat) (hi : i < n+1) : keepLast n f i < n+1 := by
  unfold keepLast
  split
  · exact Nat.lt_succ_of_lt (h _ ‹_›)
  · omega

theorem keep_inv {f g : Nat → Nat} (h : ∀ i, i < n → f i < n)
    (k : ∀ i, i < n → g (f i) = i) (i : Nat) (_ : i < n+1) :
    keepLast n g (keepLast n f i) = i := by
  by_cases e : i < n
  · simp [keepLast,e,h i e,k i e]
  · simp [keepLast,e]

def Perm.snoc (p : Perm n) : Perm (n+1) :=
  ⟨keepLast n p.toFun,keepLast n p.inv, keep_bound p.forward, keep_bound p.backward,
    keep_inv p.forward p.left, keep_inv p.backward p.right⟩

def flipAt (k n i : Nat) := if i = n then k else if i = k then n else i

theorem flip_inv (k n i : Nat) : flipAt k n (flipAt k n i) = i := by
  unfold flipAt
  repeat' split
  all_goals omega

def swapLast (k : Nat) (h : k ≤ n) : Perm (n+1) :=
  let b : ∀ i, i < n+1 → flipAt k n i < n+1 := by
    intro i hi
    unfold flipAt
    repeat' split
    all_goals omega
  ⟨flipAt k n, flipAt k n, b, b, fun i _ => flip_inv _ _ i, fun i _ => flip_inv _ _ i⟩

theorem align (n : Nat) (f : Nat → Nat) (hf : ∀ i, f i ≤ 1) :
    ∃ p : Perm n, ∀ i, i < n → (p.toFun i < total n f ↔ f i = 1) := by
  induction n with
  | zero => exact ⟨Perm.id 0, fun i hi => by omega⟩
  | succ n ih =>
    obtain ⟨p,hp⟩ := ih
    have hn := hf n
    have h : total n f ≤ n := by
      have hx : total n f ≤ total n (fun _ => 1) := total_mono fun i _ => hf i
      rwa [total_const, Nat.mul_one] at hx
    by_cases b : f n = 1
    · refine ⟨p.snoc.thenPerm (swapLast (total n f) h), fun i hi => ?_⟩
      change flipAt (total n f) n (keepLast n p.toFun i) < total (n+1) f ↔ _
      rw [total_succ,b]
      by_cases he : i = n
      · subst i; simp [keepLast,flipAt,b]
      have hi' : i < n := by omega
      have e := hp _ hi'
      have t := p.forward _ hi'
      unfold keepLast flipAt
      rw [if_pos hi', if_neg (by omega : p.toFun i ≠ n)]
      split <;> omega
    · refine ⟨p.snoc, fun i hi => ?_⟩
      change keepLast n p.toFun i < total (n+1) f ↔ _
      rw [total_succ, show f n = 0 by omega, Nat.add_zero]
      unfold keepLast
      split
      · exact hp _ ‹_›
      · have : i = n := by omega
        subst i
        omega

theorem bit_bound (A : Matrix) (i j : Nat) : bit A i j ≤ 1 := by
  unfold bit; cases A i j <;> decide

theorem point_le {i : Nat} (hi : i < n) (u : Nat → Nat) : u i ≤ total n u := by
  rw [← s_range]
  exact s_single _ (List.mem_range.mpr hi) _

theorem tight {u v : Nat → Nat} (le : ∀ i, i < n → u i ≤ v i)
    (eq : total n u = total n v) (i : Nat) (hi : i < n) : u i = v i := by
  have h : total n (fun j => v j - u j) + total n u = total n v := by
    rw [← total_add]
    exact total_congr fun j hj => Nat.sub_add_cancel (le _ hj)
  have b := point_le hi (fun j => v j - u j)
  have := le i hi
  omega

theorem same_row {i p d : Nat} (r : Regular n d A) (hp : p < n) (hi : i < n)
    (e : common n A p i = d) (j : Nat) (hj : j < n) : A i j = A p j := by
  have h1 : joint A p i j = bit A i j :=
    tight (fun k _ => by unfold joint bit; cases A p k <;> simp)
      (e.trans (r.1 _ hi).symm) j hj
  have h2 : joint A p i j = bit A p j :=
    tight (fun k _ => by unfold joint bit; cases A i k <;> simp)
      (e.trans (r.1 _ hp).symm) j hj
  have he := h1.symm.trans h2
  unfold bit at he
  cases t : A i j <;> cases h : A p j <;> simp [t,h] at *

end Wanless
