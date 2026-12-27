import Wanless.Extract
namespace Wanless
set_option autoImplicit false
variable {n d : Nat} {A B : Matrix}

def Uniform (n d : Nat) (A : Matrix) : Prop :=
  ∀ i, i < n → ∀ j, j < n → common n A i j = 0 ∨ common n A i j = d

theorem Equivalent.uniform (h : Equivalent n A B) (u : Uniform n d B) : Uniform n d A := by
  obtain ⟨p,q,e⟩ := h
  intro i hi j hj
  have c : common n A i j = common n B (p.toFun i) (p.toFun j) := by
    unfold common
    rw [← perm_sum q (joint B (p.toFun i) (p.toFun j))]
    exact total_congr fun k hk => by
      unfold joint bit
      rw [e i hi k hk, e j hj k hk]
  rw [c]
  exact u _ (p.forward i hi) _ (p.forward j hj)

theorem degree_le (r : Regular n d A) (hn : 0 < n) : d ≤ n := by
  have h : total n (bit A 0) ≤ total n (fun _ => 1) :=
    total_mono fun i _ => bit_bound A 0 i
  rwa [r.1 0 hn, total_const, Nat.mul_one] at h

theorem complete_class (hd : 0 < d) (r : Regular d d A) :
    Equivalent d A (E d d) := by
  refine ⟨Perm.id d, Perm.id d, fun i hi j hj => ?_⟩
  have e : total d (bit A i) = total d (fun _ => 1) := by
    rw [r.1 i hi, total_const, Nat.mul_one]
  have h : bit A i j = 1 := tight (fun k _ => bit_bound A i k) e j hj
  rw [E, if_neg (by omega), if_neg (by omega), Nat.sub_self, E, if_pos (Or.inl rfl)]
  unfold bit at h
  cases e' : A i j <;> simp [e'] at *

/-- Equality when every two rows are disjoint or identical, in arbitrary degree. -/
theorem uniform_class (hn : 0 < n) (hd : 0 < d) (r : Regular n d A)
    (u : Uniform n d A) : Equivalent n A (E n d) := by
  induction n using Nat.strongRecOn generalizing A with
  | ind n ih =>
    have hv := degree_le r hn
    by_cases he : n = d
    · subst n; exact complete_class hd r
    let f := fun i => if common n A 0 i = d then 1 else 0
    have e : d * total n f = d*d := by
      rw [← total_scale, ← common_total r hn]
      apply total_congr
      intro i hi
      unfold f
      rcases u _ hn i hi with h|h
      · simp [h, show 0 ≠ d by omega]
      · simp [h]
    have high : d ≤ total n f := Nat.le_of_mul_le_mul_left (Nat.le_of_eq e.symm) hd
    obtain ⟨B,b⟩ := isolate hd r hn high
    obtain ⟨m,hm,h⟩ : ∃ m, 0 < m ∧ n = d+m := ⟨n-d,by omega,by omega⟩
    subst n
    have rb : Regular m d B := regular_diag.mp (b.symm.regular r)
    have ub : Uniform m d B := by
      intro i hi j hj
      have t := b.symm.uniform u (d+i) (by omega) (d+j) (by omega)
      rwa [common_bottom] at t
    rw [E_diag m hd (degree_le rb hm)]
    exact b.trans ((ih m (by omega) hm rb ub).extend d)

def negative (A : Matrix) : Matrix := fun i j => !(A i j)

theorem complement_sum (n : Nat) (f : Nat → Bool) :
    total n (fun i => (!f i).toNat) + total n (fun i => (f i).toNat) = n := by
  calc
    _ = total n (fun _ => 1) := by
      rw [← total_add]
      apply total_congr
      intro i _
      cases f i <;> rfl
    _ = n := by rw [total_const, Nat.mul_one]

theorem negative_regular (r : Regular n d A) : Regular n (n-d) (negative A) := by
  constructor
  · intro i hi
    have h : total n (bit (negative A) i) + total n (bit A i) = n := complement_sum n (A i)
    rw [r.1 _ hi] at h
    omega
  · intro j hj
    have h : total n (fun i => bit (negative A) i j) +
        total n (fun i => bit A i j) = n := complement_sum n (fun i => A i j)
    rw [r.2 _ hj] at h
    omega

theorem negative_common (r : Regular n d A) (i : Nat) (hi : i < n) (j : Nat) (hj : j < n) :
    common n (negative A) i j + 2*d = n + common n A i j := by
  have h : total n (fun k => joint (negative A) i j k + bit A i k + bit A j k) =
      total n (fun k => 1 + joint A i j k) := by
    apply total_congr
    intro k _
    unfold joint bit negative
    cases A i k <;> cases A j k <;> rfl
  simp only [total_add, total_const, r.1 _ hi, r.1 _ hj] at h
  unfold common
  omega

end Wanless
