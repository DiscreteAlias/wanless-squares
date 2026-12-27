import Wanless.Sums
namespace Wanless
set_option autoImplicit false
variable {A : Matrix} {n d i j : Nat}

theorem bit_sq (A : Matrix) (i k : Nat) : bit A i k * bit A i k = bit A i k := by
  unfold bit
  cases A i k <;> rfl

theorem common_self (h : Regular n d A) (hi : i < n) :
    common n A i i = d := by
  unfold common joint
  simp only [bit_sq, h.1 i hi]

theorem common_symm (n : Nat) (A : Matrix) (i j : Nat) :
    common n A i j = common n A j i :=
  total_congr fun k _ => Nat.mul_comm (bit A i k) (bit A j k)

theorem common_le (h : Regular n d A) (hi : i < n) (j : Nat) :
    common n A i j ≤ d := by
  rw [← h.1 i hi]
  apply total_mono
  intro k _
  unfold joint bit
  cases A j k <;> simp

/-- Includes the diagonal. Each of the d occupied columns contributes d. -/
theorem common_total (h : Regular n d A) (hi : i < n) :
    total n (common n A i) = d*d := by
  unfold common joint
  rw [total_swap]
  calc
    _ = total n (fun k => bit A i k * d) := by
      apply total_congr
      intro k hk
      rw [total_scale, h.2 k hk]
    _ = _ := by rw [total_scale', h.1 i hi]

theorem joint_pairs (n : Nat) (A : Matrix) (i j : Nat) :
    2 * pairs n (fun k l => joint A i j k * joint A i j l) + common n A i j =
      common n A i j * common n A i j := by
  have hh : ∀ k, joint A i j k * joint A i j k = joint A i j k := by
    intro k
    unfold joint bit
    cases A i k <;> cases A j k <;> rfl
  have t := triangle n (fun k l => joint A i j k * joint A i j l)
    (fun _ _ => Nat.mul_comm _ _)
  simp only [total_scale, total_scale', hh] at t
  exact t.symm

theorem pair_fee (h : Regular n 6 A) (hi : i < n) (j : Nat) :
    fee (common n A i j) + 2 * pairs n (fun k l => joint A i j k * joint A i j l)
      = 5 * common n A i j := by
  have t := joint_pairs n A i j
  have v := congrArg (fun x => common n A i j * x)
    (Nat.sub_add_cancel (common_le h hi j))
  simp only [Nat.mul_add] at v
  unfold fee
  omega

theorem sum_pair_fee (h : Regular n 6 A) :
    pairs n (fun i j => fee (common n A i j)) + 2 * squares n A =
      5 * pairs n (common n A) := by
  unfold squares pairs
  simp only [← total_scale, ← total_add]
  apply total_congr
  intro j hj
  apply total_congr
  intro i hi
  simpa only [pairs, ← total_scale] using pair_fee (i := i) h (by omega) j

theorem common_pairs (h : Regular n 6 A) : pairs n (common n A) = 15*n := by
  have t := triangle n (common n A) (common_symm n A)
  have hx : total n (fun i => total n (common n A i)) = n * (6*6) :=
    (total_congr fun _ hi => common_total h hi).trans (total_const _ _)
  have hy : total n (fun i => common n A i i) = n * 6 :=
    (total_congr fun _ hi => common_self h hi).trans (total_const _ _)
  omega

/-- The matrix identity is unconditional apart from the two degree constraints. -/
theorem cost_identity (h : Regular n 6 A) :
    cost n A + 4 * squares n A = 150*n := by
  have t := triangle n (fun i j => fee (common n A i j))
    (fun i j => congrArg fee (common_symm n A i j))
  have hx : total n (fun i => fee (common n A i i)) = 0 := by
    calc
      _ = total n (fun _ => 0) := total_congr fun _ hi => by rw [common_self h hi]; rfl
      _ = 0 := by rw [total_const, Nat.mul_zero]
  have p := sum_pair_fee h
  rw [common_pairs h] at p
  simp only [hx, Nat.add_zero] at t
  unfold cost rowCost
  omega

end Wanless
