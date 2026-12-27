import Wanless.Capacity
namespace Wanless
set_option autoImplicit false
variable {n i j : Nat} {A : Matrix}

/-- Integer payment per ordered row pair, in units of six times the cost.
The arguments are sender multiplicity, recipient multiplicity and overlap. -/
def rate (t s a : Nat) : Nat :=
  if 2 < t then 0
  else if s = 3 then if a = 5 then 12 else 0
  else if s = 4 then
    if a = 5 then (if t = 2 then 20 else 27) else if a = 4 then 8 else 0
  else if s = 5 then
    if a = 2 then 8 else if a = 3 then 28 else if a = 4 then 56 else 0
  else 0

def pay (n : Nat) (A : Matrix) (i j : Nat) :=
  rate (multiplicity n A i) (multiplicity n A j) (common n A i j)
def incoming (n : Nat) (A : Matrix) (i : Nat) := total n (fun j => pay n A j i)
def outgoing (n : Nat) (A : Matrix) (i : Nat) := total n (pay n A i)
def reserve (n : Nat) (A : Matrix) (i : Nat) :=
  160 + outgoing n A i ≤ 6*rowCost n A i + incoming n A i

theorem conserve (h : ∀ i, i < n → reserve n A i) : 80*n ≤ 3*cost n A := by
  have t := total_mono (n := n) (u := fun i => 160 + outgoing n A i)
    (v := fun i => 6*rowCost n A i + incoming n A i) h
  rw [total_add,total_const,total_add,total_scale] at t
  have eq : total n (outgoing n A) = total n (incoming n A) := total_swap _ _ (pay n A)
  unfold cost
  omega

theorem small_sender (hi : multiplicity n A i ≤ 2)
    (h : 160 + outgoing n A i ≤ 6*rowCost n A i) : reserve n A i := by
  have z : incoming n A i = 0 := by
    have e : ∀ j, j < n → pay n A j i = 0 := by
      intro j _
      unfold pay rate
      split
      · rfl
      rw [if_neg (by omega : multiplicity n A i ≠ 3),if_neg (by omega : multiplicity n A i ≠ 4),
          if_neg (by omega : multiplicity n A i ≠ 5)]
    unfold incoming
    rw [total_congr e,total_const,Nat.mul_zero]
  unfold reserve
  rwa [z,Nat.add_zero]

theorem large_receiver (hi : 3 ≤ multiplicity n A i)
    (h : 160 ≤ 6*rowCost n A i + incoming n A i) : reserve n A i := by
  have z : outgoing n A i = 0 := by
    have e : ∀ j, j < n → pay n A i j = 0 :=
      fun _ _ => if_pos (by omega : 2 < multiplicity n A i)
    unfold outgoing
    rw [total_congr e,total_const,Nat.mul_zero]
  unfold reserve
  rwa [z,Nat.add_zero]

theorem received (n : Nat) (A : Matrix) (i j : Nat) :
    pay n A j i = rate (multiplicity n A j) (multiplicity n A i) (common n A i j) := by
  unfold pay
  rw [common_symm]

theorem Free.bounded (w : Free n A) (hi : i < n) (hj : j < n) :
    (multiplicity n A i = 5 → common n A i j ≠ 5) ∧
    (multiplicity n A j = 5 → common n A i j ≠ 5) :=
  ⟨fun e h => w.nc ⟨i,hi,e,j,hj,h⟩,
    fun e h => w.nc ⟨j,hj,e,i,hi,(common_symm n A j i).trans h⟩⟩

theorem Free.cap (w : Free n A) (hi : i < n) (hj : j < n) :
    0 < common n A i j → common n A i j < 6 →
    multiplicity n A i + multiplicity n A j ≤ 6 :=
  fun e h => two_capacity w.r hi hj e (cls_zero (Nat.ne_of_lt h))

theorem part_rel (x : Nat) (h : x ≤ 6) :
    (x = 6 ∧ part x = 0) ∨ (x < 6 ∧ part x = x) := by
  unfold part
  split <;> omega

end Wanless
