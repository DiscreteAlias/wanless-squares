import Wanless.Counting
namespace Wanless
set_option autoImplicit false

def Perm.id (n : Nat) : Perm n :=
  ⟨fun i => i, fun i => i, fun _ hi => hi, fun _ hi => hi, fun _ _ => rfl, fun _ _ => rfl⟩

def Perm.rev {n : Nat} (p : Perm n) : Perm n :=
  ⟨p.inv, p.toFun, p.backward, p.forward, p.right, p.left⟩

def Perm.thenPerm {n : Nat} (p q : Perm n) : Perm n where
  toFun i := q.toFun (p.toFun i)
  inv i := p.inv (q.inv i)
  forward i hi := q.forward _ (p.forward _ hi)
  backward i hi := p.backward _ (q.backward _ hi)
  left i hi := by rw [q.left _ (p.forward i hi), p.left _ hi]
  right i hi := by rw [p.right _ (q.backward i hi), q.right _ hi]

variable {n d : Nat} {A B C : Matrix}

theorem Equivalent.refl (n : Nat) (A : Matrix) : Equivalent n A A :=
  ⟨Perm.id n, Perm.id n, fun _ _ _ _ => rfl⟩

theorem Equivalent.symm (h : Equivalent n A B) : Equivalent n B A := by
  obtain ⟨p,q,e⟩ := h
  refine ⟨p.rev, q.rev, fun i hi j hj => ?_⟩
  change B i j = A (p.inv i) (q.inv j)
  rw [e _ (p.backward _ hi) _ (q.backward _ hj), p.right _ hi, q.right _ hj]

theorem Equivalent.trans (h : Equivalent n A B) (s : Equivalent n B C) : Equivalent n A C := by
  obtain ⟨p,q,e⟩ := h
  obtain ⟨r,t,f⟩ := s
  exact ⟨p.thenPerm r, q.thenPerm t, fun i hi j hj =>
    (e i hi j hj).trans (f _ (p.forward i hi) _ (q.forward j hj))⟩

theorem point_sum (n k : Nat) (u : Nat → Nat) :
    total n (fun i => if k = i then u i else 0) = if k < n then u k else 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [total_succ, ih]
    by_cases hk : k < n
    · simp [hk, show k < n+1 by omega, show k ≠ n by omega]
    · by_cases e : k = n
      · simp [e]
      · simp [hk, e, show ¬ k < n+1 by omega]

theorem perm_sum (p : Perm n) (u : Nat → Nat) :
    total n (fun i => u (p.toFun i)) = total n u := by
  calc
    _ = total n (fun i => total n fun j => if p.toFun i = j then u j else 0) := by
      apply total_congr
      intro i hi
      rw [point_sum, if_pos (p.forward _ hi)]
    _ = total n (fun j => total n fun i => if p.toFun i = j then u j else 0) := total_swap _ _ _
    _ = _ := by
      apply total_congr
      intro j hj
      calc
        _ = total n (fun i => if p.inv j = i then u j else 0) := by
          apply total_congr
          intro i hi
          have e : p.toFun i = j ↔ p.inv j = i :=
            ⟨fun h => by rw [← h, p.left i hi], fun h => by rw [← h, p.right j hj]⟩
          simp only [e]
        _ = u j := by rw [point_sum n (p.inv j) (fun _ => u j), if_pos (p.backward _ hj)]

theorem Equivalent.regular (h : Equivalent n A B) (r : Regular n d B) : Regular n d A := by
  obtain ⟨p,q,e⟩ := h
  constructor
  · intro i hi
    rw [← r.1 _ (p.forward _ hi), ← perm_sum q (bit B (p.toFun i))]
    exact total_congr fun j hj => congrArg Bool.toNat (e i hi j hj)
  · intro j hj
    rw [← r.2 _ (q.forward _ hj), ← perm_sum p (fun i => bit B i (q.toFun j))]
    exact total_congr fun i hi => congrArg Bool.toNat (e i hi j hj)

theorem Equivalent.cost_eq (h : Equivalent n A B) : cost n A = cost n B := by
  obtain ⟨p,q,e⟩ := h
  unfold cost
  rw [← perm_sum p (rowCost n B)]
  apply total_congr
  intro i hi
  unfold rowCost
  rw [← perm_sum p (fun j => fee (common n B (p.toFun i) j))]
  apply total_congr
  intro j hj
  apply congrArg fee
  unfold common
  rw [← perm_sum q (joint B (p.toFun i) (p.toFun j))]
  exact total_congr fun k hk => by
    unfold joint bit
    rw [e i hi k hk, e j hj k hk]

theorem Equivalent.squares_eq (h : Equivalent n A B) (r : Regular n 6 A) :
    squares n A = squares n B := by
  have := h.cost_eq
  have hA := cost_identity r
  have hB := cost_identity (h.symm.regular r)
  omega

end Wanless
