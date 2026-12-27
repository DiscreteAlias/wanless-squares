import Wanless.Selection
namespace Wanless.View
set_option autoImplicit false
variable {n : Nat} {A : Matrix} (w : View n A)

theorem x_lower (hlen : w.a.length ≤ 6) (i : Nat) (hi : i ∈ w.Y) :
    L w.a (common n A w.p i) ≤ w.x i := by
  let b := 6 - common n A w.p i
  let t := fun j => min b (6 - common n A w.p j)
  let e := fun j => common n A w.p j - common n A w.p i
  have hc : s w.C (ext n A w.p i) = w.C.length*0 := by
    rw [← s_const]
    apply s_congr
    intro j hj
    have h := ext_le w.reg (w.hy _ hi).1 (w.hc _ hj).1 w.p
    rw [(w.hc _ hj).2] at h
    omega
  have cap : s w.Y (ext n A w.p i) ≤ s w.Y t :=
    s_le fun j hj => ext_le w.reg (w.hy _ hi).1 (w.hy _ hj).1 w.p
  have hz : s w.Z (ext n A w.p i) ≤ w.x i := s_le fun j _ => ext_common n A w.p i j
  have eq : s w.Y t + s w.Y e = w.Y.length * b := by
    rw [← s_add, ← s_const]
    apply s_congr
    intro j hj
    have := (w.hy _ hj).2.2
    unfold t b e
    omega
  have ht : s w.C (ext n A w.p i) + s w.Y (ext n A w.p i) +
      s w.Z (ext n A w.p i) = 6*b :=
    (w.splitSum _).symm.trans (ext_total w.reg (w.hy i hi).1 w.p)
  have l : w.Y.length ≤ 6 := by simpa only [a,List.length_map] using hlen
  have idm : (6-w.Y.length)*b + w.Y.length*b = 6*b := by
    rw [← Nat.add_mul, Nat.sub_add_cancel l]
  unfold L a
  rw [List.length_map]
  change (6-w.Y.length)*b + s (w.Y.map (common n A w.p))
    (fun j => j - common n A w.p i) ≤ _
  rw [s_map]
  change (6-w.Y.length)*b + s w.Y e ≤ _
  omega

theorem mixed_lower (hlen : w.a.length ≤ 6) (i : Nat) (hi : i ∈ w.Y) :
    K n w.Z.length w.a (common n A w.p i) ≤ w.mixed i := by
  unfold K mixed
  split
  · rename_i hp
    obtain ⟨h,hn⟩ := hp
    rw [Nat.mul_comm, ← s_const]
    apply s_le
    intro u hu
    have e := three_rows w.reg w.hp (w.hy i hi).1 (w.hz u hu).1
    have cap := intersect_cap w.reg (w.hy i hi).1 w.p u
    have z := (w.hz u hu).2
    have he : common n A i u = 1 ∨ common n A i u = 2 ∨ common n A i u = 3 ∨
        common n A i u = 4 ∨ common n A i u = 5 := by omega
    rcases he with h'|h'|h'|h'|h' <;> rw [h'] <;> decide
  · apply Nat.le_trans (Nat.mul_le_mul_left _ (w.x_lower hlen i hi))
    unfold x
    rw [← s_mul]
    apply s_le
    intro u hu
    have cap := intersect_cap w.reg (w.hy i hi).1 w.p u
    have z := (w.hz u hu).2
    rw [Nat.mul_comm]
    exact Nat.mul_le_mul_left _ (by omega : common n A w.p i ≤ 6 - common n A i u)

theorem sumD : s w.Z w.D + w.Z.length * 36 =
    w.Z.length * (w.Z.length*6) + w.X := by
  have h := s_congr (l := w.Z) (fun u hu => w.D_eq u hu)
  simpa only [s_add, s_const, w.reverse] using h

theorem internal :
    6*(18-n)*w.Z.length*w.Z.length + (18-n)*w.X ≤ w.U + 36*(18-n)*w.Z.length := by
  let k := 18-n
  have h : k*s w.Z w.D ≤ w.U := by
    rw [← s_mul]
    apply s_le
    intro u hu
    unfold D
    rw [← s_mul]
    apply s_le
    intro v hv
    have l := three_rows w.reg w.hp (w.hz u hu).1 (w.hz v hv).1
    rw [(w.hz u hu).2, (w.hz v hv).2] at l
    exact Nat.mul_le_mul_right (6 - common n A u v) (by unfold k; omega : k ≤ common n A u v)
  have ht := congrArg (k * ·) w.sumD
  simp only [Nat.mul_add] at ht
  have e1 : k * (w.Z.length * 36) = 36*k*w.Z.length := by ac_rfl
  have e2 : k * (w.Z.length * (w.Z.length * 6)) = 6*k*w.Z.length*w.Z.length := by ac_rfl
  rw [e1, e2] at ht
  unfold k at *
  omega

theorem local_bound (hlen : w.a.length ≤ 6) :
    bound n w.C.length w.a ≤ cost n A := by
  have hy : s w.a (fun b => max (charge w.a)
      (w.C.length * fee b + K n w.Z.length w.a b)) ≤ s w.Y (rowCost n A) := by
    unfold a
    rw [s_map]
    apply s_le
    intro i hi
    apply Nat.max_le.mpr
    constructor
    · exact w.price ▸ w.least _ (w.hy _ hi).1
    · have h := w.mixed_lower hlen i hi
      unfold rowCost
      rw [w.splitSum, w.from_C]
      unfold mixed a at h
      omega
  have hmix : s w.a (fun b => (18-n) * L w.a b + K n w.Z.length w.a b) ≤
      (18-n) * w.X + s w.Y w.mixed := by
    unfold a X
    rw [s_map, ← s_mul, ← s_add]
    exact s_le fun i hi => Nat.add_le_add
      (Nat.mul_le_mul_left _ (w.x_lower hlen i hi)) (w.mixed_lower hlen i hi)
  have z : n-w.C.length-w.a.length = w.Z.length := by
    unfold a
    rw [List.length_map]
    have := w.sizes
    omega
  unfold bound cost
  simp only [z]
  rw [w.splitSum, w.C_cost, w.price]
  apply Nat.add_le_add (Nat.add_le_add (Nat.le_refl _) hy)
  apply Nat.max_le.mpr
  constructor
  · rw [← w.price]; exact w.Z_min
  · rw [w.reversed_cost]
    have h := w.internal
    change 6*(18-n)*w.Z.length*w.Z.length +
      s w.a (fun b => (18-n) * L w.a b + K n w.Z.length w.a b) -
        36*(18-n)*w.Z.length ≤ _
    omega

end Wanless.View
