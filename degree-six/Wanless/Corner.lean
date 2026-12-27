import Wanless.Bound
namespace Wanless.View
set_option autoImplicit false
variable {A : Matrix} (w : View 16 A)

/-- In the six-five case a fourth row gives the extra unit missing from the
three-row estimate. Sum over the six choices of the fourth row. -/
theorem corner_point (h5 : ∀ i ∈ w.Y, common 16 A w.p i = 5)
    (hy : w.Y.length = 6) (u : Nat) (hu : u ∈ w.Z) (v : Nat) (hv : v ∈ w.Z) :
    18 * w.diff u v ≤ w.d u * w.diff u v + w.d v * w.diff u v +
      6 * fee (common 16 A u v) := by
  have hc : s w.Y (fun _ => 3) ≤ s w.Y
      (fun i => common 16 A u i + common 16 A v i + common 16 A u v) := by
    apply s_le
    intro i hi
    have h := four_rows w.reg w.hp (w.hy i hi).1 (w.hz u hu).1 (w.hz v hv).1
    rw [h5 i hi, (w.hz u hu).2, (w.hz v hv).2,
        common_symm 16 A i u, common_symm 16 A i v] at h
    omega
  rw [s_add, s_add, s_const, s_const, hy] at hc
  have t := Nat.mul_le_mul_right (w.diff u v) hc
  rw [Nat.add_mul, Nat.add_mul, Nat.mul_assoc 6 (common 16 A u v)] at t
  exact t

/-- The two endpoint terms have the same sum, including zero diagonal weights. -/
theorem endpoint (hz : w.Z.length = 9) (hd : ∀ u ∈ w.Z, w.d u ≤ 6) :
    s w.Z (fun u => s w.Z (fun v => w.d u * w.diff u v)) ≤ 24*w.X := by
  rw [← w.reverse, ← s_mul]
  apply s_le
  intro u hu
  rw [s_mul, Nat.mul_comm (w.d u)]
  have h := w.D_eq u hu
  rw [hz] at h
  have h' := hd u hu
  exact Nat.mul_le_mul_right (w.d u) (by change w.D u ≤ 24; omega)

theorem corner_Z (h5 : ∀ i ∈ w.Y, common 16 A w.p i = 5)
    (hy : w.Y.length = 6) (hz : w.Z.length = 9) :
    486 ≤ s w.Z (rowCost 16 A) := by
  have h1 : ∀ i ∈ w.Y, ∀ u ∈ w.Z, common 16 A i u ≤ 1 := by
    intro i hi u hu
    have h := intersect_cap w.reg (w.hy i hi).1 w.p u
    rw [h5 i hi, (w.hz u hu).2] at h
    omega
  have hd : ∀ u ∈ w.Z, w.d u ≤ 6 := by
    intro u hu
    calc
      _ ≤ s w.Y (fun _ => 1) := by
        apply s_le
        intro i hi
        rw [common_symm 16 A u i]
        exact h1 i hi u hu
      _ = 6 := by rw [s_const, hy]
  have he := w.endpoint hz hd
  have he' : s w.Z (fun u => s w.Z (fun v => w.d v * w.diff u v)) ≤ 24*w.X := by
    rw [s_swap]
    apply Nat.le_trans _ he
    apply s_le
    intro u _
    apply s_le
    intro v _
    unfold diff
    rw [common_symm 16 A v u]
    exact Nat.le_refl _
  have e : s w.Y w.mixed = 5*w.X := by
    unfold X mixed x
    rw [← s_mul]
    apply s_congr
    intro i hi
    rw [← s_mul]
    apply s_congr
    intro u hu
    have hc : common 16 A i u = 0 ∨ common 16 A i u = 1 := by
      have := h1 i hi u hu
      omega
    rcases hc with h|h <;> rw [h] <;> rfl
  have t := s_le (l := w.Z) fun u hu => s_le (l := w.Z) fun v hv =>
    w.corner_point h5 hy u hu v hv
  simp only [s_add, s_mul _ 18, s_mul _ 6] at t
  have h := w.sumD
  rw [hz] at h
  rw [w.reversed_cost, e]
  unfold D at h
  unfold U
  omega

theorem corner_bound (ha : w.a = corner) : 696 ≤ cost 16 A := by
  have h5 : ∀ i ∈ w.Y, common 16 A w.p i = 5 := by
    intro i hi
    have he : common 16 A w.p i ∈ w.a := List.mem_map.mpr ⟨i,hi,rfl⟩
    simpa [ha, corner] using he
  have hy : w.Y.length = 6 := by
    have eq := congrArg List.length ha
    simpa [a,corner] using eq
  have hc : w.C.length = 1 := by
    have h := w.slots
    rw [ha] at h
    have h30 : corner.sum = 30 := by decide
    omega
  have hz : w.Z.length = 9 := by have := w.sizes; omega
  have he := w.corner_Z h5 hy hz
  have m30 : w.m = 30 := w.price.trans ((congrArg charge ha).trans (by decide))
  have y := w.Y_min
  rw [hy, m30] at y
  unfold cost
  rw [w.splitSum, w.C_cost, hc, m30]
  omega

end Wanless.View
