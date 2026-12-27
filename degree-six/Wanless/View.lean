import Wanless.Geometry
namespace Wanless
set_option autoImplicit false

def multiplicity (n : Nat) (A : Matrix) (p : Nat) :=
  total n fun j => if common n A p j = 6 then 1 else 0

def SmallClasses (n : Nat) (A : Matrix) :=
  ∀ p, p < n → multiplicity n A p ≤ 5

structure View (n : Nat) (A : Matrix) where
  reg : Regular n 6 A
  p : Nat
  hp : p < n
  least : ∀ i, i < n → rowCost n A p ≤ rowCost n A i
  C : List Nat
  Y : List Nat
  Z : List Nat
  splitSum : ∀ f, total n f = s C f + s Y f + s Z f
  hc : ∀ j ∈ C, j < n ∧ common n A p j = 6
  hy : ∀ j ∈ Y, j < n ∧ 1 ≤ common n A p j ∧ common n A p j ≤ 5
  hz : ∀ j ∈ Z, j < n ∧ common n A p j = 0
  sorted : Sorted 5 (Y.map (common n A p))
  size : 1 ≤ C.length ∧ C.length ≤ 5

namespace View
variable {n : Nat} {A : Matrix} (w : View n A)
def a := w.Y.map (common n A w.p)
def m := rowCost n A w.p
def x (i : Nat) := s w.Z (common n A i)
def mixed (i : Nat) := s w.Z (fun u => fee (common n A i u))
def d (u : Nat) := s w.Y (common n A u)
def diff (_w : View n A) (u v : Nat) := 6 - common n A u v
def D (u : Nat) := s w.Z (w.diff u)
def U := s w.Z fun u => s w.Z fun v => fee (common n A u v)
def X := s w.Y w.x

theorem sizes : n = w.C.length + w.Y.length + w.Z.length := by
  have h := w.splitSum (fun _ => 1)
  simpa only [s_const, total_const, Nat.mul_one] using h

theorem slots : w.a.sum = 6 * (6 - w.C.length) := by
  have h := w.splitSum (common n A w.p)
  have e : s w.C (common n A w.p) = w.C.length*6 :=
    (s_congr fun i hi => (w.hc i hi).2).trans (s_const _ _)
  have z : s w.Z (common n A w.p) = w.Z.length*0 :=
    (s_congr fun i hi => (w.hz i hi).2).trans (s_const _ _)
  rw [common_total w.reg w.hp, e, z] at h
  change s w.Y (common n A w.p) = _
  omega

theorem price : w.m = charge w.a := by
  unfold m rowCost
  rw [w.splitSum]
  have e : s w.C (fun i => fee (common n A w.p i)) = w.C.length * fee 6 :=
    (s_congr fun i hi => congrArg fee (w.hc i hi).2).trans (s_const _ _)
  have z : s w.Z (fun i => fee (common n A w.p i)) = w.Z.length * fee 0 :=
    (s_congr fun i hi => congrArg fee (w.hz i hi).2).trans (s_const _ _)
  change _ = s w.a fee
  unfold a
  rw [s_map, e, z]
  simp [fee]

theorem minimum : n*w.m ≤ cost n A := by
  rw [← total_const]
  exact total_mono w.least

theorem C_cost : s w.C (rowCost n A) = w.C.length*w.m := by
  rw [← s_const]
  apply s_congr
  intro i hi
  exact total_congr fun j _ => congrArg fee
    (same_common w.reg w.hp (w.hc i hi).1 (w.hc i hi).2 j)

theorem from_C (i : Nat) :
    s w.C (fun j => fee (common n A i j)) = w.C.length * fee (common n A w.p i) := by
  rw [← s_const]
  apply s_congr
  intro j hj
  rw [common_symm n A i j, same_common w.reg w.hp (w.hc j hj).1 (w.hc j hj).2 i]

theorem Z_min : w.Z.length*w.m ≤ s w.Z (rowCost n A) := by
  rw [← s_const]
  exact s_le fun i hi => w.least i (w.hz i hi).1

theorem Y_min : w.Y.length*w.m ≤ s w.Y (rowCost n A) := by
  rw [← s_const]
  exact s_le fun i hi => w.least i (w.hy i hi).1

theorem D_eq (u : Nat) (hu : u ∈ w.Z) :
    w.D u + 36 = w.Z.length * 6 + w.d u := by
  have h := w.splitSum (common n A u)
  have e : s w.C (common n A u) = w.C.length*0 := by
    rw [← s_const]
    apply s_congr
    intro i hi
    rw [common_symm n A u i, same_common w.reg w.hp (w.hc i hi).1 (w.hc i hi).2,
      (w.hz u hu).2]
  rw [common_total w.reg (w.hz u hu).1, e] at h
  have hd : w.D u + s w.Z (common n A u) = w.Z.length*6 := by
    unfold D
    rw [← s_add, ← s_const]
    exact s_congr fun v _ => Nat.sub_add_cancel (common_le w.reg (w.hz u hu).1 v)
  unfold d
  omega

theorem reverse : s w.Z w.d = w.X := by
  unfold d X x
  rw [s_swap]
  exact s_congr fun i _ => s_congr fun u _ => common_symm n A u i

theorem reversed_cost : s w.Z (rowCost n A) = w.U + s w.Y w.mixed := by
  have h : ∀ u ∈ w.Z, rowCost n A u =
      s w.Y (fun i => fee (common n A u i)) + s w.Z (fun v => fee (common n A u v)) := by
    intro u hu
    unfold rowCost
    rw [w.splitSum, w.from_C, (w.hz u hu).2]
    simp [fee]
  rw [s_congr h, s_add, Nat.add_comm, s_swap w.Z w.Y]
  apply congrArg (w.U + ·)
  exact s_congr fun i _ => s_congr fun u _ => congrArg fee (common_symm n A u i)

end View
end Wanless
