import Wanless.Statement
import Wanless.Finite

/- Connect the two formulations through their definitions only. -/
namespace FiniteSix
set_option autoImplicit false
open Wanless
variable {n : Nat}

def digit (b : Bool) : Fin 2 := if b then 1 else 0
def restrict (n : Nat) (A : Matrix) : Grid n := fun i j => digit (A i.val j.val)
def extend (A : Grid n) : Matrix := fun i j =>
  if hi : i < n then if hj : j < n then A ⟨i,hi⟩ ⟨j,hj⟩ == 1 else false else false

theorem extend_ok (A : Grid n) : restrict n (extend A) = A := by
  funext i j
  have d : ∀ x : Fin 2, digit (x == 1) = x := by decide
  simp [restrict, extend, i.isLt, j.isLt, d]

theorem candidate_ok (m k : Nat) (hk : k ≤ m) (i j : Fin m) :
    digit (E m k i.val j.val) = C m k hk i j := by
  rw [C.eq_1, E.eq_1]
  by_cases z : k = 0
  · rw [dif_pos z, if_pos (Or.inl z)]
    rfl
  rw [dif_neg z, if_neg (by omega)]
  by_cases d : m < k + k
  · rw [dif_pos d, if_neg (by omega)]
    rw [← candidate_ok m (m-k) (by omega) i j]
    exact (by decide : ∀ b, digit (!b) = 1 - digit b) _
  rw [dif_neg d, if_pos (by omega)]
  by_cases a : k ≤ i.val <;> by_cases b : k ≤ j.val
  · rw [dif_pos a, dif_pos b, if_neg (by omega), if_neg (by omega)]
    exact candidate_ok (m-k) k (by omega) ⟨i.val-k, by omega⟩ ⟨j.val-k, by omega⟩
  · rw [dif_pos a, dif_neg b, if_neg (by omega), if_pos (by omega)]
    rfl
  · rw [dif_neg a, if_pos b, if_pos (by omega), decide_eq_false (by omega)]
    rfl
  · rw [dif_neg a, if_neg b, if_pos (by omega), decide_eq_true (by omega)]
    rfl
termination_by m + k
decreasing_by all_goals omega

theorem C_eq (m k : Nat) (hk : k ≤ m) : restrict m (E m k) = C m k hk :=
  funext fun i => funext fun j => candidate_ok m k hk i j

private theorem sum_append_nat (x y : List Nat) : (x ++ y).sum = x.sum + y.sum := by
  induction x with
  | nil => simp
  | cons a x ih => simp [ih, Nat.add_assoc]

private theorem prefix_step (n : Nat) (f : Nat → Nat) :
    total (n+1) f = total n f + f n := rfl

private theorem sum_finRange (n : Nat) (f : Fin n → Nat) (g : Nat → Nat)
    (h : ∀ i, f i = g i.val) : ((List.finRange n).map f).sum = total n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [List.finRange_succ_last, List.map_append, List.map_map, sum_append_nat,
        ih (f ∘ Fin.castSucc) (fun i => h i.castSucc), prefix_step]
    change total n g + (f (Fin.last n) + 0) = total n g + g n
    rw [Nat.add_zero, h]; rfl

private theorem prefix_ext {f g : Nat → Nat} (h : ∀ i, i < n → f i = g i) :
    total n f = total n g := by
  let z := fun i : Fin n => f i.val
  exact (sum_finRange _ z f (fun _ => rfl)).symm.trans
    (sum_finRange _ z g (fun i => h i.val i.isLt))

private theorem count_as_sum {α : Type} (l : List α) (p : α → Bool) :
    (l.filter p).length = (l.map (fun x => (p x).toNat)).sum := by
  induction l with
  | nil => rfl
  | cons a l ih => cases e : p a <;> simp [e, ih, Nat.add_comm]

private theorem count_row (n : Nat) (r : Nat → Bool) :
    ((List.finRange n).filter fun i => digit (r i.val) == 1).length =
      total n (fun i => (r i).toNat) := by
  rw [count_as_sum]
  apply sum_finRange
  intro i
  cases r i.val <;> rfl

theorem good_iff (n : Nat) (A : Matrix) : good (restrict n A) ↔ Regular n 6 A := by
  have row (i : Fin n) := count_row n (A i.val)
  have col (j : Fin n) := count_row n (fun i => A i j.val)
  constructor
  · intro h
    exact ⟨fun i hi => (row ⟨i,hi⟩).symm.trans (h.1 ⟨i,hi⟩),
           fun j hj => (col ⟨j,hj⟩).symm.trans (h.2 ⟨j,hj⟩)⟩
  · intro h
    exact ⟨fun i => (row i).trans (h.1 i.val i.isLt),
           fun j => (col j).trans (h.2 j.val j.isLt)⟩

private theorem sum_cart {α : Type} (l : List α) (f : α × α → Nat) :
    ((cart l).map f).sum =
      (l.map fun i => (l.map fun j => f (i,j)).sum).sum := by
  have gen (t : List α) :
      ((t.flatMap fun i => l.map fun j => (i,j)).map f).sum =
        (t.map fun i => (l.map fun j => f (i,j)).sum).sum := by
    induction t with
    | nil => rfl
    | cons a t ih =>
      rw [List.flatMap_cons, List.map_append, List.map_map, sum_append_nat, ih]
      rfl
  exact gen l

private theorem switch_order {α : Type} (l t : List α) (f : α → α → Nat) :
    (l.map fun i => (t.map fun j => f i j).sum).sum =
    (t.map fun j => (l.map fun i => f i j).sum).sum := by
  induction l with
  | nil =>
    simp only [List.map_nil, List.sum_nil]
    induction t with
    | nil => rfl
    | cons a t ih => rw [List.map_cons, List.sum_cons, Nat.zero_add]; exact ih
  | cons x l ih =>
    rw [List.map_cons, List.sum_cons, ih]
    clear ih
    induction t with
    | nil => rfl
    | cons a t it =>
      simp only [List.map_cons, List.sum_cons] at it ⊢
      omega

private theorem sum_filter {α : Type} (l : List α) (f : α → Nat) (p : α → Bool) :
    ((l.filter p).map f).sum = (l.map fun x => if p x then f x else 0).sum := by
  induction l with
  | nil => rfl
  | cons a l ih => cases e : p a <;> simp [e, ih]

private theorem truncate (n j : Nat) (f : Nat → Nat) (hj : j ≤ n) :
    total n (fun i => if i < j then f i else 0) = total j f := by
  induction n with
  | zero =>
    have hj0 : j = 0 := by omega
    subst j; rfl
  | succ n ih =>
    by_cases h : j = n+1
    · subst j
      apply prefix_ext
      intro i hi
      rw [if_pos hi]
    · rw [prefix_step, ih (by omega), if_neg (by omega), Nat.add_zero]

private theorem sum_increasing (n : Nat) (f : Fin n × Fin n → Nat) (g : Nat → Nat → Nat)
    (h : ∀ i j, f (i,j) = g i.val j.val) :
    ((increasing n).map f).sum = pairs n g := by
  unfold increasing
  rw [sum_filter, sum_cart, switch_order]
  let w := fun i j : Nat => if i < j then g i j else 0
  calc
    _ = total n (fun j => total n fun i => w i j) := by
      apply sum_finRange
      intro j
      apply sum_finRange
      intro i
      simp [h, w, Fin.lt_def]
    _ = pairs n g := prefix_ext fun j hj => truncate n j (fun i => g i j) (Nat.le_of_lt hj)

/-- Holds for every Boolean matrix, independently of any degree conditions. -/
theorem count_ok (n : Nat) (A : Matrix) : N (restrict n A) = squares n A := by
  unfold N rectangles squares
  rw [count_as_sum, sum_cart]
  apply sum_increasing
  intro i j
  apply sum_increasing
  intro k l
  change (decide (digit (A i.val k.val) = 1 ∧ digit (A i.val l.val) = 1 ∧
           digit (A j.val k.val) = 1 ∧ digit (A j.val l.val) = 1)).toNat =
    ((A i.val k.val).toNat * (A j.val k.val).toNat) *
    ((A i.val l.val).toNat * (A j.val l.val).toNat)
  exact (by decide : ∀ a b c d : Bool, (decide (digit a = 1 ∧ digit b = 1 ∧
         digit c = 1 ∧ digit d = 1)).toNat = (a.toNat * c.toNat) * (b.toNat * d.toNat)) _ _ _ _

def finiteMap (p : Perm n) : Fin n → Fin n :=
  fun i => ⟨p.toFun i.val, p.forward _ i.isLt⟩

theorem finiteMap_bijective (p : Perm n) : bijective (finiteMap p) := by
  constructor
  · intro i j h
    have e : p.toFun i.val = p.toFun j.val := congrArg Fin.val h
    apply Fin.ext
    rw [← p.left _ i.isLt, e, p.left _ j.isLt]
  · intro j
    exact ⟨⟨p.inv j.val, p.backward _ j.isLt⟩, Fin.ext (p.right _ j.isLt)⟩

private def pad (f : Fin n → Fin n) (i : Nat) : Nat :=
  if hi : i < n then (f ⟨i,hi⟩).val else i

private theorem pad_at (f : Fin n → Fin n) (i : Nat) (hi : i < n) :
    pad f i = (f ⟨i,hi⟩).val := dif_pos hi

/-- Choose the unique preimage for each point, then fix all indices outside [0,n). -/
theorem lift_exists (f : Fin n → Fin n) (h : bijective f) :
    ∃ p : Perm n, finiteMap p = f := by
  let g := fun i => Classical.choose (h.2 i)
  have ri : ∀ i, f (g i) = i := fun i => Classical.choose_spec (h.2 i)
  have le : ∀ i, g (f i) = i := fun i => h.1 _ _ (ri (f i))
  have fwd : ∀ i, i < n → pad f i < n := by
    intro i hi
    rw [pad_at _ i hi]
    exact Fin.isLt _
  have bwd : ∀ i, i < n → pad g i < n := by
    intro i hi
    rw [pad_at _ i hi]
    exact Fin.isLt _
  have lef : ∀ i, i < n → pad g (pad f i) = i := by
    intro i hi
    rw [pad_at f _ hi, pad_at g _ (Fin.isLt _)]
    exact congrArg Fin.val (le ⟨i,hi⟩)
  have rig : ∀ i, i < n → pad f (pad g i) = i := by
    intro i hi
    rw [pad_at g _ hi, pad_at f _ (Fin.isLt _)]
    exact congrArg Fin.val (ri ⟨i,hi⟩)
  refine ⟨⟨pad f, pad g, fwd, bwd, lef, rig⟩, ?_⟩
  exact funext fun i => Fin.ext (pad_at f i.val i.isLt)

theorem orbit_iff (n : Nat) (A B : Matrix) :
    orbit (restrict n A) (restrict n B) ↔ Equivalent n A B := by
  constructor
  · rintro ⟨p,q,hp,hq,e⟩
    obtain ⟨p',rfl⟩ := lift_exists p hp
    obtain ⟨q',rfl⟩ := lift_exists q hq
    have inj : ∀ a b : Bool, digit a = digit b → a = b := by decide
    exact ⟨p',q',fun i hi j hj => inj _ _ (e ⟨i,hi⟩ ⟨j,hj⟩)⟩
  · rintro ⟨p,q,e⟩
    exact ⟨finiteMap p, finiteMap q, finiteMap_bijective p, finiteMap_bijective q,
      fun i j => congrArg digit (e _ i.isLt _ j.isLt)⟩

/-- The translation in both directions needs only the definitions of the source statement. -/
theorem semantic_equivalence : Claim ↔ DegreeSix := by
  constructor
  · intro H n hn A r
    have h := H n hn (restrict n A) ((good_iff n A).mpr r)
    rw [← C_eq n 6 hn, count_ok, count_ok, orbit_iff] at h
    exact h
  · intro H n hn A g
    have gr : good (restrict n (extend A)) := by rw [extend_ok]; exact g
    have h := H n hn (extend A) ((good_iff n _).mp gr)
    rw [← count_ok, ← count_ok n (E n 6), ← orbit_iff, extend_ok, C_eq n 6 hn] at h
    exact h

end FiniteSix
