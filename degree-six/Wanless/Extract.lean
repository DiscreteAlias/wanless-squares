import Wanless.Align
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A : Matrix}

/-- A full class of identical rows can occupy their columns completely. We construct both bijections
and exhibit the remainder, without choosing a canonical ordering for it. -/
theorem isolate {p d : Nat} (hd : 0 < d) (r : Regular n d A) (hp : p < n)
    (hm : d ≤ total n (fun i => if common n A p i = d then 1 else 0)) :
    ∃ B, Equivalent n A (diag d B) := by
  let f := fun i => if common n A p i = d then 1 else 0
  change d ≤ total n f at hm
  have le : ∀ i, i < n → d * f i ≤ common n A p i := by
    intro i _
    unfold f
    split <;> omega
  have bound := total_mono le
  rw [total_scale, common_total r hp] at bound
  have upper := Nat.le_of_mul_le_mul_left bound hd
  have eq : total n f = d := by omega
  have sat : ∀ i, i < n → d * f i = common n A p i := by
    apply tight le
    rw [total_scale, common_total r hp, eq]
  obtain ⟨a,ha⟩ := align n f (fun i => by unfold f; split <;> decide)
  obtain ⟨b,hb⟩ := align n (bit A p) (bit_bound A p)
  rw [eq] at ha
  rw [r.1 _ hp] at hb
  let B : Matrix := fun i j => A (a.inv (d+i)) (b.inv (d+j))
  refine ⟨B, a,b, fun i hi j hj => ?_⟩
  unfold diag
  have si := sat i hi
  by_cases ai : a.toFun i < d
  · rw [if_pos ai]
    have fi := (ha i hi).mp ai
    rw [fi, Nat.mul_one] at si
    rw [same_row r hp hi si.symm j hj]
    have e := hb j hj
    unfold bit at e
    by_cases t : b.toFun j < d
    · rw [decide_eq_true t]; have h := e.mp t; cases v : A p j <;> simp [v] at *
    · rw [decide_eq_false t]; have h := mt e.mpr t; cases v : A p j <;> simp [v] at *
  · rw [if_neg ai]
    split
    · rename_i bj
      have ef := (hb j hj).mp bj
      have ea := mt (ha i hi).mpr ai
      have fi : f i = 0 := by
        unfold f at ea ⊢
        split <;> simp_all
      have q := point_le hj (joint A p i)
      change joint A p i j ≤ common n A p i at q
      rw [← si, fi, Nat.mul_zero] at q
      unfold joint at q
      rw [ef, Nat.one_mul] at q
      unfold bit at q
      cases e : A i j <;> simp [e] at *
    · rename_i bj
      unfold B
      rw [Nat.add_sub_of_le (Nat.le_of_not_lt ai), Nat.add_sub_of_le (Nat.le_of_not_lt bj),
        a.left i hi, b.left j hj]


theorem extract {p : Nat} (r : Regular n 6 A) (hp : p < n)
    (hm : 6 ≤ multiplicity n A p) : HasBlock n A :=
  isolate (by decide : 0 < 6) r hp hm

theorem small_of_no_block (r : Regular n 6 A) (h : ¬ HasBlock n A) :
    SmallClasses n A := by
  intro p hp
  have hx : ¬ 6 ≤ multiplicity n A p := fun b => h (extract r hp b)
  omega

theorem no_block_14 (r : Regular 14 6 A) (b : ¬ HasBlock 14 A) :
    squares 14 A ≤ 427 := order14 r (small_of_no_block r b)

theorem no_block_15 (r : Regular 15 6 A) (b : ¬ HasBlock 15 A) :
    squares 15 A ≤ 438 := order15 r (small_of_no_block r b)

theorem no_block_16 (r : Regular 16 6 A) (b : ¬ HasBlock 16 A) :
    squares 16 A ≤ 454 := order16 r (small_of_no_block r b)

end Wanless
