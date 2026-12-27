import Wanless.Direct

/-! Consequences for the square extremum in I. M. Wanless (1999), Section 3.
The definition of a maximum quantifies over every regular competitor.
All edges incident to either half of a complete component are specified. -/
namespace Wanless
set_option autoImplicit false
variable {n : Nat} {A B : Matrix}

def Maximizes (n : Nat) (A : Matrix) : Prop :=
  Regular n 6 A ∧ ∀ B, Regular n 6 B → squares n B ≤ squares n A

theorem maximizes_iff (hn : 6 ≤ n) : Maximizes n A ↔ Equivalent n A (E n 6) := by
  constructor
  · rintro ⟨r,h⟩
    obtain ⟨bound,eq⟩ := degreeSix_direct n hn A r
    exact eq.mp (Nat.le_antisymm bound (h _ (candidate n hn).1))
  · intro h
    have r := h.regular (candidate n hn).1
    refine ⟨r,fun B s => ?_⟩
    rw [(degreeSix n hn A r).2.mpr h]
    exact (degreeSix n hn B s).1

/-- Two lists of six distinct vertices with all and only the specified neighbors. -/
def CompleteComponent (n : Nat) (A : Matrix) : Prop :=
  ∃ rows cols : Fin 6 → Fin n,
    (∀ i j, rows i = rows j → i = j) ∧
    (∀ i j, cols i = cols j → i = j) ∧
    (∀ i (y : Fin n), A (rows i).val y.val = true ↔ ∃ j, cols j = y) ∧
    (∀ j (x : Fin n), A x.val (cols j).val = true ↔ ∃ i, rows i = x)

def firstSix (p : Perm n) (hn : 6 ≤ n) (i : Fin 6) : Fin n :=
  ⟨p.inv i.val, p.backward _ (Nat.lt_of_lt_of_le i.isLt hn)⟩

theorem firstSix_image (p : Perm n) (hn : 6 ≤ n) (i : Fin 6) :
    p.toFun (firstSix p hn i).val = i.val :=
  p.right _ (Nat.lt_of_lt_of_le i.isLt hn)

theorem firstSix_inj (p : Perm n) (hn : 6 ≤ n) (i j : Fin 6)
    (e : firstSix p hn i = firstSix p hn j) : i = j := by
  apply Fin.ext
  rw [← firstSix_image p hn i, e, firstSix_image]

theorem firstSix_mem (p : Perm n) (hn : 6 ≤ n) (x : Fin n) :
    p.toFun x.val < 6 ↔ ∃ i, firstSix p hn i = x := by
  constructor
  · intro h
    exact ⟨⟨_,h⟩, Fin.ext (p.left _ x.isLt)⟩
  · rintro ⟨i,rfl⟩
    rw [firstSix_image]
    exact i.isLt

/-- Degree six of the complete-component assertion, including n = 12. -/
theorem conjectureOneSix (hn : 12 ≤ n) (h : Maximizes n A) : CompleteComponent n A := by
  have lo : 6 ≤ n := by omega
  obtain ⟨p,q,e⟩ := (maximizes_iff lo).mp h
  have splitE : E n 6 = prepend (E (n-6) 6) := by
    obtain ⟨m,hm,rfl⟩ : ∃ m, 6 ≤ m ∧ n = 6+m := ⟨n-6,by omega,by omega⟩
    rw [low_offset, candidate_step m hm]
  rw [splitE] at e
  refine ⟨firstSix p lo,firstSix q lo,firstSix_inj p lo,firstSix_inj q lo,?_,?_⟩
  · intro i y
    rw [e _ (firstSix p lo i).isLt _ y.isLt, firstSix_image, ← firstSix_mem]
    simp [prepend,diag,i.isLt]
  · intro j x
    rw [e _ x.isLt _ (firstSix q lo j).isLt, firstSix_image, ← firstSix_mem]
    simp [prepend,diag,j.isLt]

/-- The six final blocks, written directly without a call to E.
For residue four the smaller complement has three 2-by-2 blocks.
For residue five it has six 1-by-1 blocks. -/
def lastBlock (r : Nat) : Matrix :=
  match r with
  | 0 => fun _ _ => true
  | 1 => fun i j => decide (i ≠ j)
  | 2 => fun i j => decide (i/2 ≠ j/2)
  | 3 => fun i j => decide (i/3 ≠ j/3)
  | 4 => fun i j => !(diag 4 (fun a b => decide (a/2 ≠ b/2)) i j)
  | _ => fun i j => !(diag 5 (fun a b => decide (a ≠ b)) i j)

def euclidean : Nat → Nat → Matrix
  | 0, r => lastBlock r
  | b+1, r => prepend (euclidean b r)

set_option maxRecDepth 8000 in
set_option maxHeartbeats 8000000 in
theorem tail_entries : ∀ r ∈ List.range 6, ∀ i ∈ List.range (6+r), ∀ j ∈ List.range (6+r),
    runE 18 (6+r) 6 i j = lastBlock r i j := by decide +kernel

theorem euclidean_eq (b r : Nat) (hr : r < 6) :
    Equivalent (6*(b+1)+r) (E (6*(b+1)+r) 6) (euclidean b r) := by
  induction b with
  | zero =>
    rw [Nat.mul_one, euclidean, ← runE_correct (t := 18) (by omega)]
    exact ⟨Perm.id _,Perm.id _,fun i hi j hj =>
      tail_entries r (List.mem_range.mpr hr) i (List.mem_range.mpr hi)
        j (List.mem_range.mpr hj)⟩
  | succ b ih =>
    rw [show 6*(b+1+1)+r = 6+(6*(b+1)+r) by omega,
        candidate_step _ (by omega),euclidean]
    exact ih.extend 6

/-- Classification with b complete blocks followed by the explicit final block.
Here q = b+1, including q = 1 and the divisible case. -/
theorem structureSix (b r : Nat) (hr : r < 6) (A : Matrix) :
    Maximizes (6*(b+1)+r) A ↔ Equivalent (6*(b+1)+r) A (euclidean b r) := by
  rw [maximizes_iff (by omega)]
  exact ⟨fun h => h.trans (euclidean_eq b r hr),fun h => h.trans (euclidean_eq b r hr).symm⟩

end Wanless
