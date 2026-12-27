import Wanless.View
namespace Wanless
set_option autoImplicit false

theorem least_index (n : Nat) (hn : 0 < n) (u : Nat → Nat) :
    ∃ p, p < n ∧ ∀ i, i < n → u p ≤ u i := by
  induction n with
  | zero => omega
  | succ n ih =>
    by_cases h : n = 0
    · refine ⟨0, by omega, fun i hi => ?_⟩
      rw [show i = 0 by omega]; exact Nat.le_refl _
    obtain ⟨p,hp,m⟩ := ih (by omega)
    by_cases e : u p ≤ u n
    · refine ⟨p, by omega, fun i hi => ?_⟩
      by_cases b : i = n
      · exact b ▸ e
      · exact m i (by omega)
    · refine ⟨n, by omega, fun i hi => ?_⟩
      by_cases b : i = n
      · rw [b]; exact Nat.le_refl _
      · have := m i (by omega); omega

theorem put {cap i : Nat} {l : List Nat} (f : Nat → Nat)
    (h : Sorted cap (l.map f)) (hi : 1 ≤ f i ∧ f i ≤ cap) :
    ∃ r : List Nat, Sorted cap (r.map f) ∧
      (∀ j ∈ r, j = i ∨ j ∈ l) ∧ (∀ u, s r u = u i + s l u) := by
  induction l generalizing cap with
  | nil => exact ⟨[i], ⟨hi.1,hi.2,True.intro⟩, by simp, fun u => sc i [] u⟩
  | cons a l ih =>
    simp only [List.map_cons, Sorted] at h
    by_cases e : f a ≤ f i
    · exact ⟨i::a::l, ⟨hi.1,hi.2,h.1,e,h.2.2⟩, fun _ hj => List.mem_cons.mp hj, fun _ => sc _ _ _⟩
    · obtain ⟨r,hr,mem,add⟩ := ih h.2.2 ⟨hi.1, by omega⟩
      refine ⟨a::r, ⟨h.1,h.2.1,hr⟩, ?_, ?_⟩
      · intro j hj
        rcases List.mem_cons.mp hj with rfl|ht
        · simp
        rcases mem _ ht with rfl|h'
        · simp
        · simp [h']
      · intro u
        rw [sc, add, sc]
        omega

theorem separate (n : Nat) (f : Nat → Nat) (hf : ∀ i, i < n → f i ≤ 6) :
    ∃ C Y Z : List Nat,
      (∀ u, total n u = s C u + s Y u + s Z u) ∧
      (∀ i ∈ C, i < n ∧ f i = 6) ∧
      (∀ i ∈ Y, i < n ∧ 1 ≤ f i ∧ f i ≤ 5) ∧
      (∀ i ∈ Z, i < n ∧ f i = 0) ∧ Sorted 5 (Y.map f) := by
  induction n with
  | zero => exact ⟨[],[],[], fun _ => rfl, by simp, by simp, by simp, True.intro⟩
  | succ n ih =>
    obtain ⟨C,Y,Z,splitS,c,y,z,h⟩ := ih fun j hj => hf j (by omega)
    have hc : ∀ j ∈ C, j < n+1 ∧ f j = 6 := fun j hj =>
      ⟨Nat.lt_succ_of_lt (c _ hj).1, (c _ hj).2⟩
    have hy : ∀ j ∈ Y, j < n+1 ∧ 1 ≤ f j ∧ f j ≤ 5 := fun j hj =>
      ⟨Nat.lt_succ_of_lt (y _ hj).1, (y _ hj).2⟩
    have hz : ∀ j ∈ Z, j < n+1 ∧ f j = 0 := fun j hj =>
      ⟨Nat.lt_succ_of_lt (z _ hj).1, (z _ hj).2⟩
    have top := hf n (by omega)
    by_cases b : f n = 6
    · refine ⟨n::C,Y,Z,?_,?_,hy,hz,h⟩
      · intro u; rw [total_succ, splitS, sc]; omega
      · intro j hj
        rcases List.mem_cons.mp hj with rfl|hj'
        · exact ⟨by omega,b⟩
        · exact hc _ hj'
    by_cases a : f n = 0
    · refine ⟨C,Y,n::Z,?_,hc,hy,?_,h⟩
      · intro u; rw [total_succ, splitS, sc]; omega
      · intro j hj
        rcases List.mem_cons.mp hj with rfl|hj'
        · exact ⟨by omega,a⟩
        · exact hz _ hj'
    obtain ⟨Y',hs,mem,add⟩ := put (i := n) f h ⟨by omega,by omega⟩
    refine ⟨C,Y',Z,?_,hc,?_,hz,hs⟩
    · intro u; rw [total_succ, splitS, add]; omega
    · intro j hj
      rcases mem _ hj with rfl|hj'
      · exact ⟨by omega,by omega,by omega⟩
      · exact hy _ hj'

theorem select_view {n : Nat} {A : Matrix} (hn : 0 < n)
    (r : Regular n 6 A) (b : SmallClasses n A) : Nonempty (View n A) := by
  obtain ⟨p,hp,least⟩ := least_index n hn (rowCost n A)
  obtain ⟨C,Y,Z,h,c,y,z,sorted⟩ := separate n (common n A p) (fun j _ => common_le r hp j)
  let f := fun j => if common n A p j = 6 then 1 else 0
  have ec : s C f = C.length*1 := by
    rw [← s_const]; exact s_congr fun i hi => if_pos (c _ hi).2
  have ey : s Y f = Y.length*0 := by
    rw [← s_const]; apply s_congr; intro i hi; have := (y i hi).2.2; exact if_neg (by omega)
  have ez : s Z f = Z.length*0 := by
    rw [← s_const]; apply s_congr; intro i hi; have := (z i hi).2; exact if_neg (by omega)
  have lo := s_single p (List.mem_range.mpr hp) f
  have e : f p = 1 := if_pos (common_self r hp)
  rw [e, s_range, h, ec, ey, ez] at lo
  have top : total n f ≤ 5 := b p hp
  rw [h, ec] at top
  exact ⟨⟨r,p,hp,least,C,Y,Z,h,c,y,z,sorted,by omega⟩⟩

end Wanless
