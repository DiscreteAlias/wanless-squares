import Wanless.Consequences

/-! Count undirected four-cycles by their vertex sets. In a bipartite graph
a spanning cycle on four chosen vertices uses all four possible cross edges. -/
namespace FiniteSix
set_option autoImplicit false
variable {n : Nat} {A B : Grid n}

abbrev Rectangle (n : Nat) := (Fin n × Fin n) × (Fin n × Fin n)

def support (p : Rectangle n) : Vertex n → Prop
  | .inl i => i = p.1.1 ∨ i = p.1.2
  | .inr j => j = p.2.1 ∨ j = p.2.2

/-- A simple cycle on a specified set of vertices. Adjacent vertices are
automatically distinct, so it suffices to distinguish opposite vertices. -/
def cycleSet (A : Grid n) (S : Vertex n → Prop) : Prop :=
  ∃ a b c d, adjacent A a b ∧ adjacent A b c ∧ adjacent A c d ∧ adjacent A d a ∧
    a ≠ c ∧ b ≠ d ∧ ∀ x, S x ↔ x = a ∨ x = b ∨ x = c ∨ x = d

private theorem sort_rectangle (r s c d : Fin n) (hrs : r ≠ s) (hcd : c ≠ d)
    (x : A r c = 1) (y : A r d = 1) (z : A s c = 1) (w : A s d = 1) :
    ∃ p ∈ rectangles A,
      (∀ i, support p (.inl i) ↔ i = r ∨ i = s) ∧
      (∀ j, support p (.inr j) ↔ j = c ∨ j = d) := by
  rcases (show r < s ∨ s < r by omega) with u|u <;>
    rcases (show c < d ∨ d < c by omega) with v|v
  · exact ⟨((r,s),(c,d)),(rectangles_mem ..).mpr ⟨⟨u,v⟩,x,y,z,w⟩,
      fun _ => Iff.rfl,fun _ => Iff.rfl⟩
  · exact ⟨((r,s),(d,c)),(rectangles_mem ..).mpr ⟨⟨u,v⟩,y,x,w,z⟩,
      fun _ => Iff.rfl,fun _ => or_comm⟩
  · exact ⟨((s,r),(c,d)),(rectangles_mem ..).mpr ⟨⟨u,v⟩,z,w,x,y⟩,
      fun _ => or_comm,fun _ => Iff.rfl⟩
  · exact ⟨((s,r),(d,c)),(rectangles_mem ..).mpr ⟨⟨u,v⟩,w,z,y,x⟩,
      fun _ => or_comm,fun _ => or_comm⟩

theorem cycleSet_iff (S : Vertex n → Prop) :
    cycleSet A S ↔ ∃ p ∈ rectangles A, ∀ x, S x ↔ support p x := by
  constructor
  · rintro ⟨a,b,c,d,x,y,z,w,u,v,h⟩
    cases a <;> cases b <;> cases c <;> cases d <;>
      simp only [adjacent,ne_eq,Sum.inl.injEq,Sum.inr.injEq] at x y z w u v <;>
      try contradiction
    · obtain ⟨p,hp,l,r⟩ := sort_rectangle _ _ _ _ u v x w y z
      exact ⟨p,hp,fun t => by cases t <;> simp [h,l,r]⟩
    · obtain ⟨p,hp,l,r⟩ := sort_rectangle _ _ _ _ v u x y w z
      exact ⟨p,hp,fun t => by cases t <;> simp [h,l,r]⟩
  · rintro ⟨⟨⟨r,s⟩,⟨c,d⟩⟩,hp,h⟩
    obtain ⟨⟨u,v⟩,x,y,z,w⟩ := (rectangles_mem ..).mp hp
    exact ⟨.inl r,.inr c,.inl s,.inr d,x,z,w,y,
      by simp; omega,by simp; omega,fun t => by cases t <;> simp [h,support]⟩

theorem support_unique {p q : Rectangle n} (hp : p ∈ rectangles A)
    (hq : q ∈ rectangles A) (e : ∀ x, support p x ↔ support q x) : p = q := by
  obtain ⟨⟨r,s⟩,⟨c,d⟩⟩ := p
  obtain ⟨⟨r',s'⟩,⟨c',d'⟩⟩ := q
  obtain ⟨⟨u,v⟩,_⟩ := (rectangles_mem ..).mp hp
  obtain ⟨⟨u',v'⟩,_⟩ := (rectangles_mem ..).mp hq
  have a := (e (.inl r)).mp (Or.inl rfl)
  have b := (e (.inl s)).mp (Or.inr rfl)
  have f := (e (.inr c)).mp (Or.inl rfl)
  have g := (e (.inr d)).mp (Or.inr rfl)
  simp only [support] at a b f g
  simp only [Prod.mk.injEq]; omega

private theorem compare_lists {α : Type} [DecidableEq α] (X Y : List α)
    (R : α → α → Prop) (nd : X.Nodup)
    (full : ∀ a ∈ X, ∃ b ∈ Y, R a b)
    (one : ∀ a ∈ X, ∀ c ∈ X, ∀ b, R a b → R c b → a = c) : X.length ≤ Y.length := by
  induction X generalizing Y with
  | nil => simp
  | cons a L ih =>
    obtain ⟨ha,hd⟩ := List.nodup_cons.mp nd
    obtain ⟨b,hb,h⟩ := full a (by simp)
    have sub : ∀ c ∈ L, ∃ d ∈ Y.erase b, R c d := by
      intro c hc
      obtain ⟨d,hd',k⟩ := full c (by simp [hc])
      have ne : d ≠ b := by
        rintro rfl
        exact ha ((one c (by simp [hc]) a (by simp) d k h) ▸ hc)
      exact ⟨d,(List.mem_erase_of_ne ne).mpr hd',k⟩
    have t := ih (Y.erase b) hd sub (fun x hx y hy =>
      one x (by simp [hx]) y (by simp [hy]))
    have pos := List.length_pos_of_mem hb
    rw [List.length_erase_of_mem hb] at t
    simp only [List.length_cons]
    omega

theorem iso_le (h : graphIso A B) : N A ≤ N B := by
  obtain ⟨f,inj,_,adj⟩ := h
  apply compare_lists (rectangles A) (rectangles B)
    (fun p q => ∀ x, support p x ↔ support q (f x)) (rectangles_nodup _)
  · intro p hp
    obtain ⟨a,b,c,d,w,x,y,z,u,v,e⟩ : cycleSet A (support p) :=
      (cycleSet_iff _).mpr ⟨p,hp,fun _ => Iff.rfl⟩
    let T := fun t => t = f a ∨ t = f b ∨ t = f c ∨ t = f d
    have im : cycleSet B T :=
      ⟨f a,f b,f c,f d,(adj ..).mp w,(adj ..).mp x,(adj ..).mp y,(adj ..).mp z,
       fun g => u (inj _ _ g),fun g => v (inj _ _ g),fun _ => Iff.rfl⟩
    obtain ⟨q,hq,t⟩ := (cycleSet_iff _).mp im
    refine ⟨q,hq,fun i => ?_⟩
    have iff (j) : f i = f j ↔ i = j := ⟨inj _ _,congrArg f⟩
    rw [e i, ← t]
    simp only [T,iff]
  · intro p hp q hq r s t
    exact support_unique hp hq fun x => (s x).trans (t x).symm

theorem iso_symm (h : graphIso A B) : graphIso B A := by
  obtain ⟨f,inj,surj,adj⟩ := h
  let g := fun x => Classical.choose (surj x)
  have ri : ∀ x, f (g x) = x := fun x => Classical.choose_spec (surj x)
  refine ⟨g,fun x y e => ?_,fun x => ⟨f x,inj _ _ (ri (f x))⟩,fun x y => ?_⟩
  · rw [← ri x,e,ri]
  · rw [adj,ri,ri]

theorem iso_count (h : graphIso A B) : N A = N B :=
  Nat.le_antisymm (iso_le h) (iso_le (iso_symm h))

/-- Equivalence with the graph-isomorphism convention on regular inputs. -/
theorem best_iff_graphIso (h : 6 ≤ n) (A : Grid n) (g : good A) :
    best A ↔ graphIso A (C n 6 h) := by
  refine ⟨graph_of_best h A,fun iso => ⟨g,fun B r => ?_⟩⟩
  rw [iso_count iso]
  exact (checked n h B r).1

end FiniteSix
