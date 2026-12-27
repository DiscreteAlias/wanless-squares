import Wanless.Corner
namespace Wanless
set_option autoImplicit false
variable {n i : Nat} {A : Matrix}

theorem even_price (r : Regular n 6 A) (hi : i < n) :
    rowCost n A i % 2 = 0 := by
  have h := total_congr (n := n) (fun j _ => pair_fee r hi j)
  rw [total_add, total_scale, total_scale, common_total r hi] at h
  unfold rowCost
  omega

namespace View

theorem in_table (w : View n A) (hm : w.m ≤ 36) :
    w.a ∈ candidates ∧ groupSize w.a = w.C.length := by
  rw [w.price] at hm
  exact eligible w.sorted w.size w.slots hm

theorem at14 (w : View 14 A) : 392 ≤ cost 14 A := by
  have lower := w.minimum
  have e : w.m % 2 = 0 := even_price w.reg w.hp
  by_cases b : 14*w.m ≤ 384
  · obtain ⟨hc,hg⟩ := w.in_table (by omega)
    obtain ⟨hl,t,_⟩ := table w.a hc
    rw [hg, ← w.price] at t
    exact Nat.le_trans (by decide : 392 ≤ 472) (Nat.le_trans (t b) (w.local_bound hl))
  · omega

theorem at15 (w : View 15 A) : 498 ≤ cost 15 A := by
  have lower := w.minimum
  have e : w.m % 2 = 0 := even_price w.reg w.hp
  by_cases b : 15*w.m ≤ 486
  · obtain ⟨hc,hg⟩ := w.in_table (by omega)
    obtain ⟨hl,_,t,_⟩ := table w.a hc
    rw [hg, ← w.price] at t
    exact Nat.le_trans (t b) (w.local_bound hl)
  · omega

theorem at16 (w : View 16 A) : 584 ≤ cost 16 A := by
  have lower := w.minimum
  by_cases b : w.m ≤ 36
  · obtain ⟨hc,hg⟩ := w.in_table b
    obtain ⟨hl,_,_,t⟩ := table w.a hc
    rw [hg] at t
    rcases t with h|h
    · exact Nat.le_trans h (w.local_bound hl)
    · exact Nat.le_trans (by decide : 584 ≤ 696) (w.corner_bound h)
  · omega
end View

theorem order14 (r : Regular 14 6 A) (b : SmallClasses 14 A) : squares 14 A ≤ 427 := by
  obtain ⟨w⟩ := select_view (by decide) r b
  have := w.at14
  have h := cost_identity r
  omega

theorem order15 (r : Regular 15 6 A) (b : SmallClasses 15 A) : squares 15 A ≤ 438 := by
  obtain ⟨w⟩ := select_view (by decide) r b
  have := w.at15
  have h := cost_identity r
  omega

theorem order16 (r : Regular 16 6 A) (b : SmallClasses 16 A) : squares 16 A ≤ 454 := by
  obtain ⟨w⟩ := select_view (by decide) r b
  have := w.at16
  have h := cost_identity r
  omega

theorem three_orders (r : Regular n 6 A) (b : SmallClasses n A)
    (hn : n = 14 ∨ n = 15 ∨ n = 16) : H (n%6) < cost n A := by
  rcases hn with rfl|rfl|rfl
  · obtain ⟨w⟩ := select_view (by decide) r b
    exact Nat.lt_of_lt_of_le (by decide : H (14%6) < 392) w.at14
  · obtain ⟨w⟩ := select_view (by decide) r b
    exact Nat.lt_of_lt_of_le (by decide : H (15%6) < 498) w.at15
  · obtain ⟨w⟩ := select_view (by decide) r b
    exact Nat.lt_of_lt_of_le (by decide : H (16%6) < 584) w.at16

end Wanless
