import HoneyIslands

/-! Sum over a finite family of islands. -/
namespace HoneyArea
open Finset
open scoped Classical

variable {U : Site → Prop} {n r : ℕ} {H : Finset (Finset Site)}

/-- Completed islands beyond the chosen radius draw on a common allowance. -/
theorem total_cost (v : valley U n) {b : ℕ} (big : n ≤ b)
    (h : ∀ D ∈ H, island U D ∧ n < height D ∧ height D ≤ b) :
    ∑ D ∈ H, cost D ≤ 2*((b:ℤ)-n) := by
  have sub : H ⊆ closed U b \ closed U n := by
    intro D i
    obtain ⟨a,j,k⟩ := h D i
    exact mem_sdiff.mpr ⟨is_closed.mpr ⟨a,k⟩,fun m => j.not_ge (is_closed.mp m).2⟩
  have order : closed U n ⊆ closed U b := by
    intro D i
    obtain ⟨a,j⟩ := is_closed.mp i
    exact is_closed.mpr ⟨a,j.trans big⟩
  have t : ∑ D ∈ H, cost D ≤ ∑ D ∈ closed U b \ closed U n, cost D :=
    sum_le_sum_of_subset_of_nonneg sub (fun D _ _ => (whole 0 D).1)
  have eq := sum_sdiff order (f := cost)
  have limit := v.2 b big
  unfold spent at limit
  omega

/-- Just the farthest component pays the radial excess. All the other
    components can use the whole of their individual budgets. -/
theorem total_price (v : valley U n) (nr : n ≤ r)
    (h : ∀ D ∈ H, island U D ∧ n < height D) :
    ∑ D ∈ H, price r D ≤ 2*((r:ℤ)-n)+1 := by
  rcases H.eq_empty_or_nonempty with empty|ne
  · rw [empty,sum_empty]
    omega
  obtain ⟨F,j,top⟩ := H.exists_max_image height ne
  have lim := total_cost v (h F j).2.le (H:=H)
    (fun D i => ⟨(h D i).1,(h D i).2,top D i⟩)
  rw [← add_sum_erase H cost j] at lim
  rw [← add_sum_erase H (price r) j]
  have k := sum_le_sum (s := H.erase F) (fun D _ => (price_le D r).1)
  have l := (price_le F r).2
  omega

theorem aggregate {k a : ℤ} (w : Finset Site → ℤ)
    (h : ∀ D ∈ H, 0 ≤ w D ∧ k*mass r D ≤ (w D)^2 + k*w D)
    (lim : ∑ D ∈ H, w D ≤ a) (kp : 0 ≤ k) :
    k * (∑ D ∈ H, mass r D) ≤ a^2 + k*a := by
  have z : 0 ≤ ∑ D ∈ H, w D := sum_nonneg (fun D i => (h D i).1)
  have u := z.trans lim
  calc
    k * (∑ D ∈ H, mass r D) = ∑ D ∈ H, k*mass r D := mul_sum _ _ _
    _ ≤ ∑ D ∈ H, (a*w D + k*w D) := by
      apply sum_le_sum
      intro D i
      obtain ⟨m,b⟩ := h D i
      have t : w D ≤ a :=
        (single_le_sum (f := w) (fun X j => (h X j).1) i).trans lim
      rw [sq] at b
      exact b.trans (add_le_add_left (mul_le_mul_of_nonneg_right t m) _)
    _ ≤ a^2 + k*a := by
      rw [sum_add_distrib,← mul_sum,← mul_sum,sq]
      exact add_le_add (mul_le_mul_of_nonneg_left lim u) (mul_le_mul_of_nonneg_left lim kp)

theorem old_sum (v : valley U n) (r : ℕ) :
    6*(∑ D ∈ closed U n, mass r D) ≤ (2*(n:ℤ)+1)^2 + 6*(2*(n:ℤ)+1) :=
  aggregate cost (fun D _ => whole r D) v.1 (by decide)

theorem new_sum (v : valley U n) (nr : n ≤ r)
    (h : ∀ D ∈ H, island U D ∧ n < height D ∧ (within D r).Nonempty) :
    3*(∑ D ∈ H, mass r D) ≤ (2*((r:ℤ)-n)+1)^2 + 3*(2*((r:ℤ)-n)+1) :=
  aggregate (price r) (fun D i => near (h D i).1.2.1 (h D i).2.2)
    (total_price v nr (fun D i => ⟨(h D i).1,(h D i).2.1⟩)) (by decide)

noncomputable def part (U : Site → Prop) (p : Site) :=
  Classical.epsilon (fun D => island U D ∧ p ∈ D)

noncomputable def saved (U : Site → Prop) (A : Finset Site) : ℤ :=
  (A.filter U).card

theorem cover_islands (fin : finite_islands U) (r n : ℕ) :
    ∃ H : Finset (Finset Site),
      (∀ D ∈ H, island U D ∧ n < height D ∧ (within D r).Nonempty) ∧
      saved U (Q r) ≤ (∑ D ∈ closed U n, mass r D) + ∑ D ∈ H, mass r D := by
  let A := (Q r).filter U
  let H := (A.image (part U)).filter (fun D => n < height D)
  have good {p} (i : p ∈ A) : island U (part U p) ∧ p ∈ part U p :=
    Classical.epsilon_spec (fin p (mem_filter.mp i).2)
  let pieces (F : Finset (Finset Site)) := F.biUnion fun D => within D r
  have size (F : Finset (Finset Site)) :
      ((pieces F).card:ℤ) ≤ ∑ D ∈ F, mass r D := by
    unfold mass
    rw [← Nat.cast_sum]
    exact Int.ofNat_le.mpr card_biUnion_le
  have insidePart {p} (i : p ∈ A) : p ∈ within (part U p) r :=
    mem_filter.mpr ⟨(good i).2,mem_Q.mp (mem_filter.mp i).1⟩
  refine ⟨H,?_,?_⟩
  · intro D m
    obtain ⟨j,k⟩ := mem_filter.mp m
    obtain ⟨p,i,rfl⟩ := mem_image.mp j
    exact ⟨(good i).1,k,p,insidePart i⟩
  have sub : A ⊆ pieces (closed U n) ∪ pieces H := by
    intro p i
    apply mem_union.mpr
    rcases le_or_gt (height (part U p)) n with a|b
    · left
      exact mem_biUnion.mpr ⟨_,is_closed.mpr ⟨(good i).1,a⟩,insidePart i⟩
    right
    exact mem_biUnion.mpr ⟨_,mem_filter.mpr ⟨mem_image_of_mem (part U) i,b⟩,insidePart i⟩
  have h := (card_le_card sub).trans (card_union_le _ _)
  have i := size (closed U n)
  have j := size H
  change (A.card:ℤ) ≤ _
  omega

/-- The uniform estimate at all radii beyond a point minimizing the slack. -/
theorem bound_Q (fin : finite_islands U) (v : valley U n) (nr : n ≤ r) :
    6 * saved U (Q r) ≤ (2*(n:ℤ)+1)^2 + 6*(2*(n:ℤ)+1)
      + 2*(2*((r:ℤ)-n)+1)^2 + 6*(2*((r:ℤ)-n)+1) := by
  obtain ⟨H,h,i⟩ := cover_islands fin r n
  have a := old_sum v r
  have b := new_sum v nr h
  omega

#print axioms total_cost
#print axioms total_price
#print axioms aggregate
#print axioms old_sum
#print axioms new_sum
#print axioms cover_islands
#print axioms bound_Q
end HoneyArea
