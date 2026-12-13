import HoneyBalls
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Powerset

/-! Count the boundary payments already made for completed islands. -/
namespace HoneyArea
open Finset
open scoped Classical

/-- U is the set of unburnt vertices. An island is a finite component of U. -/
def island (U : Site → Prop) (D : Finset Site) : Prop :=
  D.Nonempty ∧ linked D ∧ ∀ p ∈ D, U p ∧ ∀ q, edge p q → U q → q ∈ D

def finite_islands (U : Site → Prop) : Prop :=
  ∀ p, U p → ∃ D, island U D ∧ p ∈ D

def guard (U : Site → Prop) (p : Site) : Prop :=
  U p ∧ ∃ q, edge p q ∧ ¬ U q

def budget (U : Site → Prop) : Prop :=
  ∃ t₀, ∀ t ≥ t₀, ((ball t).filter (guard U)).card ≤ t

noncomputable def closed (U : Site → Prop) (n : ℕ) :=
  (Q n).powerset.filter (island U)

noncomputable def spent (U : Site → Prop) (n : ℕ) : ℤ :=
  ∑ D ∈ closed U n, cost D

variable {U : Site → Prop} {D E : Finset Site} {p : Site} {n : ℕ}

theorem nested (a : island U D) (b : island U E) (i : p ∈ D) (j : p ∈ E) :
    D ⊆ E := by
  intro q k
  by_contra l
  obtain ⟨x,_,y,h,ix,iy,e⟩ := a.2.1 (fun z => z ∈ E) p i q k j l
  exact iy ((b.2.2 x ix).2 y e (a.2.2 y h).1)

theorem distinct (a : island U D) (b : island U E) (ne : D ≠ E) :
    Disjoint D E := by
  refine disjoint_left.mpr fun _ i j => ?_
  exact ne (Subset.antisymm (nested a b i j) (nested b a j i))

theorem on_border (a : island U D) (i : p ∈ rim D) : guard U p := by
  obtain ⟨k,q,e,miss⟩ := contact.mp i
  exact ⟨(a.2.2 p k).1,q,e,fun u => miss ((a.2.2 p k).2 q e u)⟩

theorem is_closed : D ∈ closed U n ↔ island U D ∧ height D ≤ n := by
  rw [closed,mem_filter,mem_powerset,height,Finset.sup_le_iff]
  exact ⟨fun h => ⟨h.2, fun _ i => mem_Q.mp (h.1 i)⟩,
         fun h => ⟨fun _ i => mem_Q.mpr (h.2 _ i),h.1⟩⟩

theorem through (U : Site → Prop) (n : ℕ) :
    spent U n ≤ (((ball (2*n+1)).filter (guard U)).card:ℤ) := by
  have sep : (↑(closed U n) : Set (Finset Site)).PairwiseDisjoint rim := by
    intro D i E j ne
    have h := distinct (is_closed.mp i).1 (is_closed.mp j).1 ne
    exact h.mono (sdiff_subset) (sdiff_subset)
  have sub : (closed U n).biUnion rim ⊆ (ball (2*n+1)).filter (guard U) := by
    intro p hp
    obtain ⟨D,d,m⟩ := mem_biUnion.mp hp
    apply mem_filter.mpr
    refine ⟨mem_ball.mpr ?_,on_border (is_closed.mp d).1 m⟩
    have r := mem_Q.mp ((mem_powerset.mp (mem_filter.mp d).1) (contact.mp m).1)
    have := compare_rad p
    omega
  have k := card_le_card sub
  rw [card_biUnion sep] at k
  unfold spent cost
  rw [← Nat.cast_sum]
  exact Int.ofNat_le.mpr k

def valley (U : Site → Prop) (n : ℕ) : Prop :=
  spent U n ≤ 2*(n:ℤ)+1 ∧
  ∀ b ≥ n, spent U b - spent U n ≤ 2 * ((b:ℤ)-n)

/-- Minimize the nonnegative integral slack on a tail. This eliminates
    the unknown outermost radius of the islands meeting a fixed ball. -/
theorem valleys (ok : budget U) (M : ℕ) : ∃ n ≥ M, valley U n := by
  obtain ⟨t,h⟩ := ok
  let f (n : ℕ) := 2*(n:ℤ)+1 - spent U n
  have pos (n : ℕ) (i : t ≤ n) : 0 ≤ f n := by
    have j := through U n
    have k := h (2*n+1) (by omega)
    unfold f
    omega
  have ex : ∃ a : ℕ, ∃ n ≥ t+M, (f n).toNat = a :=
    ⟨_,t+M,le_rfl,rfl⟩
  obtain ⟨n,i,j⟩ := Nat.find_spec ex
  have ge := pos n (by omega)
  refine ⟨n,by omega,by unfold f at ge;omega,?_⟩
  intro b hb
  have u := pos b (by omega)
  have z : Nat.find ex ≤ (f b).toNat :=
    Nat.find_min' ex ⟨b,by omega,rfl⟩
  unfold f at ge j u z
  omega

#print axioms nested
#print axioms distinct
#print axioms on_border
#print axioms is_closed
#print axioms through
#print axioms valleys
end HoneyArea
