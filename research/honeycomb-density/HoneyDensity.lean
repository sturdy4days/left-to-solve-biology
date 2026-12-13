import HoneyLedger

/-! Surviving fractions in ambient graph balls. -/
namespace HoneyArea
open Finset
open scoped Classical

variable {U : Site → Prop}

theorem smaller {A B : Finset Site} (U : Site → Prop) (s : A ⊆ B) :
    saved U A ≤ saved U B :=
  Int.ofNat_le.mpr (card_le_card (filter_subset_filter U s))

theorem sandwich (t r : ℕ) (i : r = (t+1)/2) :
    Q (r-1) ⊆ ball t ∧ ball t ⊆ Q r := by
  constructor
  · intro p j
    rw [mem_ball]
    rw [mem_Q] at j
    have h := compare_rad p
    by_cases h₀ : r = 0
    · have := p.valid
      unfold rad at j
      unfold dist
      omega
    omega
  intro p j
  rw [mem_ball] at j
  rw [mem_Q]
  have := compare_rad p
  omega

theorem lower (t r : ℕ) (i : r = (t+1)/2) (big : 1 ≤ r) :
    6 * ((r:ℤ)-1) * r + 1 ≤ ((ball t).card:ℤ) := by
  have k := card_le_card (sandwich t r i).1
  rw [size_Q,show r-1+1=r by omega] at k
  have z := Int.ofNat_le.mpr k
  rw [Nat.cast_add,Nat.cast_mul,Nat.cast_mul,Nat.cast_sub big] at z
  exact z

/-- There is no epsilon loss at the upper end. The absolute deficit
    from 2/9 even grows faster than every fixed multiple of the radius. -/
theorem deficit (fin : finite_islands U) (ok : budget U) (M : ℕ) :
    ∃ T, ∀ t ≥ T, 9*saved U (ball t) + M*(t:ℤ) < 2*((ball t).card:ℤ) := by
  obtain ⟨n,k,v⟩ := valleys ok (M+8)
  refine ⟨2*n,fun t h => ?_⟩
  let r := (t+1)/2
  have nr : n ≤ r := by unfold r;omega
  have k₁ : (M:ℤ)+8 ≤ n := by omega
  have k₂ : (n:ℤ) ≤ r := by omega
  have k₃ : (t:ℤ) ≤ 2*r := by unfold r;omega
  have small := smaller U (sandwich t r rfl).2
  have main := bound_Q fin v nr
  have base := lower t r rfl (by omega)
  have non := mul_nonneg (show 0 ≤ (r:ℤ)-n by omega) (show 0 ≤ (n:ℤ) by omega)
  have save := mul_nonneg (show 0 ≤ (n:ℤ)-M-8 by omega) (show 0 ≤ (r:ℤ) by omega)
  have slack := mul_le_mul_of_nonneg_left k₃ (show (0:ℤ) ≤ M by omega)
  have left := Int.natCast_nonneg M
  have right := Int.natCast_nonneg r
  linarith only [small,main,base,non,save,slack,k₁,k₂,left,right,
    mul_nonneg left right]

theorem eventual (fin : finite_islands U) (ok : budget U) :
    ∃ T, ∀ t ≥ T, 9*saved U (ball t) < 2*((ball t).card:ℤ) := by
  simpa using deficit fin ok 0

/-- Arbitrarily late even times also give a bound of 2/27 + 1/m,
    for any positive integer m. The proof uses only integer counts. -/
theorem late (fin : finite_islands U) (ok : budget U) (m M : ℕ) (pm : 0 < m) :
    ∃ t ≥ M, 27*(m:ℤ)*saved U (ball t) ≤ (2*(m:ℤ)+27)*((ball t).card:ℤ) := by
  obtain ⟨n,k,v⟩ := valleys ok (m+M+3)
  let r := n + n/2
  let t := 2*r
  have nr : n ≤ r := Nat.le_add_right n _
  have k₁ : (m:ℤ) ≤ r-1 := by omega
  have near₁ : -1 ≤ 2*(r:ℤ) - 3*n := by unfold r;omega
  have near₂ : 2*(r:ℤ)-3*n ≤ 0 := by unfold r;omega
  have rounding : (2*(r:ℤ)-3*n)^2 ≤ 1 := by
    rcases (show 2*(r:ℤ) - 3*n = -1 ∨ 2*(r:ℤ) - 3*n = 0 by omega) with a|b
    · rw [a];decide
    rw [b];decide
  refine ⟨t,by unfold t;omega,?_⟩
  have i : r = (t+1)/2 := by unfold t;omega
  have mass_le := smaller U (sandwich t r i).2
  have base := lower t r i (by omega)
  have a := bound_Q fin v nr
  have calc₁ : 27 * saved U (ball t) ≤ 2*((ball t).card:ℤ) + 150*r := by
    linarith only [rounding,mass_le,base,a,show (2:ℤ) ≤ r by omega,
      show (0:ℤ) ≤ n by omega]
  have calc₂ := mul_le_mul_of_nonneg_left calc₁ (Int.natCast_nonneg m)
  have calc₃ := mul_le_mul_of_nonneg_right k₁ (Int.natCast_nonneg r)
  have calc₄ := mul_nonneg (Int.natCast_nonneg m) (Int.natCast_nonneg r)
  linarith only [calc₂,calc₃,calc₄,base]

#print axioms smaller
#print axioms sandwich
#print axioms lower
#print axioms deficit
#print axioms eventual
#print axioms late
end HoneyArea
