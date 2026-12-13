import Mathlib

/-!
A conditional counting consequence of TheBeems' proposal in biology PR 376.
U is the boundary, I is its interior part, b is a packed assignment,
and r is the right endpoint of an interior guard's interval.
The graph-theoretic expansion claim is an explicit hypothesis.
-/
namespace Review.GuardCut

variable {α : Type} [DecidableEq α]

/-- At any right endpoint t, a cut bound independent of the choice of slots. -/
theorem endpoint_cut (U I : Finset α) (b r : α → ℕ)
    (subset : I ⊆ U)
    (different : Set.InjOn b (↑U : Set α))
    (packed : ∀ i ∈ U, b i ≤ U.card)
    (deadline : ∀ i ∈ I, b i ≤ r i)
    (expands : ∀ t : ℕ, (I.filter (fun i => b i ≤ t ∧ t ≤ r i)).Nonempty →
      (I.filter (fun i => b i ≤ t ∧ t ≤ r i)).card <
        (U.filter (fun i => t < b i ∧ i ∉ I)).card)
    (g : α) (hg : g ∈ I) :
    r g + (I.filter (fun i => r g ≤ r i)).card + 1 ≤ U.card := by
  let t := r g
  let D := I.filter (fun i => t ≤ r i)
  let F := U.filter (fun i => t < b i)
  have active : (I.filter (fun i => b i ≤ t ∧ t ≤ r i)).Nonempty :=
    ⟨g, Finset.mem_filter.mpr ⟨hg, deadline g hg, le_rfl⟩⟩
  have more := expands t active
  have lhs : D.filter (fun i => b i ≤ t) = I.filter (fun i => b i ≤ t ∧ t ≤ r i) := by
    ext i
    simp only [D, Finset.mem_filter]
    tauto
  have rhs : F.filter (fun i => i ∉ I) = U.filter (fun i => t < b i ∧ i ∉ I) := by
    ext i
    simp only [F, Finset.mem_filter]
    tauto
  have later : D.filter (fun i => ¬ b i ≤ t) = F.filter (fun i => i ∈ I) := by
    ext i
    simp only [D, F, Finset.mem_filter, not_le]
    constructor
    · rintro ⟨⟨hi, _⟩, ht⟩
      exact ⟨⟨subset hi, ht⟩, hi⟩
    · rintro ⟨⟨_, ht⟩, hi⟩
      exact ⟨⟨hi, ht.le.trans (deadline i hi)⟩, ht⟩
  have splitD := Finset.card_filter_add_card_filter_not (s := D) (fun i => b i ≤ t)
  have splitF := Finset.card_filter_add_card_filter_not (s := F) (fun i => i ∈ I)
  rw [lhs, later] at splitD
  rw [rhs] at splitF
  have size : F.card ≤ U.card - t := by
    have fits : F.image b ⊆ Finset.Ioc t U.card := by
      intro j hj
      obtain ⟨i, hi, rfl⟩ := Finset.mem_image.mp hj
      obtain ⟨hu, hl⟩ := Finset.mem_filter.mp hi
      exact Finset.mem_Ioc.mpr ⟨hl, packed i hu⟩
    have inj : Set.InjOn b (↑F : Set α) :=
      different.mono (show (↑F : Set α) ⊆ ↑U from fun _ hi => (Finset.mem_filter.mp hi).1)
    have h := Finset.card_le_card fits
    rw [Finset.card_image_of_injOn inj, Nat.card_Ioc] at h
    exact h
  change t + D.card + 1 ≤ U.card
  omega

#print axioms endpoint_cut
end Review.GuardCut
