import EarlyCut
import Mathlib.Data.Fintype.EquivFin

/-! A separator bound for a finite guard set, conditional on minimality.
    The normalization used by the paper is an explicit hypothesis here. -/
namespace EarlyCut

variable {V : Type} [DecidableEq V] (G : Region V)

open scoped Classical

def due (P : V → Prop) (y : V) (k : ℕ) :=
  ∃ (n : ℕ) (x : V), Path G P x n ∧ G.edge x y ∧ n+1 ≤ k

noncomputable def profile (P : V → Prop) (P₀ : Finset V) (k : ℕ) : Finset V :=
  P₀.filter (fun y => due G P y k)

def old (B : Finset V) (k : ℕ) : Finset V :=
  B.filter (fun y => G.time y ≤ k)

/-- Assign distinct positive slots, and block each final step on time. -/
structure Plan (P : V → Prop) (H : Finset V) (b : V → ℕ) : Prop where
  origin : ¬ P G.start
  finite : ∀ x n, Path G P x n → x ∈ H
  different : ∀ x y, P x → P y → b x = b y → x = y
  positive : ∀ y, P y → 0 < b y
  safe : ∀ x y n, Path G P x n → G.edge x y → P y → b y ≤ n+1

/-- Minimality rules out any finite feasible replacement with no more
    sites, no larger profile through k, and strict improvement at k.
    P₀ may include unused sites. Restriction to actual contacts can only
    decrease the size and the profile. -/
structure Minimum (H B : Finset V) : Prop where
  encloses : ∀ x, G.hull x → x ∈ H
  lists : ∀ x, x ∈ B ↔ boundary G x
  positive : ∀ y, y ∈ B → 0 < G.slot y
  different : ∀ x y, x ∈ B → y ∈ B → G.slot x = G.slot y → x = y
  optimal : ∀ P (P₀ : Finset V) b k,
    (∀ x, x ∈ P₀ ↔ P x) → Plan G P H b → P₀.card ≤ B.card →
    (∀ j, j ≤ k → (profile G P P₀ j).card ≤ (old G B j).card) →
    (old G B k).card ≤ (profile G P P₀ k).card

variable {G} {H B R W : Finset V} {a q : ℕ}

/-- Transfer a source slot to every site of W. Retained guards keep
    their old slots. The transfer target also witnesses the size bound. -/
theorem transfer (L : Minimum G H B) (C : Cut G (· ∈ R) (· ∈ W) a q)
    (size : W.card ≤ R.card) :
    ∃ f : V → V,
      (∀ x, blocked G (· ∈ R) (· ∈ W) x → f x ∈ B) ∧
      (∀ x y, blocked G (· ∈ R) (· ∈ W) x → blocked G (· ∈ R) (· ∈ W) y →
        f x = f y → x = y) ∧
      (∀ x, x ∈ W → f x ∈ R) ∧ (∀ x, x ∉ W → f x = x) := by
  obtain ⟨e⟩ := Function.Embedding.nonempty_of_card_le
    (show Fintype.card W ≤ Fintype.card R by simpa using size)
  let f (x : V) := if h : x ∈ W then (e ⟨x,h⟩).val else x
  have toR (x : V) (h : x ∈ W) : f x ∈ R := by
    rw [show f x = _ from dif_pos h]
    exact (e ⟨x,h⟩).property
  have keep (x : V) (h : x ∉ W) : f x = x := dif_neg h
  refine ⟨f,?_,?_,toR,keep⟩
  · intro x b
    apply (L.lists _).mpr
    by_cases h : x ∈ W
    · exact .inl (C.sources _ (toR x h)).1
    rw [keep x h]
    exact (b.resolve_left h).1
  intro x y u v eq
  by_cases hx : x ∈ W
  · by_cases hy : y ∈ W
    · simp only [f, dif_pos hx, dif_pos hy] at eq
      exact congrArg Subtype.val (e.injective (Subtype.ext eq))
    have := toR x hx
    rw [eq,keep y hy] at this
    exact (source_free C this v).elim
  rw [keep x hx] at eq
  by_cases hy : y ∈ W
  · have := toR y hy
    rw [←eq] at this
    exact (source_free C this u).elim
  exact eq.trans (keep y hy)

/-- The separator inequality after discarding vertices that are never
    first hits. A witness at deadline a makes the improvement strict. -/
theorem first_separation (L : Minimum G H B) (C : Cut G (· ∈ R) (· ∈ W) a q)
    (attains : ∃ z ∈ R, G.time z = a) (paid : ∀ z ∈ R, G.slot z ≤ q) :
    R.card < W.card := by
  apply lt_of_not_ge
  intro size
  obtain ⟨f,into,inj,toR,keep⟩ := transfer L C size
  let P := blocked G (· ∈ R) (· ∈ W)
  let P₀ := (B ∪ W).filter P
  have listed (x : V) : x ∈ P₀ ↔ P x := by
    refine ⟨fun h => (Finset.mem_filter.mp h).2,fun h => Finset.mem_filter.mpr ⟨?_,h⟩⟩
    exact Finset.mem_union.mpr (h.elim Or.inr (fun k => Or.inl ((L.lists x).mpr k.1)))
  have few : P₀.card ≤ B.card := by
    refine Finset.card_le_card_of_injOn f (fun x h => into x ((listed x).mp h)) ?_
    exact fun x hx y hy => inj x y ((listed x).mp hx) ((listed y).mp hy)
  have plan : Plan G P H (G.slot ∘ f) := by
    refine ⟨start_free C,fun x _ h => L.encloses x (stayed h).2,?_,
      fun x h => L.positive _ (into x h),?_⟩
    · intro x y hx hy eq
      exact inj x y hx hy (L.different _ _ (into x hx) (into y hy) eq)
    intro x y n walk e b
    change G.slot (f y) ≤ n+1
    rcases protection C walk e b with ⟨wy,le⟩|⟨_,wy,le,_⟩
    · exact (paid _ (toR y wy)).trans le
    rwa [keep y wy]
  have early (j : ℕ) (le : j ≤ a) (y : V) (mem : y ∈ profile G P P₀ j) :
      y ∈ old G B j ∧ y ∉ R := by
    obtain ⟨p,n,x,w,e,arr⟩ := Finset.mem_filter.mp mem
    obtain ⟨bd,onTime,absent⟩ := early_loss C w e ((listed y).mp p) (arr.trans le)
    exact ⟨Finset.mem_filter.mpr ⟨(L.lists y).mpr bd,onTime.trans arr⟩,absent⟩
  have sub (j : ℕ) (le : j ≤ a) : profile G P P₀ j ⊆ old G B j :=
    fun y h => (early j le y h).1
  have enough := L.optimal P P₀ _ a listed plan few
    (fun j le => Finset.card_le_card (sub j le))
  apply (not_lt_of_ge enough)
  refine Finset.card_lt_card ⟨sub a le_rfl,?_⟩
  obtain ⟨z,hz,eq⟩ := attains
  have mem := (L.lists z).mpr (.inl (C.sources z hz).1)
  exact fun h => (early a le_rfl z (h (Finset.mem_filter.mpr ⟨mem,eq.le⟩))).2 hz

/-- Keep only first hits. An early walk before this smaller set is
    still early before W. At its endpoint the two kinds of hit agree. -/
noncomputable def trim (G : Region V) (R W : Finset V) : Finset V :=
  W.filter (fun y => ∃ j, Early G (· ∈ R) (· ∈ W) y j)

omit [DecidableEq V] in
theorem trimmed {x : V} {n : ℕ}
    (h : Early G (· ∈ R) (· ∈ trim G R W) x n) :
    Early G (· ∈ R) (· ∈ W) x n ∧ (x ∈ W → x ∈ trim G R W) := by
  have step {y : V} {j : ℕ} (e : Early G (· ∈ R) (· ∈ W) y j) :
      Early G (· ∈ R) (· ∈ W) y j ∧ (y ∈ W → y ∈ trim G R W) :=
    ⟨e,fun r => Finset.mem_filter.mpr ⟨r,j,e⟩⟩
  induction h with
  | beginAt s => exact step (.beginAt s)
  | move _ avoid inside edge clock ih =>
      exact step (.move ih.1 (fun p => avoid (ih.2 p)) inside edge clock)

/-- Only the first hits must respect t. W need not be made up of
    endpoints or even old guards. Each path here stops at its first W
    or when it leaves the hull, whichever happens first. -/
theorem separator (L : Minimum G H B) {t : ℕ}
    (source : ∀ z ∈ R, G.interior z ∧ z ∉ W ∧ G.slot z ≤ t ∧ a ≤ G.time z)
    (attains : ∃ z ∈ R, G.time z = a)
    (late : ∀ y j, Early G (· ∈ R) (· ∈ W) y j → y ∈ W → t ≤ j)
    (hits : ∀ y j, Early G (· ∈ R) (· ∈ W) y j → G.exterior y → y ∈ W) :
    R.card < W.card := by
  let q := max t (a+1)
  have sub : trim G R W ⊆ W := Finset.filter_subset _ _
  have late' (y : V) (j : ℕ) (e : Early G (· ∈ R) (· ∈ W) y j) (wy : y ∈ W) :
      q ≤ j ∧ before G y j := by
    have h := late y j e wy
    induction e with
    | beginAt s => exact ((source _ s).2.1 wy).elim
    | @move x y k path avoid inside edge soon ih =>
      have lb : a ≤ k := by
        clear ih h wy soon edge avoid inside
        induction path with
        | beginAt r => exact (source _ r).2.2.2
        | move _ _ _ _ _ ih => exact Nat.le_succ_of_le ih
      exact ⟨max_le h (Nat.succ_le_succ lb),soon⟩
  have cut : Cut G (· ∈ R) (· ∈ trim G R W) a q := by
    refine ⟨?_,le_max_right t (a+1),?_,?_,?_⟩
    · intro x h
      obtain ⟨i,out,_,le⟩ := source x h
      exact ⟨i,fun v => out (sub v),le⟩
    · intro y mem
      obtain ⟨wy,j,e⟩ := Finset.mem_filter.mp mem
      have k := late' y j e wy
      exact clock_mono k.2 k.1
    · exact fun y j e wy => (late' y j (trimmed e).1 (sub wy)).1
    exact fun y j e u => (trimmed e).2 (hits y j (trimmed e).1 u)
  exact lt_of_lt_of_le (first_separation L cut attains
    (fun z h => (source z h).2.2.1.trans (le_max_left _ _))) (Finset.card_le_card sub)

#print axioms transfer
#print axioms first_separation
#print axioms trimmed
#print axioms separator
end EarlyCut
