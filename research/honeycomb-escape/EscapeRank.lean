import Escape
import GuardCut

/-! Apply the general separator bound to actual exterior contacts. -/
namespace EarlyCut

variable {V : Type} (G : Region V)

inductive Route (x : V) : V → ℕ → Prop
  | start : Route x x 0
  | step {y z : V} {n : ℕ} (walk : Route x y n) (e : G.edge y z) : Route x z (n+1)

/-- For instance take r(x) to be its deadline plus distance to the
    exterior, or use any smaller lower bound with r(x) ≥ time(x). -/
def Lower (r : V → ℕ) : Prop :=
  ∀ x y n, G.interior x → G.exterior y → Route G x y n → r x ≤ G.time x + n

variable {G} {R W : V → Prop}

theorem underlying {y : V} {j : ℕ} (e : Early G R W y j) :
    ∃ x n, R x ∧ Route G x y n ∧ j = G.time x + n := by
  induction e with
  | beginAt s => exact ⟨_,0,s,.start,rfl⟩
  | move _ _ _ edge _ ih =>
    obtain ⟨x,n,h,path,eq⟩ := ih
    exact ⟨x,n+1,h,.step path edge,by omega⟩

theorem exterior_early {y : V} {j : ℕ} (e : Early G R W y j)
    (src : ∀ x, R x → G.interior x) (outside : G.exterior y) : j < G.slot y := by
  cases e with
  | beginAt s => exact (G.disjoint _ (src _ s) outside).elim
  | move _ _ _ _ soon => exact soon.2 outside

def EscapeTime (G : Region V) (x : V) (j : ℕ) : Prop :=
  ∃ y, G.exterior y ∧ Early G (· = x) (fun _ => False) y j

theorem unmark {y : V} {j : ℕ} (e : Early G R W y j) :
    ∃ x, R x ∧ Early G (· = x) (fun _ => False) y j := by
  induction e with
  | beginAt s => exact ⟨_,s,.beginAt rfl⟩
  | move _ _ inside edge soon ih =>
    obtain ⟨x,s,h⟩ := ih
    exact ⟨x,s,.move h (fun v => v) inside edge soon⟩

variable [DecidableEq V] {B H I : Finset V} {r : V → ℕ}

theorem exists_escape (L : Minimum G H B) (x : V) (i : G.interior x) :
    ∃ j, EscapeTime (G:=G) x j := by
  apply Classical.byContradiction
  intro no
  have sep : ({x} : Finset V).card < (∅ : Finset V).card := by
    refine separator (a:=G.time x) (t:=G.slot x) L ?_ ⟨x,by simp,rfl⟩ ?_ ?_
    · intro z hz
      obtain rfl := Finset.mem_singleton.mp hz
      exact ⟨i,Finset.notMem_empty _,le_rfl,le_rfl⟩
    · exact fun y _ _ h => (Finset.notMem_empty y h).elim
    intro y j e ext
    obtain ⟨u,hu,path⟩ := unmark e
    rw [Finset.mem_singleton.mp hu] at path
    exact (no ⟨j,y,ext,path⟩).elim
  simp at sep

omit [DecidableEq V] in
theorem time_floor (low : Lower G r) (x : V) (i : G.interior x)
    (j : ℕ) (h : EscapeTime (G:=G) x j) : r x ≤ j := by
  obtain ⟨y,ext,e⟩ := h
  obtain ⟨z,n,eq,w,arr⟩ := underlying e
  change z = x at eq
  subst z
  rw [arr]
  exact low x y n i ext w

/-- Every successful exit from S lies in U. The endpoints only need
    to bound early walks ending outside. -/
theorem exit_count (L : Minimum G H B) {S U : Finset V} {t : ℕ}
    (active : S.Nonempty)
    (src : ∀ x ∈ S, G.interior x ∧ G.slot x ≤ t)
    (low : ∀ x ∈ S, ∀ j, EscapeTime G x j → t ≤ j)
    (targets : ∀ y ∈ U, G.exterior y)
    (all : ∀ x ∈ S, ∀ y j, Early G (· = x) (fun _ => False) y j →
        G.exterior y → t < G.slot y → y ∈ U) :
    S.card < U.card := by
  obtain ⟨z,hz,first⟩ := Finset.exists_min_image S G.time active
  apply separator (t:=t) (a:=G.time z) L _ ⟨z,hz,rfl⟩
  · intro y j e wy
    obtain ⟨x,s,w⟩ := unmark e
    exact low x s j ⟨y,targets y wy,w⟩
  · intro y j e ext
    obtain ⟨x,s,w⟩ := unmark e
    have le := low x s j ⟨y,ext,w⟩
    exact all x s y j w ext
      (lt_of_le_of_lt le (exterior_early e (fun u h => (src u h).1) ext))
  intro x s
  obtain ⟨i,pay⟩ := src x s
  exact ⟨i,fun mem => G.disjoint x i (targets x mem),pay,first x s⟩

/-- J is any set of later payments unavailable as targets for S,
    including later interior payments and missed exterior guards. -/
theorem capacity (L : Minimum G H B) {S J : Finset V} {t : ℕ}
    (packed : ∀ y ∈ B, G.slot y ≤ B.card)
    (active : S.Nonempty)
    (src : ∀ x ∈ S, G.interior x ∧ G.slot x ≤ t)
    (low : ∀ x ∈ S, ∀ j, EscapeTime G x j → t ≤ j)
    (later : ∀ y ∈ J, y ∈ B ∧ t < G.slot y)
    (missed : ∀ x ∈ S, ∀ y ∈ J, ∀ j, Early G (· = x) (fun _ => False) y j →
        ¬ G.exterior y) :
    t + S.card + J.card + 1 ≤ B.card := by
  classical
  let F := B.filter (fun y => t < G.slot y)
  let U := (F \ J).filter G.exterior
  have few : S.card < U.card := by
    refine exit_count L active src low (fun y h => (Finset.mem_filter.mp h).2) ?_
    intro x s y j p ext pay
    refine Finset.mem_filter.mpr ⟨Finset.mem_sdiff.mpr ⟨?_,?_⟩,ext⟩
    · exact Finset.mem_filter.mpr ⟨(L.lists y).mpr (.inr ext),pay⟩
    exact fun mem => missed x s y mem j p ext
  have sub : J ⊆ F := fun y h => Finset.mem_filter.mpr (later y h)
  have slots : F.card ≤ B.card - t := by
    rw [←Nat.card_Ioc]
    apply Finset.card_le_card_of_injOn G.slot
    · intro y h
      obtain ⟨mem,after⟩ := Finset.mem_filter.mp h
      exact Finset.mem_Ioc.mpr ⟨after,packed y mem⟩
    exact fun x hx y hy => L.different x y (Finset.mem_filter.mp hx).1
      (Finset.mem_filter.mp hy).1
  have one := Finset.card_sdiff_add_card_eq_card sub
  have two := Finset.card_le_card (show U ⊆ F \ J from Finset.filter_subset _ _)
  omega

theorem expansion (L : Minimum G H B)
    (holes : ∀ x, x ∈ I ↔ G.interior x)
    (low : ∀ x ∈ I, ∀ j, EscapeTime (G:=G) x j → r x ≤ j) (t : ℕ)
    (active : (I.filter (fun x => G.slot x ≤ t ∧ t ≤ r x)).Nonempty) :
    (I.filter (fun x => G.slot x ≤ t ∧ t ≤ r x)).card <
    (B.filter (fun y => t < G.slot y ∧ y ∉ I)).card := by
  refine exit_count (t:=t) L active ?_ ?_ ?_ ?_
  · intro x mem
    obtain ⟨i,pay,_⟩ := Finset.mem_filter.mp mem
    exact ⟨(holes x).mp i,pay⟩
  · intro x mem j h
    obtain ⟨i,_,le⟩ := Finset.mem_filter.mp mem
    exact le.trans (low x i j h)
  · intro y mem
    obtain ⟨bd,_,out⟩ := Finset.mem_filter.mp mem
    exact ((L.lists y).mp bd).resolve_left (fun v => out ((holes y).mpr v))
  exact fun _ _ y _ _ ext pay => Finset.mem_filter.mpr ⟨(L.lists y).mpr (.inr ext),pay,
    fun mem => G.disjoint y ((holes y).mp mem) ext⟩

theorem deadline_rank (L : Minimum G H B)
    (holes : ∀ x, x ∈ I ↔ G.interior x)
    (low : ∀ x ∈ I, ∀ j, EscapeTime (G:=G) x j → r x ≤ j)
    (starts : ∀ x ∈ I, G.time x ≤ r x)
    (packed : ∀ y ∈ B, G.slot y ≤ B.card) (g : V) (hg : g ∈ I) :
    r g + (I.filter (fun x => r g ≤ r x)).card + 1 ≤ B.card := by
  apply Review.GuardCut.endpoint_cut B I G.slot r _ _ packed _ (expansion L holes low) g hg
  · exact fun x h => (L.lists x).mpr (.inl ((holes x).mp h))
  · exact fun x hx y hy eq => L.different x y hx hy eq
  exact fun x h => (G.ontime x (.inl ((holes x).mp h))).trans (starts x h)

noncomputable def firstTime (G : Region V) (x : V) : ℕ := by
  classical
  exact if h : ∃ j, EscapeTime G x j then Nat.find h else G.time x

theorem first_spec (L : Minimum G H B) {x : V} (i : G.interior x) :
    EscapeTime G x (firstTime G x) ∧ (∀ j, EscapeTime G x j → firstTime G x ≤ j) := by
  classical
  have e := exists_escape L x i
  rw [firstTime, dif_pos e]
  exact ⟨Nat.find_spec e,fun _ w => Nat.find_min' e w⟩

/-- Specialization to the first successful early arrival. The exterior
    clocks are the assigned slots, so this rank may depend on the plan. -/
theorem first_rank (L : Minimum G H B)
    (holes : ∀ x, x ∈ I ↔ G.interior x)
    (packed : ∀ y ∈ B, G.slot y ≤ B.card) (g : V) (hg : g ∈ I) :
    firstTime G g + (I.filter (fun x => firstTime G g ≤ firstTime G x)).card + 1 ≤ B.card := by
  apply deadline_rank L holes _ _ packed g hg
  · exact fun x h => (first_spec L ((holes x).mp h)).2
  intro x h
  have i := (holes x).mp h
  have d : Lower G G.time := fun _ _ _ _ _ _ => Nat.le_add_right _ _
  exact time_floor d x i _ (first_spec L i).1

#print axioms first_spec
#print axioms first_rank
#print axioms underlying
#print axioms exterior_early
#print axioms unmark
#print axioms exists_escape
#print axioms time_floor
#print axioms exit_count
#print axioms capacity
#print axioms expansion
#print axioms deadline_rank
end EarlyCut
