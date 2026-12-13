import HoneyMaps

/-! A strategy that idles by naming an infected vertex can be replaced by
    a legal schedule. Protection of a single spare vertex is enough. -/
namespace HoneyMaps

abbrev Strategy := ℕ → Finset V → Finset V → V
def fire (a : Strategy) (t : ℕ) := (Pair.play a t).1
def guardSet (a : Strategy) (t : ℕ) := (Pair.play a t).2
def pick (a : Strategy) (t : ℕ) := a t (fire a t) (guardSet a t)
def legal (a : Strategy) := ∀ t : ℕ, pick a t ∉ fire a t

theorem next_guard (a : Strategy) (t : ℕ) (x : V) :
    x ∈ guardSet a (t+1) ↔
      x ∈ guardSet a t ∨ (x = pick a t ∧ pick a t ∉ fire a t) := by
  change x ∈ (if pick a t ∈ fire a t then guardSet a t
    else insert (pick a t) (guardSet a t)) ↔ _
  split_ifs with h
  · simp [h]
  · simp [h, or_comm]

theorem next_fire (a : Strategy) (t : ℕ) (x : V) :
    x ∈ fire a (t+1) ↔ x ∈ fire a t ∨
      ((∃ y ∈ fire a t, x ∈ Pair.nbrs y) ∧ x ∉ guardSet a (t+1)) := by
  change x ∈ fire a t ∪ ((fire a t).biUnion Pair.nbrs \ guardSet a (t+1)) ↔ _
  simp only [Finset.mem_union, Finset.mem_sdiff, Finset.mem_biUnion]

theorem separate (a : Strategy) (t : ℕ) (x : V) (hx : x ∈ fire a t) :
    x ∉ guardSet a t := by
  induction t with
  | zero => exact Finset.notMem_empty x
  | succ t ih =>
    rcases (next_fire a t x).mp hx with h | h
    · rw [next_guard]
      rintro (hg|⟨eq,hg⟩)
      · exact ih h hg
      · exact hg (eq ▸ h)
    · exact h.2

theorem update (a : Strategy) (t : ℕ) (x : V) :
    x ∈ fire a (t+1) ↔
    (x ∈ fire a t ∨ ∃ y ∈ fire a t, x ∈ Pair.nbrs y) ∧ x ∉ guardSet a (t+1) := by
  constructor
  · intro hx
    exact ⟨((next_fire a t x).mp hx).imp_right And.left,separate a _ _ hx⟩
  · rintro ⟨h,hg⟩
    exact (next_fire a t x).mpr (h.imp_right (fun i => ⟨i,hg⟩))

theorem halted (a : Strategy) (t : ℕ) :
    Pair.Contained (Pair.play a t) →
    fire a (t+1)=fire a t ∧ Pair.Contained (Pair.play a (t+1)) := by
  intro stop
  have e : fire a (t+1)=fire a t := by
    ext x
    rw [next_fire]
    constructor
    · rintro (h|⟨⟨y,hy,he⟩,hg⟩)
      · exact h
      · exact (stop y hy x he).resolve_right fun v => hg ((next_guard a t x).mpr (.inl v))
    · exact .inl
  refine ⟨e,?_⟩
  change ∀ y ∈ fire a (t+1), ∀ x ∈ Pair.nbrs y, x ∈ fire a (t+1) ∨ x ∈ guardSet a (t+1)
  rw [e]
  intro y hy x hx
  exact (stop y hy x hx).imp_right fun v => (next_guard a t x).mpr (.inl v)

theorem stable (a : Strategy) (N : ℕ) (stop : Pair.Contained (Pair.play a N))
    (t : ℕ) (ht : N ≤ t) : fire a t=fire a N ∧ Pair.Contained (Pair.play a t) := by
  induction t,ht using Nat.le_induction with
  | base => exact ⟨rfl,stop⟩
  | succ t _ ih =>
    obtain ⟨he,hc⟩ := halted a t ih.2
    exact ⟨he.trans ih.1,hc⟩

theorem spare (a : Strategy) (N : ℕ) (stop : Pair.Contained (Pair.play a N)) :
    ∃ u : V, ∀ t, u ∉ fire a t := by
  obtain ⟨u,hu⟩ := Infinite.exists_notMem_finset (fire a N)
  have grow : Monotone (fire a) := by
    apply monotone_nat_of_le_succ
    intro t x hx
    exact (next_fire a t x).mpr (.inl hx)
  refine ⟨u, fun t => ?_⟩
  rcases le_total t N with h|h
  · exact fun ht => hu (grow h ht)
  · rw [(stable a N stop t h).1]
    exact hu

def replace (a : Strategy) (u : V) : Strategy :=
  fun t _ _ => if pick a t ∈ fire a t then u else pick a t

theorem idle (a : Strategy) (u : V) (hu : ∀ t, u ∉ fire a t) (t : ℕ) :
    fire (replace a u) t = fire a t ∧
    (∀ x, x ∈ guardSet a t → x ∈ guardSet (replace a u) t) ∧
    (∀ x, x ∈ guardSet (replace a u) t → x ∈ guardSet a t ∨ x=u) := by
  induction t with
  | zero =>
    refine ⟨rfl,fun _ h => h, fun _ h => .inl h⟩
  | succ t ih =>
    obtain ⟨eq,small,big⟩ := ih
    have guard : ∀ x, x ∈ guardSet a (t+1) → x ∈ guardSet (replace a u) (t+1) := by
      intro x hx
      rw [next_guard,eq]
      rcases (next_guard a t x).mp hx with h|⟨h,hv⟩
      · exact .inl (small x h)
      · have r : pick (replace a u) t=pick a t := if_neg hv
        exact .inr (by rw [r]; exact ⟨h,hv⟩)
    have extra : ∀ x, x ∈ guardSet (replace a u) (t+1) → x ∈ guardSet a (t+1) ∨ x=u := by
      intro x hx
      rw [next_guard]
      rcases (next_guard _ _ x).mp hx with h|⟨h,_⟩
      · exact (big x h).imp_left (.inl ·)
      · change x = (if pick a t ∈ fire a t then u else pick a t) at h
        split_ifs at h with q
        · exact .inr h
        · exact .inl (.inr ⟨h,q⟩)
    refine ⟨?_,guard,extra⟩
    ext x
    constructor
    · intro hx
      rw [update,eq] at hx
      exact (update a t x).mpr ⟨hx.1, fun g => hx.2 (guard x g)⟩
    · intro hx
      rw [update,eq]
      have Q := (update a t x).mp hx
      refine ⟨Q.1,fun g => ?_⟩
      rcases extra x g with h | rfl
      · exact Q.2 h
      · exact hu _ hx

theorem cleaned (a : Strategy) (N : ℕ) (stop : Pair.Contained (Pair.play a N)) :
    ∃ b : Strategy, legal b ∧ Pair.Contained (Pair.play b N) := by
  obtain ⟨u,hu⟩ := spare a N stop
  refine ⟨replace a u, ?_, ?_⟩
  · intro t
    rw [(idle a u hu t).1]
    change (if pick a t ∈ fire a t then u else pick a t) ∉ fire a t
    split_ifs with h
    · exact hu t
    · exact h
  · change ∀ y ∈ fire (replace a u) N, ∀ x ∈ Pair.nbrs y,
          x ∈ fire (replace a u) N ∨ x ∈ guardSet (replace a u) N
    rw [(idle a u hu N).1]
    intro y hy x hx
    exact (stop y hy x hx).imp_right ((idle a u hu N).2.1 x)

theorem one_slot (b : ℕ → W) (t : ℕ) (x : W) :
    x ∈ Brick.vaccinated b (t+1) ↔ x ∈ Brick.vaccinated b t ∨ b t=x := by
  change (∃ s, s<t+1 ∧ b s=x) ↔ (∃ s, s<t ∧ b s=x) ∨ b t=x
  constructor
  · rintro ⟨s,hs,h⟩
    by_cases he : s=t
    · exact .inr (he ▸ h)
    · exact .inl ⟨s,by omega,h⟩
  · rintro (⟨s,hs,h⟩|h)
    · exact ⟨s,by omega,h⟩
    · exact ⟨t,by omega,h⟩

theorem inject {x y : V} : toBrick x = toBrick y ↔ x=y :=
  phi.injective.eq_iff

theorem transport (a : Strategy) (b : ℕ → W)
    (equiv : ∀ t, b t = toBrick (pick a t))
    (valid : legal a ∨ ∀ t, b t ∉ Brick.infected b t) (t : ℕ) :
    (∀ x, toBrick x ∈ Brick.infected b t ↔ x ∈ fire a t) ∧
    (∀ x, toBrick x ∈ Brick.vaccinated b t ↔ x ∈ guardSet a t) := by
  induction t with
  | zero =>
    constructor
    · intro x
      change toBrick x ∈ ({Brick.start} : Set W) ↔ x ∈ ({(0,0,0)} : Finset V)
      rw [Set.mem_singleton_iff,Finset.mem_singleton,← at_origin,inject]
    · intro x
      simp [Brick.vaccinated,guardSet,Pair.play]
  | succ t ih =>
    have hv : pick a t ∉ fire a t := by
      rcases valid with h|h
      · exact h t
      · have H := h t
        rw [equiv,ih.1] at H
        exact H
    have gv : ∀ x, toBrick x ∈ Brick.vaccinated b (t+1) ↔ x ∈ guardSet a (t+1) := by
      intro x
      rw [one_slot,ih.2,equiv,inject,next_guard]
      simp [hv, eq_comm]
    refine ⟨?_,gv⟩
    intro x
    have near :
        (∃ z ∈ Brick.infected b t, Brick.Adj z (toBrick x)) ↔
        ∃ y ∈ fire a t, x ∈ Pair.nbrs y := by
      constructor
      · rintro ⟨z,hz,h⟩
        refine ⟨fromBrick z,(ih.1 _).mp ?_, (same_edges _ _).mpr ?_⟩
        · rw [back]
          exact hz
        · rw [back]
          exact h
      · rintro ⟨y,hy,h⟩
        exact ⟨toBrick y,(ih.1 y).mpr hy, (same_edges _ _).mp h⟩
    rw [update,Brick.infected]
    change (toBrick x ∈ Brick.infected b t ∨ ∃ z ∈ Brick.infected b t, Brick.Adj z (toBrick x)) ∧
       toBrick x ∉ Brick.vaccinated b (t+1) ↔ _
    rw [ih.1, near, show (toBrick x ∉ Brick.vaccinated b (t+1)) ↔ _ from not_congr (gv x)]

theorem to_schedule (a : Strategy) (ha : legal a) (N : ℕ)
    (stop : Pair.Contained (Pair.play a N)) : Brick.OneContainable := by
  let b : ℕ → W := fun t => toBrick (pick a t)
  have relation := transport a b (fun _ => rfl) (.inl ha)
  refine ⟨b,?_,N,?_⟩
  · intro t
    exact fun h => ha t ((relation t).1 _ |>.mp h)
  · intro t ht
    have eq := (halted a t (stable a N stop t ht).2).1
    ext w
    conv => lhs; rw [← back w]
    conv => rhs; rw [← back w]
    rw [(relation (t+1)).1,(relation t).1,eq]

theorem to_strategy (h : Brick.OneContainable) :
    ∃ a : Strategy, ∃ t, Pair.Contained (Pair.play a t) := by
  obtain ⟨b,hb,N,steady⟩ := h
  let a : Strategy := fun t _ _ => fromBrick (b t)
  have relation := transport a b (fun t => (back (b t)).symm) (.inr hb)
  have eq : fire a (N+1)=fire a N := by
    ext x
    rw [← (relation (N+1)).1,← (relation N).1,steady N le_rfl]
  refine ⟨a,N+1,?_⟩
  change ∀ y ∈ fire a (N+1), ∀ x ∈ Pair.nbrs y,
    x ∈ fire a (N+1) ∨ x ∈ guardSet a (N+1)
  intro y hy x hx
  rw [eq] at hy
  by_cases g : x ∈ guardSet a (N+1)
  · exact .inr g
  · exact .inl ((next_fire a N x).mpr (.inr ⟨⟨y,hy,hx⟩,g⟩))

/-- The two proposed negative answers are logically equivalent. -/
theorem proposals_35_81 :
    (¬ Brick.OneContainable) ↔
    (¬ ∃ a : Strategy, ∃ t, Pair.Contained (Pair.play a t)) := by
  apply not_congr
  refine ⟨to_strategy,?_⟩
  rintro ⟨a,t,h⟩
  obtain ⟨s,hs,st⟩ := cleaned a t h
  exact to_schedule s hs t st
end HoneyMaps

#print axioms HoneyMaps.next_guard
#print axioms HoneyMaps.next_fire
#print axioms HoneyMaps.separate
#print axioms HoneyMaps.update
#print axioms HoneyMaps.halted
#print axioms HoneyMaps.stable
#print axioms HoneyMaps.spare
#print axioms HoneyMaps.idle
#print axioms HoneyMaps.cleaned
#print axioms HoneyMaps.one_slot
#print axioms HoneyMaps.inject
#print axioms HoneyMaps.transport
#print axioms HoneyMaps.to_schedule
#print axioms HoneyMaps.to_strategy
#print axioms HoneyMaps.proposals_35_81
