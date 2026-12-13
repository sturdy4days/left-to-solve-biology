import Std

/-! Early-walk exchange in TheBeems' PR 376. All variables are explicit
    hypotheses. Times start at zero. The old deadline is stored in time
    on either kind of guard. The clock on an exterior guard uses slot. -/
namespace EarlyCut

structure Region (V : Type) where
  edge : V → V → Prop
  start : V
  burn : V → Prop
  interior : V → Prop
  exterior : V → Prop
  hull : V → Prop
  time : V → Nat
  slot : V → Nat
  origin : burn start
  zero : time start = 0
  disjoint : ∀ x, interior x → ¬ exterior x
  external : ∀ x, (interior x ∨ exterior x) → ¬ burn x
  outside : ∀ x, exterior x → ¬ hull x
  deep : ∀ x, interior x → hull x
  within : ∀ x, burn x → hull x
  rim : ∀ x y, hull x → edge x y → hull y ∨ exterior y
  ontime : ∀ x, (interior x ∨ exterior x) → slot x ≤ time x
  adjacent : ∀ x y, burn x → edge x y →
    (burn y ∨ interior y ∨ exterior y) ∧ time y ≤ time x+1

variable {V : Type} (G : Region V) (R W : V → Prop)

def boundary (x : V) := G.interior x ∨ G.exterior x
def before (x : V) (j : Nat) :=
  ((G.burn x ∨ G.interior x) → j < G.time x) ∧ (G.exterior x → j < G.slot x)

/-- The current endpoint may be in W or exterior, but a walk cannot
    continue past its first such vertex. -/
inductive Early : V → Nat → Prop
  | beginAt {x : V} (s : R x) : Early x (G.time x)
  | move {x y : V} {j : Nat} (h : Early x j) (clear : ¬ W x)
      (inside : G.hull x) (edge : G.edge x y) (soon : before G y (j+1)) : Early y (j+1)

def opened (x : V) := G.interior x ∧ ¬ W x ∧ ∃ j, Early G R W x j
def blocked (x : V) := W x ∨ (boundary G x ∧ ¬ opened G R W x)

/-- Actual paths from the origin after the change. -/
inductive Path (fence : V → Prop) : V → Nat → Prop
  | origin (h : ¬ fence G.start) : Path fence G.start 0
  | step {x y : V} {n : Nat} (h : Path fence x n) (edge : G.edge x y)
      (free : ¬ fence y) : Path fence y (n+1)

abbrev Walk := Path G (blocked G R W)

/-- a is the first source deadline and q is the late-contact threshold. -/
structure Cut (a q : Nat) : Prop where
  sources : ∀ x, R x → G.interior x ∧ ¬ W x ∧ a ≤ G.time x
  later : a < q
  clocks : ∀ y, W y → before G y q
  available : ∀ y j, Early G R W y j → W y → q ≤ j
  cuts : ∀ y j, Early G R W y j → G.exterior y → W y

variable {G R W} {a q : Nat}

theorem clock_mono {x : V} {j k : Nat} (h : before G x k) (le : j ≤ k) :
    before G x j := by
  exact ⟨fun v => Nat.lt_of_le_of_lt le (h.1 v),fun v => Nat.lt_of_le_of_lt le (h.2 v)⟩

theorem early_bounds (C : Cut G R W a q) {x : V} {t : Nat} (h : Early G R W x t) :
    a ≤ t ∧ (G.interior x → t ≤ G.time x) := by
  induction h with
  | beginAt s => exact ⟨(C.sources _ s).2.2, fun _ => Nat.le_refl _⟩
  | move _ _ _ _ soon ih =>
    exact ⟨Nat.le_succ_of_le ih.1,fun i => Nat.le_of_lt (soon.1 (.inr i))⟩

theorem source_free (C : Cut G R W a q) {x : V} (h : R x) : ¬ blocked G R W x := by
  obtain ⟨i,w,_⟩ := C.sources x h
  exact fun b => b.elim w (fun v => v.2 ⟨i,w,G.time x,.beginAt h⟩)

theorem old_guard (C : Cut G R W a q) {x : V} (h : boundary G x)
    (b : ¬ blocked G R W x) : ∃ j, Early G R W x j ∧ j ≤ G.time x := by
  have op : opened G R W x := by
    apply Classical.byContradiction
    intro bad
    exact b (.inr ⟨h,bad⟩)
  obtain ⟨i,_,j,hj⟩ := op
  exact ⟨j,hj,(early_bounds C hj).2 i⟩

theorem stayed {x : V} {n : Nat} (w : Walk G R W x n) :
    ¬ blocked G R W x ∧ G.hull x := by
  induction w with
  | origin h => exact ⟨h,G.within _ G.origin⟩
  | step _ edge free ih =>
    refine ⟨free,(G.rim _ _ ih.2 edge).resolve_right ?_⟩
    intro ext
    exact free (.inr ⟨.inr ext, fun op => G.disjoint _ op.1 ext⟩)

/-- Each walk vertex is on the old clock, or has a (possibly different)
    early prefix arriving no later than the walk. -/
theorem invariant (C : Cut G R W a q) {x : V} {n : Nat} (w : Walk G R W x n) :
    (G.burn x ∧ G.time x ≤ n) ∨ ∃ j, Early G R W x j ∧ j ≤ n := by
  induction w with
  | origin => exact .inl ⟨G.origin,Nat.le_of_eq G.zero⟩
  | @step x y n h edge free ih =>
    have advance : boundary G y → G.time y ≤ n+1 → ∃ j, Early G R W y j ∧ j ≤ n+1 := by
      intro g v
      obtain ⟨j,hj,jt⟩ := old_guard C g free
      exact ⟨j,hj,Nat.le_trans jt v⟩
    rcases ih with ⟨burn,le⟩|⟨j,early,atMost⟩
    · obtain ⟨casesY,ev⟩ := G.adjacent x y burn edge
      exact casesY.imp (fun b => ⟨b,by omega⟩) (fun g => advance g (by omega))
    · obtain ⟨hx,inside⟩ := stayed h
      by_cases fast : before G y (j+1)
      · exact .inr ⟨j+1,.move early (fun r => hx (.inl r)) inside edge fast,by omega⟩
      have ie := (stayed (Path.step h edge free)).2
      have notOut : ¬ G.exterior y := fun v => G.outside y v ie
      have late : G.time y ≤ j+1 := by
        apply Classical.byContradiction
        intro bad
        exact fast ⟨fun _ => by omega,fun v => (notOut v).elim⟩
      by_cases byBurn : G.burn y
      · exact .inl ⟨byBurn,by omega⟩
      by_cases byHole : G.interior y
      · exact .inr (advance (.inl byHole) (by omega))
      exact (fast ⟨fun v => (v.elim byBurn byHole).elim,fun v => (notOut v).elim⟩).elim

theorem start_free (C : Cut G R W a q) : ¬ blocked G R W G.start := by
  intro b
  rcases b with h|⟨h,_⟩
  · have := (C.clocks _ h).1 (.inl G.origin)
    rw [G.zero] at this
    omega
  exact G.external _ h G.origin

/-- A final step from the modified region into its boundary.
    The first alternative permits any new payment by q.
    The last disjunction excludes advanced deadlines through a. -/
theorem protection (C : Cut G R W a q) {x y : V} {n : Nat}
    (w : Walk G R W x n) (edge : G.edge x y) (b : blocked G R W y) :
    (W y ∧ q ≤ n+1) ∨
      (boundary G y ∧ ¬ W y ∧ G.slot y ≤ n+1 ∧ (G.time y ≤ n+1 ∨ a < n+1)) := by
  rcases invariant C w with ⟨old,le⟩|⟨j,early,atMost⟩
  · obtain ⟨kind,clock⟩ := G.adjacent x y old edge
    by_cases wy : W y
    · refine .inl ⟨wy,?_⟩
      have limit := C.clocks y wy
      rcases kind with burn|i|e
      · have := limit.1 (.inl burn)
        omega
      · have := limit.1 (.inr i)
        omega
      have := limit.2 e
      have := G.ontime y (.inr e)
      omega
    have bd := (b.resolve_left wy).1
    have := G.ontime _ bd
    exact .inr ⟨bd,wy,by omega,.inl (by omega)⟩
  · obtain ⟨free,inside⟩ := stayed w
    have ext : before G y (j+1) → Early G R W y (j+1) :=
      fun soon => .move early (fun v => free (.inl v)) inside edge soon
    by_cases wy : W y
    · refine .inl ⟨wy,?_⟩
      by_cases lt : n+1 < q
      · have h := ext (clock_mono (C.clocks y wy) (by omega))
        have := C.available y (j+1) h wy
        omega
      omega
    obtain ⟨bd,closed⟩ := b.resolve_left wy
    have first := (early_bounds C early).1
    refine .inr ⟨bd,wy,?_,.inr (by omega)⟩
    apply Classical.byContradiction
    intro bad
    have atSlot := G.ontime y bd
    have h := ext ⟨fun _ => by omega,fun _ => by omega⟩
    exact bd.elim (fun i => closed ⟨i,wy,j+1,h⟩) (fun e => wy (C.cuts y (j+1) h e))

/-- A protected neighbor due by a was already due and cannot be a source. -/
theorem early_loss (C : Cut G R W a q) {x y : V} {n : Nat}
    (w : Walk G R W x n) (edge : G.edge x y) (b : blocked G R W y)
    (limit : n+1 ≤ a) : boundary G y ∧ G.time y ≤ n+1 ∧ ¬ R y := by
  have later := C.later
  rcases protection C w edge b with ⟨_,le⟩|⟨bd,_,_,old⟩
  · omega
  exact ⟨bd,by omega,fun h => source_free C h b⟩

#print axioms clock_mono
#print axioms early_bounds
#print axioms source_free
#print axioms old_guard
#print axioms stayed
#print axioms invariant
#print axioms start_free
#print axioms protection
#print axioms early_loss
end EarlyCut
