import HoneyArea

/-! Inject the occupied levels of the three coordinate families into
    the outer vertex boundary by orienting the level lines cyclically. -/
namespace HoneyArea
open Finset

def X (p : Site) : Site :=
  ⟨p.x + 1 - 2*color p,p.y,p.z,by have := p.valid; unfold color; omega⟩
def Y (p : Site) : Site :=
  ⟨p.x,p.y + 1 - 2*color p,p.z,by have := p.valid; unfold color; omega⟩
def Z (p : Site) : Site :=
  ⟨p.x,p.y,p.z + 1 - 2*color p,by have := p.valid; unfold color; omega⟩

def edge (p q : Site) := q = X p ∨ q = Y p ∨ q = Z p

theorem reverse {p q : Site} (h : edge p q) : edge q p := by
  rcases h with rfl|rfl|rfl
  · exact .inl (same (by simp only [X,color];omega) rfl rfl)
  · exact .inr (.inl (same rfl (by simp only [Y,color];omega) rfl))
  exact .inr (.inr (same rfl rfl (by simp only [Z,color];omega)))

def core (D : Finset Site) : Finset Site :=
  D.filter (fun p => X p ∈ D ∧ Y p ∈ D ∧ Z p ∈ D)

def rim (D : Finset Site) := D \ core D

theorem inner {p : Site} {D : Finset Site} :
    p ∈ core D ↔ p ∈ D ∧ ∀ q, edge p q → q ∈ D := by
  rw [core,mem_filter]
  constructor
  · rintro ⟨d,x,y,z⟩
    refine ⟨d,?_⟩
    rintro q (rfl|rfl|rfl)
    · exact x
    · exact y
    exact z
  rintro ⟨d,h⟩
  exact ⟨d,h _ (.inl rfl),h _ (.inr (.inl rfl)),h _ (.inr (.inr rfl))⟩

theorem contact {p : Site} {D : Finset Site} :
    p ∈ rim D ↔ p ∈ D ∧ ∃ q, edge p q ∧ q ∉ D := by
  rw [rim,mem_sdiff,inner]
  constructor
  · intro h
    refine ⟨h.1,?_⟩
    by_contra no
    exact h.2 ⟨h.1,fun q e => by
      by_contra miss
      exact no ⟨q,e,miss⟩⟩
  rintro ⟨d,q,e,miss⟩
  exact ⟨d,fun k => miss (k.2 q e)⟩

/-- Pick the last point on each nonempty level. -/
def tip (A : Finset Site) (level order : Site → ℤ) :=
  A.filter (fun p => ∀ q ∈ A, level q = level p → order q ≤ order p)

theorem terminal (A : Finset Site) (level order : Site → ℤ) (next : Site → Site)
    (fixes : ∀ p, level (next p) = level p) :
    (A.image level).card ≤ ((tip A level order).image next).card := by
  have sub : A.image level ⊆ ((tip A level order).image next).image level := by
    intro t ht
    obtain ⟨a,ha,rfl⟩ := mem_image.mp ht
    let line := A.filter (fun p => level p = level a)
    have ne : line.Nonempty := ⟨a,mem_filter.mpr ⟨ha,rfl⟩⟩
    obtain ⟨p,hp,last⟩ := exists_max_image line order ne
    obtain ⟨i,s⟩ := mem_filter.mp hp
    have m : p ∈ tip A level order :=
      mem_filter.mpr ⟨i,fun q hq eq => last q (mem_filter.mpr ⟨hq,eq.trans s⟩)⟩
    exact mem_image.mpr ⟨next p,mem_image_of_mem _ m,(fixes _).trans s⟩
  exact (card_le_card sub).trans card_image_le

theorem gaps (D : Finset Site) (level order : Site → ℤ) (next : Site → Site)
    (fixes : ∀ p, level (next p) = level p)
    (rises : ∀ p, order p < order (next p))
    (moves : ∀ p, edge p (next p)) :
    (tip (core D) level order).image next ⊆ rim D := by
  intro q mem
  obtain ⟨p,v,rfl⟩ := mem_image.mp mem
  obtain ⟨i,last⟩ := mem_filter.mp v
  exact mem_sdiff.mpr ⟨(inner.mp i).2 _ (moves _),
    fun h => (rises p).not_ge (last _ h (fixes p))⟩

def rankX (p : Site) := p.y - p.z
def stepX (p : Site) := if color p = 0 then Y p else Z p

theorem fixX (p : Site) : (stepX p).x = p.x := by
  unfold stepX
  split <;> rfl

theorem upX (p : Site) : rankX p < rankX (stepX p) := by
  have h := tone p
  unfold stepX
  split <;> simp only [rankX,Y,Z] <;> omega

theorem moveX (p : Site) : edge p (stepX p) := by
  unfold stepX
  split <;> simp [edge]

def tipsX (A : Finset Site) := (tip A Site.x rankX).image stepX

def rankY (p : Site) := p.z - p.x
def stepY (p : Site) := if color p = 0 then Z p else X p

theorem fixY (p : Site) : (stepY p).y = p.y := by
  unfold stepY
  split <;> rfl

theorem upY (p : Site) : rankY p < rankY (stepY p) := by
  have h := tone p
  unfold stepY
  split <;> simp only [rankY,Z,X] <;> omega

theorem moveY (p : Site) : edge p (stepY p) := by
  unfold stepY
  split <;> simp [edge]

def tipsY (A : Finset Site) := (tip A Site.y rankY).image stepY

def rankZ (p : Site) := p.x - p.y
def stepZ (p : Site) := if color p = 0 then X p else Y p

theorem fixZ (p : Site) : (stepZ p).z = p.z := by
  unfold stepZ
  split <;> rfl

theorem upZ (p : Site) : rankZ p < rankZ (stepZ p) := by
  have h := tone p
  unfold stepZ
  split <;> simp only [rankZ,X,Y] <;> omega

theorem moveZ (p : Site) : edge p (stepZ p) := by
  unfold stepZ
  split <;> simp [edge]

def tipsZ (A : Finset Site) := (tip A Site.z rankZ).image stepZ

theorem apartXY (A : Finset Site) : Disjoint (tipsX A) (tipsY A) := by
  apply disjoint_left.mpr
  intro r i j
  obtain ⟨p,hp,e⟩ := mem_image.mp i
  obtain ⟨q,hq,t⟩ := mem_image.mp j
  obtain ⟨pm,lp⟩ := mem_filter.mp hp
  obtain ⟨qm,lq⟩ := mem_filter.mp hq
  have lpq := lp _ qm
  have lqp := lq _ pm
  have ix := congrArg Site.x (e.trans t.symm)
  have iy := congrArg Site.y (e.trans t.symm)
  have iz := congrArg Site.z (e.trans t.symm)
  simp only [rankX,rankY] at lpq lqp
  rcases tone p with p0|p0 <;> rcases tone q with q0|q0 <;>
    simp [stepX,stepY,p0,q0,X,Y,Z] at ix iy iz <;>
    unfold color at p0 q0 <;> omega

theorem apartYZ (A : Finset Site) : Disjoint (tipsY A) (tipsZ A) := by
  apply disjoint_left.mpr
  intro r i j
  obtain ⟨p,hp,e⟩ := mem_image.mp i
  obtain ⟨q,hq,t⟩ := mem_image.mp j
  obtain ⟨pm,lp⟩ := mem_filter.mp hp
  obtain ⟨qm,lq⟩ := mem_filter.mp hq
  have lpq := lp _ qm
  have lqp := lq _ pm
  have ix := congrArg Site.x (e.trans t.symm)
  have iy := congrArg Site.y (e.trans t.symm)
  have iz := congrArg Site.z (e.trans t.symm)
  simp only [rankY,rankZ] at lpq lqp
  rcases tone p with p0|p0 <;> rcases tone q with q0|q0 <;>
    simp [stepY,stepZ,p0,q0,X,Y,Z] at ix iy iz <;>
    unfold color at p0 q0 <;> omega

theorem apartZX (A : Finset Site) : Disjoint (tipsZ A) (tipsX A) := by
  apply disjoint_left.mpr
  intro r i j
  obtain ⟨p,hp,e⟩ := mem_image.mp i
  obtain ⟨q,hq,t⟩ := mem_image.mp j
  obtain ⟨pm,lp⟩ := mem_filter.mp hp
  obtain ⟨qm,lq⟩ := mem_filter.mp hq
  have lpq := lp _ qm
  have lqp := lq _ pm
  have ix := congrArg Site.x (e.trans t.symm)
  have iy := congrArg Site.y (e.trans t.symm)
  have iz := congrArg Site.z (e.trans t.symm)
  simp only [rankZ,rankX] at lpq lqp
  rcases tone p with p0|p0 <;> rcases tone q with q0|q0 <;>
    simp [stepZ,stepX,p0,q0,X,Y,Z] at ix iy iz <;>
    unfold color at p0 q0 <;> omega

theorem levels (D : Finset Site) :
    ((core D).image Site.x).card + ((core D).image Site.y).card +
      ((core D).image Site.z).card ≤ (rim D).card := by
  let A := core D
  have nx := terminal A Site.x rankX stepX fixX
  have ny := terminal A Site.y rankY stepY fixY
  have nz := terminal A Site.z rankZ stepZ fixZ
  have sub : tipsX A ∪ tipsY A ∪ tipsZ A ⊆ rim D := by
    exact union_subset (union_subset (gaps D _ _ _ fixX upX moveX)
      (gaps D _ _ _ fixY upY moveY)) (gaps D _ _ _ fixZ upZ moveZ)
  have dis : Disjoint (tipsX A ∪ tipsY A) (tipsZ A) :=
    disjoint_union_left.mpr ⟨(apartZX A).symm,apartYZ A⟩
  have bound := card_le_card sub
  rw [card_union_of_disjoint dis,card_union_of_disjoint (apartXY A)] at bound
  exact le_trans (Nat.add_le_add (Nat.add_le_add nx ny) nz) bound

/-- Grußien's inner boundary inequality, with no connectedness
    assumption. D may have holes and may have several components. -/
theorem isoperimetric (D : Finset Site) :
    6*(D.card:ℤ) ≤ ((rim D).card:ℤ)^2 + 6*(rim D).card := by
  let A := core D
  have sub : A ⊆ D := filter_subset _ _
  have split : (rim D).card + A.card = D.card := card_sdiff_add_card_eq_card sub
  have fits : inside A (A.image Site.x) (A.image Site.y) (A.image Site.z) :=
    fun _ h => ⟨mem_image_of_mem _ h,mem_image_of_mem _ h,mem_image_of_mem _ h⟩
  have cap := projections fits
  have le : (((A.image Site.x).card:ℤ)+(A.image Site.y).card+(A.image Site.z).card)^2 ≤
      ((rim D).card:ℤ)^2 := by
    apply pow_le_pow_left₀ (by omega)
    exact_mod_cast levels D
  omega

#print axioms reverse
#print axioms inner
#print axioms contact
#print axioms terminal
#print axioms gaps
#print axioms fixX
#print axioms upX
#print axioms moveX
#print axioms fixY
#print axioms upY
#print axioms moveY
#print axioms fixZ
#print axioms upZ
#print axioms moveZ
#print axioms apartXY
#print axioms apartYZ
#print axioms apartZX
#print axioms levels
#print axioms isoperimetric
end HoneyArea
