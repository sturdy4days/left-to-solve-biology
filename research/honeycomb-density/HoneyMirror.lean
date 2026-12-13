import HoneyRim

/-! A free straight edge. The cut is between x = r and x = r+1.
    Reflection through the midpoints of the cut edges interchanges
    the colors and pairs every missing edge with a reflected copy. -/
namespace HoneyArea
open Finset

def mirror (r : ℤ) (p : Site) : Site :=
  ⟨2*r+1-p.x,-r-p.z,-r-p.y,by have := p.valid;omega⟩

theorem twice (r : ℤ) (p : Site) : mirror r (mirror r p) = p := by
  apply same <;> simp only [mirror] <;> omega

theorem reflected (r : ℤ) {p q : Site} (e : edge p q) :
    edge (mirror r p) (mirror r q) := by
  rcases e with rfl|rfl|rfl
  · left
    apply same <;> simp only [mirror,X,color]; omega
  · right;right
    apply same <;> simp only [mirror,Y,Z,color]; omega
  right;left
  apply same <;> simp only [mirror,Y,Z,color]; omega

theorem seam {r : ℤ} {p q : Site} (e : edge p q) (a : p.x ≤ r) (b : r < q.x) :
    q = mirror r p := by
  have h := p.valid
  rcases e with rfl|rfl|rfl
  · apply same <;> simp only [mirror,X,color] at * <;> omega
  · exact (not_lt_of_ge a b).elim
  exact (not_lt_of_ge a b).elim

def leftPart (r : ℤ) (D : Finset Site) := D.filter (fun p => p.x ≤ r)
def double (r : ℤ) (D : Finset Site) := D ∪ D.image (mirror r)

theorem doubled (r : ℤ) (D : Finset Site) :
    (double r (leftPart r D)).card = 2*(leftPart r D).card := by
  have dis : Disjoint (leftPart r D) ((leftPart r D).image (mirror r)) := by
    refine disjoint_left.mpr ?_
    intro p h m
    obtain ⟨q,t,rfl⟩ := mem_image.mp m
    have a := (mem_filter.mp h).2
    have b := (mem_filter.mp t).2
    simp only [mirror] at a
    omega
  rw [double,card_union_of_disjoint dis,
    card_image_of_injective _ (Function.Involutive.injective (twice r))]
  omega

theorem double_symm (r : ℤ) (A : Finset Site) {p : Site} :
    p ∈ double r A → mirror r p ∈ double r A := by
  intro h
  rcases mem_union.mp h with i|j
  · exact mem_union.mpr (.inr (mem_image_of_mem _ i))
  obtain ⟨q,m,rfl⟩ := mem_image.mp j
  rw [twice]
  exact mem_union.mpr (.inl m)

theorem double_contact (r : ℤ) (D : Finset Site) {p : Site}
    (orig : p ∈ leftPart r D) (bd : p ∈ rim (double r (leftPart r D))) :
    p ∈ leftPart r (rim D) := by
  obtain ⟨d,l⟩ := mem_filter.mp orig
  obtain ⟨_,q,e,out⟩ := contact.mp bd
  refine mem_filter.mpr ⟨contact.mpr ⟨d,q,e,?_⟩,l⟩
  intro h
  apply out
  by_cases k : q.x ≤ r
  · exact mem_union.mpr (.inl (mem_filter.mpr ⟨h,k⟩))
  rw [seam e l (by omega)]
  exact mem_union.mpr (.inr (mem_image_of_mem _ orig))

theorem double_rim (r : ℤ) (D : Finset Site) :
    rim (double r (leftPart r D)) ⊆ double r (leftPart r (rim D)) := by
  intro q j
  obtain ⟨d,y,e,out⟩ := contact.mp j
  rcases mem_union.mp d with orig|copy
  · exact mem_union.mpr (.inl (double_contact r D orig j))
  obtain ⟨p,mem,rfl⟩ := mem_image.mp copy
  have orig : p ∈ rim (double r (leftPart r D)) := by
    refine contact.mpr ⟨mem_union.mpr (.inl mem),mirror r y,?_,?_⟩
    · simpa only [twice] using reflected r e
    intro bad
    exact out (by simpa only [twice] using double_symm r _ bad)
  exact mem_union.mpr (.inr (mem_image_of_mem _ (double_contact r D mem orig)))

theorem straight_cut (r : ℤ) (D : Finset Site) :
    3*((leftPart r D).card:ℤ) ≤
      ((leftPart r (rim D)).card:ℤ)^2 + 3*(leftPart r (rim D)).card := by
  have bound := isoperimetric (double r (leftPart r D))
  have outer := card_le_card (double_rim r D)
  rw [doubled] at bound outer
  zify at outer
  have sq := pow_le_pow_left₀ (by omega) outer 2
  push_cast at bound
  linarith

#print axioms twice
#print axioms reflected
#print axioms seam
#print axioms doubled
#print axioms double_symm
#print axioms double_contact
#print axioms double_rim
#print axioms straight_cut
end HoneyArea
