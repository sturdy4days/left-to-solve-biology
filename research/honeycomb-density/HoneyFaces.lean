import HoneyLevels
import Mathlib.Data.Finset.Lattice.Fold

/-! Turn any of the six faces of a coordinate ball to the right. -/
namespace HoneyArea
open Finset

def rad (p : Site) : ℕ :=
  (max (max p.x (-p.x)) (max (max p.y (-p.y)) (max p.z (-p.z)))).toNat

def within (D : Finset Site) (r : ℕ) := D.filter (fun p => rad p ≤ r)

structure Auto (f : Site → Site) : Prop where
  inj : Function.Injective f
  onto : Function.Surjective f
  edges : ∀ p q, edge p q ↔ edge (f p) (f q)

theorem self : Auto id := ⟨Function.injective_id,Function.surjective_id,fun _ _ => Iff.rfl⟩

theorem comp {f g : Site → Site} (a : Auto f) (b : Auto g) :
    Auto (f ∘ g) :=
  ⟨a.inj.comp b.inj,a.onto.comp b.onto,fun p q => (b.edges p q).trans (a.edges _ _)⟩

theorem from_flip {f : Site → Site} (h : Function.Involutive f)
    (moves : ∀ p q, edge p q → edge (f p) (f q)) :
    Auto f := by
  refine ⟨h.injective,h.surjective,fun p q => ⟨moves p q,?_⟩⟩
  intro e
  simpa only [h p,h q] using moves _ _ e

def xy (p : Site) : Site := ⟨p.y,p.x,p.z,by have := p.valid;omega⟩
def xz (p : Site) : Site := ⟨p.z,p.y,p.x,by have := p.valid;omega⟩
def neg (p : Site) : Site := ⟨-p.x,1-p.y,-p.z,by have := p.valid;omega⟩

theorem turn_y : Auto xy := by
  apply from_flip (fun _ => rfl)
  rintro p _ (rfl|rfl|rfl)
  · right;left
    apply same <;> simp only [X,Y,xy,color]; omega
  · left
    apply same <;> simp only [X,Y,xy,color]; omega
  right;right
  apply same <;> simp only [Z,xy,color]; omega

theorem turn_z : Auto xz := by
  apply from_flip (fun _ => rfl)
  rintro p _ (rfl|rfl|rfl)
  · right;right
    apply same <;> simp only [X,Z,xz,color]; omega
  · right;left
    apply same <;> simp only [Y,xz,color]; omega
  left
  apply same <;> simp only [X,Z,xz,color]; omega

theorem opposite : Auto neg := by
  apply from_flip
  · intro p
    apply same <;> simp only [neg] <;> omega
  rintro p _ (rfl|rfl|rfl)
  · left
    apply same <;> simp only [X,neg,color]; omega
  · right;left
    apply same <;> simp only [Y,neg,color]; omega
  right;right
  apply same <;> simp only [Z,neg,color]; omega

theorem face (p : Site) :
    ∃ f : Site → Site, Auto f ∧ (f p).x = (rad p:ℤ) ∧
      ∀ u, (f u).x ≤ (rad u:ℤ) := by
  by_cases x : p.x = (rad p:ℤ)
  · exact ⟨id,self,x,fun u => by simp only [id_eq,rad];omega⟩
  by_cases y : p.y = (rad p:ℤ)
  · exact ⟨xy,turn_y,y,fun u => by simp only [xy,rad];omega⟩
  by_cases z : p.z = (rad p:ℤ)
  · exact ⟨xz,turn_z,z,fun u => by simp only [xz,rad];omega⟩
  by_cases u : -p.x = (rad p:ℤ)
  · exact ⟨neg,opposite,u,fun v => by simp only [neg,rad];omega⟩
  by_cases v : -p.y = (rad p:ℤ)
  · exact ⟨neg ∘ xy,comp opposite turn_y,v,
      fun w => by simp only [Function.comp_apply,neg,xy,rad];omega⟩
  have w : -p.z = (rad p:ℤ) := by unfold rad at *;omega
  exact ⟨neg ∘ xz,comp opposite turn_z,w,
    fun r => by simp only [Function.comp_apply,neg,xz,rad];omega⟩

theorem carry {f : Site → Site} {D : Finset Site} (a : Auto f) (conn : linked D) :
    linked (D.image f) := by
  intro P p hp q hq hi hj
  obtain ⟨u,i,rfl⟩ := mem_image.mp hp
  obtain ⟨v,j,rfl⟩ := mem_image.mp hq
  obtain ⟨x,hx,y,hy,l,k,e⟩ := conn (P ∘ f) u i v j hi hj
  exact ⟨_,mem_image_of_mem f hx,_,mem_image_of_mem f hy,l,k,(a.edges x y).mp e⟩

theorem carry_rim {f : Site → Site} (a : Auto f) (D : Finset Site) :
    rim (D.image f) = (rim D).image f := by
  ext y
  rw [contact]
  constructor
  · rintro ⟨h,z,e,out⟩
    obtain ⟨p,i,rfl⟩ := mem_image.mp h
    obtain ⟨q,rfl⟩ := a.onto z
    exact mem_image_of_mem f
      (contact.mpr ⟨i,q,(a.edges p q).mpr e,fun k => out (mem_image_of_mem f k)⟩)
  intro h
  obtain ⟨p,i,rfl⟩ := mem_image.mp h
  obtain ⟨j,q,e,out⟩ := contact.mp i
  refine ⟨mem_image_of_mem f j,f q,(a.edges p q).mp e,?_⟩
  intro k
  obtain ⟨z,hz,eq⟩ := mem_image.mp k
  exact out (a.inj eq ▸ hz)

def height (D : Finset Site) : ℕ := D.sup rad
def cost (D : Finset Site) : ℤ := (rim D).card
def mass (r : ℕ) (D : Finset Site) : ℤ := (within D r).card
def price (r : ℕ) (D : Finset Site) : ℤ :=
  min (cost D) (cost D+1-2*((height D:ℤ)-r))

theorem price_le (D : Finset Site) (r : ℕ) :
    price r D ≤ cost D ∧ price r D + 2*((height D:ℤ)-r) ≤ cost D + 1 := by
  unfold price
  omega

/-- Deduct the obligatory guards beyond r in a direction attaining
    maximum radius. The near side can include extra sites beyond the
    radius-r hexagon. Their presence only enlarges the bound. -/
theorem near {D : Finset Site} (conn : linked D) {r : ℕ} (touch : (within D r).Nonempty) :
    0 ≤ price r D ∧ 3*mass r D ≤ (price r D)^2 + 3*price r D := by
  obtain ⟨p,hp⟩ := touch
  obtain ⟨mem,close⟩ := mem_filter.mp hp
  obtain ⟨q,hq,big⟩ := exists_mem_eq_sup D ⟨p,mem⟩ rad
  obtain ⟨f,auto,atMax,bounded⟩ := face q
  let H := D.image f
  have withinCut : (within D r).image f ⊆ leftPart r H := by
    intro y m
    obtain ⟨x,i,rfl⟩ := mem_image.mp m
    obtain ⟨d,w⟩ := mem_filter.mp i
    have := bounded x
    exact mem_filter.mpr ⟨mem_image_of_mem f d,by omega⟩
  have few := card_le_card withinCut
  rw [card_image_of_injective _ auto.inj] at few
  have start : (f p).x ≤ (r:ℤ) := by have := bounded p; omega
  have paid := debit (carry auto conn) (mem_image_of_mem f mem) (mem_image_of_mem f hq) start
  have lim : (rim H).card = (rim D).card := by
    unfold H
    rw [carry_rim auto,card_image_of_injective _ auto.inj]
  have sub : leftPart r (rim H) ⊆ rim H := filter_subset _ _
  have cheap := card_le_card sub
  have heightEq : (f q).x = (height D:ℤ) := by
    unfold height
    rw [big]
    exact atMax
  have valid : ((leftPart r (rim H)).card:ℤ) ≤ price r D := by
    change ((leftPart r (rim H)).card:ℤ) + 2*((f q).x-r) ≤ ((rim H).card:ℤ)+1 at paid
    unfold price cost
    omega
  have bound := straight_cut r H
  have sq := pow_le_pow_left₀ (by omega) valid 2
  unfold mass
  omega

/-- With the entire component included, there is no factor of two. -/
theorem whole (r : ℕ) (D : Finset Site) :
    0 ≤ cost D ∧ 6*mass r D ≤ (cost D)^2 + 6*cost D := by
  have sub : within D r ⊆ D := filter_subset _ _
  have := card_le_card sub
  have bound := isoperimetric D
  unfold mass cost
  omega

#print axioms self
#print axioms comp
#print axioms from_flip
#print axioms turn_y
#print axioms turn_z
#print axioms opposite
#print axioms face
#print axioms carry
#print axioms carry_rim
#print axioms price_le
#print axioms near
#print axioms whole
end HoneyArea
