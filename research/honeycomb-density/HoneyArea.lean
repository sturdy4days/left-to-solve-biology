import Mathlib.Data.Finset.Max
import Mathlib.Data.Finset.Prod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The vertex-isoperimetric inequality for the honeycomb.
    A direct proof by removing an extremal row and column together.
    The sharp constant is due to Grußien (arXiv 1201.0697, Theorem 1). -/
namespace HoneyArea
open Finset

structure Site where
  x : ℤ
  y : ℤ
  z : ℤ
  valid : x+y+z = 0 ∨ x+y+z = 1
  deriving DecidableEq

theorem same {a b : Site} (x : a.x = b.x) (y : a.y = b.y) (z : a.z = b.z) : a = b := by
  cases a; cases b
  simp_all

def color (p : Site) := p.x + p.y + p.z

theorem tone (p : Site) : color p = 0 ∨ color p = 1 := p.valid

def inside (S : Finset Site) (X Y Z : Finset ℤ) : Prop :=
  ∀ p ∈ S, p.x ∈ X ∧ p.y ∈ Y ∧ p.z ∈ Z

variable {S : Finset Site} {X Y Z : Finset ℤ}

def code (p : Site) := (p.x,p.y,color p)

theorem encoded (S : Finset Site) :
    (S.image code).card = S.card := by
  apply card_image_of_injOn
  intro p _ q _ h
  simp only [code,Prod.mk.injEq,color] at h
  exact same h.1 h.2.1 (by omega)

def pairs (X Y : Finset ℤ) := X ×ˢ (Y ×ˢ ({0,1} : Finset ℤ))

theorem pair_card (X Y : Finset ℤ) : (pairs X Y).card = 2*X.card*Y.card := by
  rw [pairs,card_product,card_product,show ({0,1} : Finset ℤ).card = 2 by decide]
  ring

theorem cover (h : inside S X Y Z) : S.image code ⊆ pairs X Y := by
  intro k g
  obtain ⟨p,mem,rfl⟩ := mem_image.mp g
  obtain ⟨x,y,_⟩ := h p mem
  exact mem_product.mpr ⟨x,mem_product.mpr ⟨y,by simpa [code] using tone p⟩⟩

theorem box (h : inside S X Y Z) : S.card ≤ 2*X.card*Y.card := by
  rw [←encoded S,←pair_card]
  exact card_le_card (cover h)

/-- If every pair of first coordinates occurs with both colors, an
    extremal row and column use at least a+b distinct third coordinates. -/
theorem full (h : inside S X Y Z) (neX : X.Nonempty) (neY : Y.Nonempty)
    (all : 2*X.card*Y.card ≤ S.card) : X.card + Y.card ≤ Z.card := by
  have eq : S.image code = pairs X Y := by
    apply eq_of_subset_of_card_le (cover h)
    rwa [pair_card,encoded]
  have hit (x : ℤ) (hx : x ∈ X) (y : ℤ) (hy : y ∈ Y) (e : ℤ) (he : e = 0 ∨ e = 1) :
      e-x-y ∈ Z := by
    have key : (x,y,e) ∈ S.image code := by
      rw [eq]
      exact mem_product.mpr ⟨hx,mem_product.mpr ⟨hy,by simpa using he⟩⟩
    obtain ⟨p,hp,k⟩ := mem_image.mp key
    simp only [code,Prod.mk.injEq,color] at k
    rw [show e-x-y = p.z by omega]
    exact (h p hp).2.2
  let a := X.min' neX
  let b := Y.max' neY
  let c := Y.min' neY
  have ha : a ∈ X := X.min'_mem _
  have hb : b ∈ Y := Y.max'_mem _
  have hc : c ∈ Y := Y.min'_mem _
  let A := (X.erase a).image (fun x => 0-x-b)
  let B := Y.image (fun y => 0-a-y)
  have ca : A.card = (X.erase a).card :=
    card_image_of_injOn (fun _ _ _ _ e => by omega)
  have cb : B.card = Y.card :=
    card_image_of_injOn (fun _ _ _ _ e => by omega)
  have ab : Disjoint A B := by
    apply disjoint_left.mpr
    intro k i j
    obtain ⟨x,v,hx⟩ := mem_image.mp i
    obtain ⟨y,w,hy⟩ := mem_image.mp j
    obtain ⟨nx,vx⟩ := mem_erase.mp v
    have lx : a ≤ x := X.min'_le _ vx
    have uy : y ≤ b := Y.le_max' _ w
    omega
  have miss : 1-a-c ∉ A ∪ B := by
    intro k
    have bc : c ≤ b := Y.min'_le _ hb
    rcases mem_union.mp k with i|j
    · obtain ⟨x,v,hx⟩ := mem_image.mp i
      have lx : a ≤ x := X.min'_le _ (mem_erase.mp v).2
      omega
    obtain ⟨y,w,hy⟩ := mem_image.mp j
    have ly : c ≤ y := Y.min'_le _ w
    omega
  have sub : insert (1-a-c) (A ∪ B) ⊆ Z := by
    intro k i
    rcases mem_insert.mp i with rfl|j
    · exact hit _ ha _ hc _ (.inr rfl)
    rcases mem_union.mp j with l|r
    · obtain ⟨x,v,rfl⟩ := mem_image.mp l
      exact hit x (mem_erase.mp v).2 _ hb _ (.inl rfl)
    obtain ⟨y,w,rfl⟩ := mem_image.mp r
    exact hit _ ha y w _ (.inl rfl)
  have bound := card_le_card sub
  rw [card_insert_of_notMem miss,card_union_of_disjoint ab,ca,cb,
      card_erase_of_mem ha] at bound
  omega

/-- On the deleted row and column, the third coordinate and the
    bipartition class determine the site. -/
theorem fringe (h : inside S X Y Z) {a b : ℤ}
    (left : ∀ x ∈ X, a ≤ x) (top : ∀ y ∈ Y, y ≤ b) :
    (S.filter (fun p => p.x = a ∨ p.y = b)).card ≤ 2*Z.card := by
  let F := S.filter (fun p => p.x = a ∨ p.y = b)
  let f (p : Site) := (color p,p.z)
  have sub : F.image f ⊆ ({0,1} : Finset ℤ) ×ˢ Z := by
    intro k i
    obtain ⟨p,mem,rfl⟩ := mem_image.mp i
    exact mem_product.mpr ⟨by simpa [f] using tone p,(h p (mem_filter.mp mem).1).2.2⟩
  have inj : Set.InjOn f ↑F := by
    intro p hp q hq eq
    obtain ⟨i,u⟩ := mem_filter.mp hp
    obtain ⟨j,v⟩ := mem_filter.mp hq
    have l := left _ (h p i).1
    have l' := left _ (h q j).1
    have m := top _ (h p i).2.1
    have m' := top _ (h q j).2.1
    simp only [f,Prod.mk.injEq,color] at eq
    exact same (by omega) (by omega) eq.2
  have bound := card_le_card sub
  rwa [card_image_of_injOn inj,card_product,show ({0,1} : Finset ℤ).card = 2 by decide] at bound

private theorem shrink {a b c u v : ℤ}
    (step : u ≤ v+2*c)
    (ih : 2*v + (a-1+(b-1)-c)^2 ≤ 4*(a-1)*(b-1)) :
    2*u + (a+b-c)^2 ≤ 4*a*b := by
  linarith

theorem triangle {S : Finset Site} {X Y Z : Finset ℤ} (h : inside S X Y Z)
    (ha : X.card ≤ Y.card + Z.card) (hb : Y.card ≤ X.card + Z.card)
    (hc : Z.card ≤ X.card + Y.card) :
    2*(S.card:ℤ) + ((X.card:ℤ) + Y.card - Z.card)^2 ≤ 4*X.card*Y.card := by
  by_cases close : X.card + Y.card ≤ Z.card + 1
  · by_cases eq : X.card+Y.card = Z.card
    · have k := box h
      have d : (X.card:ℤ) + Y.card - Z.card = 0 := by omega
      rw [d]
      zify at k
      linarith
    have neX : X.Nonempty := card_pos.mp (by omega)
    have neY : Y.Nonempty := card_pos.mp (by omega)
    have strict : S.card < 2*X.card*Y.card := by
      apply lt_of_not_ge
      intro all
      have := full h neX neY all
      omega
    have d : (X.card:ℤ) + Y.card - Z.card = 1 := by omega
    rw [d]
    have step : (S.card:ℤ)+1 ≤ 2*X.card*Y.card := by exact_mod_cast strict
    linarith
  have neX : X.Nonempty := card_pos.mp (by omega)
  have neY : Y.Nonempty := card_pos.mp (by omega)
  let a := X.min' neX
  let b := Y.max' neY
  let G (p : Site) := p.x = a ∨ p.y = b
  let S' := S.filter (fun p => ¬ G p)
  have sub : inside S' (X.erase a) (Y.erase b) Z := by
    intro p m
    obtain ⟨i,j⟩ := mem_filter.mp m
    obtain ⟨x,y,z⟩ := h p i
    exact ⟨mem_erase.mpr ⟨fun e => j (.inl e),x⟩,
           mem_erase.mpr ⟨fun e => j (.inr e),y⟩,z⟩
  have ca : (X.erase a).card = X.card - 1 := card_erase_of_mem (X.min'_mem _)
  have cb : (Y.erase b).card = Y.card - 1 := card_erase_of_mem (Y.max'_mem _)
  have ih := triangle sub (by omega) (by omega) (by omega)
  have ax : ((X.erase a).card:ℤ) = (X.card:ℤ)-1 := by omega
  have by' : ((Y.erase b).card:ℤ) = (Y.card:ℤ)-1 := by omega
  rw [ax,by'] at ih
  apply shrink _ ih
  have outer : (S.filter G).card ≤ 2*Z.card :=
    fringe h (fun x i => X.min'_le x i) (fun y i => Y.le_max' y i)
  have whole : (S.filter G).card + S'.card = S.card := card_filter_add_card_filter_not G
  omega
termination_by X.card
decreasing_by
  exact card_erase_lt_of_mem (X.min'_mem neX)

theorem box_yz (h : inside S X Y Z) : S.card ≤ 2*Y.card*Z.card := by
  rw [←pair_card]
  refine card_le_card_of_injOn (fun p => (p.y,p.z,color p)) ?_ ?_
  · intro p mem
    exact mem_product.mpr ⟨(h p mem).2.1,
      mem_product.mpr ⟨(h p mem).2.2,by simpa using tone p⟩⟩
  intro p _ q _ e
  simp only [Prod.mk.injEq,color] at e
  exact same (by omega) e.1 e.2.1

theorem box_zx (h : inside S X Y Z) : S.card ≤ 2*Z.card*X.card := by
  rw [←pair_card]
  refine card_le_card_of_injOn (fun p => (p.z,p.x,color p)) ?_ ?_
  · intro p mem
    exact mem_product.mpr ⟨(h p mem).2.2,
      mem_product.mpr ⟨(h p mem).1,by simpa using tone p⟩⟩
  intro p _ q _ e
  simp only [Prod.mk.injEq,color] at e
  exact same e.2.1 (by omega) e.1

private theorem flat {a b c v : ℤ} (an : 0 ≤ a) (bn : 0 ≤ b)
    (long : a+b ≤ c) (cap : v ≤ 2*a*b) : 6*v ≤ (a+b+c)^2 := by
  nlinarith [sq_nonneg (a-b),sq_nonneg (a+b),sq_nonneg (c-(a+b))]

/-- This bound uses counts of occupied coordinate levels, not ranges.
    The projected sets need not be intervals. -/
theorem projections (h : inside S X Y Z) :
    6*(S.card:ℤ) ≤ ((X.card:ℤ)+Y.card+Z.card)^2 := by
  have na : (0:ℤ) ≤ X.card := by omega
  have nb : (0:ℤ) ≤ Y.card := by omega
  have nc : (0:ℤ) ≤ Z.card := by omega
  by_cases ax : X.card ≤ Y.card + Z.card
  · by_cases ay : Y.card ≤ X.card + Z.card
    · by_cases az : Z.card ≤ X.card + Y.card
      · have cut := triangle h ax ay az
        nlinarith [sq_nonneg ((X.card:ℤ)-Y.card),sq_nonneg ((X.card:ℤ)+Y.card-2*Z.card)]
      exact flat na nb (by omega) (by exact_mod_cast box h)
    have m := flat (v:=(S.card:ℤ)) (c:=Y.card) nc na (by omega) (by exact_mod_cast box_zx h)
    linarith
  have m := flat (v:=(S.card:ℤ)) (c:=X.card) nb nc (by omega) (by exact_mod_cast box_yz h)
  linarith

#print axioms same
#print axioms tone
#print axioms encoded
#print axioms pair_card
#print axioms cover
#print axioms box
#print axioms full
#print axioms fringe
#print axioms triangle
#print axioms box_yz
#print axioms box_zx
#print axioms projections
end HoneyArea
