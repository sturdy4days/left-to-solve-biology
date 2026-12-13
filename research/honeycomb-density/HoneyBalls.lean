import HoneyFaces
import Mathlib.Data.Int.Interval
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Ambient graph balls in the two-plane coordinate system. -/
namespace HoneyArea
open Finset

def dist (p : Site) : ℕ := p.x.natAbs + p.y.natAbs + p.z.natAbs

theorem compare_rad (p : Site) : 2 * rad p ≤ dist p + 1 ∧ dist p ≤ 2 * rad p + 1 := by
  have := p.valid
  unfold dist rad
  omega

def decode (u : ℤ × ℤ × ℤ) : Site :=
  ⟨u.1,u.2.1,(if u.2.2 = 0 then (0:ℤ) else (1:ℤ))-u.1-u.2.1,by split <;> omega⟩

theorem inverse_code (p : Site) : decode (code p) = p := by
  have := p.valid
  refine same rfl rfl ?_
  simp only [decode,code,color]
  rcases this with h|h <;> simp [h] <;> omega

def square (r : ℕ) : Finset Site :=
  (pairs (Icc (-(r:ℤ)) r) (Icc (-(r:ℤ)) r)).image decode

def Q (r : ℕ) := within (square r) r

theorem mem_Q {p : Site} {r : ℕ} : p ∈ Q r ↔ rad p ≤ r := by
  rw [Q,within,mem_filter]
  refine ⟨And.right, fun h => ⟨mem_image.mpr ⟨code p,?_,inverse_code p⟩,h⟩⟩
  have := tone p
  simp only [pairs,code,mem_product,mem_Icc,mem_insert,mem_singleton]
  unfold rad at h
  omega

def ball (t : ℕ) := (Q ((t+1)/2)).filter (fun p => dist p ≤ t)

theorem mem_ball {p : Site} {t : ℕ} : p ∈ ball t ↔ dist p ≤ t := by
  rw [ball,mem_filter,mem_Q]
  have := compare_rad p
  omega

def zero : Site := ⟨0,0,0,by decide⟩

/-- A path from zero using at most t steps. -/
def reached : ℕ → Site → Prop
  | 0, p => p = zero
  | t+1, p => reached t p ∨ ∃ q, edge p q ∧ reached t q

theorem neighbor_dist {p q : Site} (e : edge p q) : dist p ≤ dist q + 1 := by
  have := tone p
  rcases e with rfl|rfl|rfl <;> simp only [dist,X,Y,Z] <;> omega

theorem descend {p : Site} (h : p ≠ zero) : ∃ q, edge p q ∧ dist q + 1 = dist p := by
  have m : ¬(p.x = 0 ∧ p.y = 0 ∧ p.z = 0) :=
    fun k => h (same k.1 k.2.1 k.2.2)
  have c := p.valid
  by_cases a : dist (X p) + 1 = dist p
  · exact ⟨_,.inl rfl,a⟩
  by_cases b : dist (Y p) + 1 = dist p
  · exact ⟨_,.inr (.inl rfl),b⟩
  refine ⟨Z p,.inr (.inr rfl),?_⟩
  simp only [dist,X,Y,Z,color] at a b ⊢
  omega

theorem ambient (t : ℕ) (p : Site) : p ∈ ball t ↔ reached t p := by
  rw [mem_ball]
  induction t generalizing p with
  | zero =>
    rw [reached]
    constructor
    · intro h
      unfold dist at h
      exact same (by change p.x = 0;omega) (by change p.y = 0;omega) (by change p.z = 0;omega)
    rintro rfl
    decide
  | succ t ih =>
    rw [reached]
    constructor
    · intro h
      by_cases k : p = zero
      · subst p
        exact .inl ((ih zero).mp (Nat.zero_le _))
      obtain ⟨q,e,d⟩ := descend k
      exact .inr ⟨q,e,(ih _).mp (by omega)⟩
    rintro (h|⟨q,e,h⟩)
    · exact Nat.le.step ((ih _).mpr h)
    exact (neighbor_dist e).trans (Nat.succ_le_succ ((ih _).mpr h))

def sector (r : ℕ) := (Q r).filter (fun p => 0 < p.x ∧ p.y ≤ 0)

theorem sector_card (r : ℕ) : (sector r).card = 2*r*(r+1) := by
  have eq : (sector r).image code = pairs (Icc 1 (r:ℤ)) (Icc (-(r:ℤ)) 0) := by
    ext ⟨x,y,e⟩
    simp only [pairs,mem_product,mem_Icc,mem_insert,mem_singleton,mem_image,sector,
      mem_filter,mem_Q,code,Prod.mk.injEq,rad]
    constructor
    · rintro ⟨p,h,i,j,k⟩
      have := tone p
      omega
    rintro ⟨hx,hy,he⟩
    refine ⟨⟨x,y,e-x-y,by omega⟩,?_⟩
    simp [color]
    omega
  rw [← encoded (sector r),eq,pair_card,Int.card_Icc,Int.card_Icc]
  congr 2 <;> omega

def cycle3 (p : Site) : Site := ⟨p.z,p.x,p.y,by have := p.valid;omega⟩

theorem in_turn {p : Site} {r : ℕ} :
    p ∈ (sector r).image cycle3 ↔ rad p ≤ r ∧ 0 < p.y ∧ p.z ≤ 0 := by
  simp only [sector,mem_image,mem_filter,mem_Q]
  constructor
  · rintro ⟨a,ha,rfl⟩
    simp only [cycle3,rad] at ha ⊢
    omega
  intro h
  refine ⟨cycle3 (cycle3 p),?_,rfl⟩
  simp only [cycle3,rad] at h ⊢
  omega

theorem in_twice {p : Site} {r : ℕ} :
    p ∈ ((sector r).image cycle3).image cycle3 ↔ rad p ≤ r ∧ 0 < p.z ∧ p.x ≤ 0 := by
  rw [mem_image]
  constructor
  · rintro ⟨a,ha,rfl⟩
    rw [in_turn] at ha
    simp only [cycle3,rad] at ha ⊢
    omega
  intro h
  refine ⟨cycle3 (cycle3 p),in_turn.mpr ?_,rfl⟩
  simp only [cycle3,rad] at h ⊢
  omega

theorem size_Q (r : ℕ) : (Q r).card = 6*r*(r+1)+1 := by
  let A := sector r
  let B := A.image cycle3
  let C := B.image cycle3
  have parts (p : Site) :
      p ∈ A ∪ B ∪ C ↔ rad p ≤ r ∧ p ≠ zero := by
    have eq : p = zero ↔ p.x = 0 ∧ p.y = 0 ∧ p.z = 0 :=
      ⟨by rintro rfl; exact ⟨rfl,rfl,rfl⟩,fun k => same k.1 k.2.1 k.2.2⟩
    have := p.valid
    unfold C B A
    rw [mem_union,mem_union,in_twice,in_turn,sector,mem_filter,mem_Q,ne_eq,eq]
    omega
  have all : Q r = insert zero (A ∪ B ∪ C) := by
    ext p
    rw [mem_Q,mem_insert,parts]
    by_cases h : p = zero
    · subst p
      exact iff_of_true (Nat.zero_le _) (.inl rfl)
    simp [h]
  have nz : zero ∉ A ∪ B ∪ C := fun h => (parts zero |>.mp h).2 rfl
  have ab : Disjoint A B := Finset.disjoint_left.mpr (fun _ i j => by
    have h := mem_filter.mp i
    have k := in_turn.mp j
    omega)
  have bc : Disjoint (A ∪ B) C := by
    refine Finset.disjoint_left.mpr (fun _ i j => ?_)
    have k := in_twice.mp j
    rcases mem_union.mp i with u|v
    · have := mem_filter.mp u
      omega
    have := in_turn.mp v
    omega
  have inj : Function.Injective cycle3 :=
    fun p q h => by simpa only [show ∀ p, cycle3 (cycle3 (cycle3 p)) = p from fun _ => rfl]
      using congrArg (fun u => cycle3 (cycle3 u)) h
  rw [all,card_insert_of_notMem nz,card_union_of_disjoint bc,card_union_of_disjoint ab]
  unfold C B A
  simp only [card_image_of_injective _ inj,sector_card]
  ring

#print axioms compare_rad
#print axioms inverse_code
#print axioms mem_Q
#print axioms mem_ball
#print axioms neighbor_dist
#print axioms descend
#print axioms ambient
#print axioms sector_card
#print axioms in_turn
#print axioms in_twice
#print axioms size_Q
end HoneyArea
