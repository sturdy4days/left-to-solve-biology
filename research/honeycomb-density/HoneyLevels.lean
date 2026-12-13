import HoneyMirror

/-! An island reaching across a level has to pay for two guards
    there. No planarity or contour hypothesis is required. -/
namespace HoneyArea
open Finset

def linked (D : Finset Site) :=
  ∀ P : Site → Prop, ∀ a ∈ D, ∀ b ∈ D, P a → ¬ P b →
    ∃ u ∈ D, ∃ v ∈ D, P u ∧ ¬ P v ∧ edge u v

variable {D : Finset Site} {a b : Site} {r : ℤ}

theorem across (link : linked D) (ha : a ∈ D) (hb : b ∈ D)
    (lo : a.x ≤ r) (hi : r < b.x) :
    ∃ u ∈ D, ∃ v ∈ D, u.x = r ∧ v.x = r+1 ∧ color u = 0 ∧ color v = 1 := by
  obtain ⟨u,hu,v,hv,l,h,e⟩ := link (fun p => p.x ≤ r) a ha b hb lo (not_le.mpr hi)
  have m := u.valid
  refine ⟨u,hu,v,hv,?_⟩
  rcases e with rfl|rfl|rfl <;> simp only [X,Y,Z,color] at * <;> omega

def downX (p : Site) := if color p = 0 then Z p else Y p

theorem downX_spec (p : Site) :
    edge p (downX p) ∧ (downX p).x = p.x ∧ rankX (downX p) < rankX p := by
  unfold downX
  refine ⟨by split <;> simp [edge],by split <;> rfl,?_⟩
  have h := tone p
  split <;> simp only [rankX,Z,Y] <;> omega

def line (A : Finset Site) (i : ℤ) := A.filter (fun p => p.x = i)
def over (A : Finset Site) (i : ℤ) := A.filter (fun p => i < p.x)

theorem last_guard (ha : a ∈ D) :
    ∃ u ∈ line (rim D) a.x, ∀ v ∈ line D a.x, rankX v ≤ rankX u := by
  have ne : (line D a.x).Nonempty := ⟨a,mem_filter.mpr ⟨ha,rfl⟩⟩
  obtain ⟨p,hp,last⟩ := exists_max_image _ rankX ne
  obtain ⟨m,eq⟩ := mem_filter.mp hp
  refine ⟨p,mem_filter.mpr ⟨contact.mpr ⟨m,stepX p,moveX p,?_⟩,eq⟩,last⟩
  intro h
  exact (upX p).not_ge (last _ (mem_filter.mpr ⟨h,(fixX _).trans eq⟩))

theorem first_guard (ha : a ∈ D) :
    ∃ u ∈ line (rim D) a.x, ∀ v ∈ line D a.x, rankX u ≤ rankX v := by
  have ne : (line D a.x).Nonempty := ⟨a,mem_filter.mpr ⟨ha,rfl⟩⟩
  obtain ⟨p,hp,first⟩ := exists_min_image _ rankX ne
  obtain ⟨m,eq⟩ := mem_filter.mp hp
  have k := downX_spec p
  refine ⟨p,mem_filter.mpr ⟨contact.mpr ⟨m,downX p,k.1,?_⟩,eq⟩,first⟩
  intro h
  exact k.2.2.not_ge (first _ (mem_filter.mpr ⟨h,k.2.1.trans eq⟩))

theorem two_guards (link : linked D) (ha : a ∈ D) (hb : b ∈ D)
    (lo : a.x < r) (hi : r < b.x) : 2 ≤ (line (rim D) r).card := by
  obtain ⟨u,hu,_,_,ux,_,cu,_⟩ := across link ha hb lo.le hi
  obtain ⟨_,_,v,hv,_,vx,_,cv⟩ := across (r:=r-1) link ha hb (by omega) (by omega)
  obtain ⟨w,hw,first⟩ := first_guard hu
  obtain ⟨z,hz,last⟩ := last_guard hu
  rw [ux] at hw hz first last
  have distinct : w ≠ z := by
    intro eq
    have lum : u ∈ line D r := mem_filter.mpr ⟨hu,ux⟩
    have lvm : v ∈ line D r := mem_filter.mpr ⟨hv,by omega⟩
    have m := first _ lum
    have n := first _ lvm
    have k := last _ lum
    have l := last _ lvm
    rw [eq] at m n
    unfold color at cu cv
    unfold rankX at m n k l
    omega
  have sub : ({w,z} : Finset Site) ⊆ line (rim D) r := by
    intro p h
    simp only [mem_insert,mem_singleton] at h
    rcases h with rfl|rfl <;> assumption
  simpa [distinct] using card_le_card sub

theorem over_succ (A : Finset Site) (t : ℤ) :
    (over A t).card = (line A (t+1)).card + (over A (t+1)).card := by
  have eq : over A t = line A (t+1) ∪ over A (t+1) := by
    ext p
    simp only [over,line,mem_filter,mem_union]
    constructor
    · rintro ⟨m,lo⟩
      by_cases h : p.x = t+1
      · exact .inl ⟨m,h⟩
      exact .inr ⟨m,by omega⟩
    rintro (⟨m,h⟩|⟨m,h⟩) <;> exact ⟨m,by omega⟩
  rw [eq,card_union_of_disjoint]
  exact disjoint_left.mpr (fun _ u v => (mem_filter.mp v).2.ne (mem_filter.mp u).2.symm)

private theorem tail_aux (link : linked D) (ha : a ∈ D) (hb : b ∈ D)
    (n : ℕ) (lo : a.x ≤ r) (gap : b.x-r = (n:ℤ)+1) :
    2*n+1 ≤ (over (rim D) r).card := by
  induction n generalizing r with
  | zero =>
    obtain ⟨p,h,_⟩ := last_guard hb
    obtain ⟨m,eq⟩ := mem_filter.mp h
    exact card_pos.mpr ⟨p,mem_filter.mpr ⟨m,by omega⟩⟩
  | succ n ih =>
    have step := ih (r:=r+1) (by omega) (by omega)
    have two := two_guards (r:=r+1) link ha hb (by omega) (by omega)
    rw [over_succ]
    omega

theorem tail (link : linked D) (ha : a ∈ D) (hb : b ∈ D) (lo : a.x ≤ r) :
    2*(b.x-r) ≤ ((over (rim D) r).card:ℤ)+1 := by
  by_cases h : r < b.x
  · have u := tail_aux link ha hb (b.x-r-1).toNat lo (by omega)
    omega
  omega

/-- Cost of all internal guards retained on the near side of a cut. -/
theorem debit (link : linked D) (ha : a ∈ D) (hb : b ∈ D) (lo : a.x ≤ r) :
    ((leftPart r (rim D)).card:ℤ) + 2*(b.x-r) ≤ ((rim D).card:ℤ)+1 := by
  have comp : over (rim D) r = (rim D).filter (fun p => ¬ p.x ≤ r) := by
    simp [over,not_le]
  have h := tail link ha hb lo
  rw [comp] at h
  have e := card_filter_add_card_filter_not (s:=rim D) (fun p => p.x ≤ r)
  unfold leftPart
  omega

#print axioms across
#print axioms downX_spec
#print axioms last_guard
#print axioms first_guard
#print axioms two_guards
#print axioms over_succ
#print axioms tail
#print axioms debit
end HoneyArea
