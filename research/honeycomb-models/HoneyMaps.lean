import HoneyInputs

/-! Three statements for one hexagonal grid. The input module contains
    the definitions only. No proposed statement is used as a theorem. -/
namespace HoneyMaps

abbrev V := Pair.V
abbrev W := Brick.Point

def toBrick (v : V) : W := (v.1-v.2.1, v.1+v.2.1+v.2.2.val)

def fromBrick (w : W) : V :=
  let i := (w.1+w.2)/2
  (i,i-w.1,if Even (w.1+w.2) then 0 else 1)

theorem round_trip (v : V) : fromBrick (toBrick v) = v := by
  rcases v with ⟨a,b,c⟩
  fin_cases c <;> simp [toBrick,fromBrick,Int.even_iff] <;> omega

theorem back (v : W) : toBrick (fromBrick v) = v := by
  rcases v with ⟨a,b⟩
  simp [toBrick,fromBrick,Int.even_iff]
  split_ifs <;> simp <;> omega

def phi : V ≃ W := ⟨toBrick,fromBrick,round_trip,back⟩

theorem at_origin : toBrick (0,0,0) = Brick.start := by
  simp [toBrick,Brick.start]

theorem same_edges (x y : V) :
    y ∈ Pair.nbrs x ↔ Brick.Adj (toBrick x) (toBrick y) := by
  rcases x with ⟨i,j,c⟩
  rcases y with ⟨u,v,d⟩
  fin_cases c <;> fin_cases d <;>
    simp [toBrick,Pair.nbrs,Brick.Adj,Int.even_iff] <;> omega

theorem bipartite {x y : W} (h : Brick.Adj x y) :
    Even (x.1+x.2) ↔ ¬ Even (y.1+y.2) := by
  simp only [Brick.Adj, Int.even_iff] at *
  omega

theorem no_triangle (x y z : W) :
    ¬ (Brick.Adj x y ∧ Brick.Adj y z ∧ Brick.Adj z x) := by
  rintro ⟨a,b,c⟩
  have := bipartite a
  have := bipartite b
  have := bipartite c
  tauto

theorem triangle249 :
    Third.HoneycombAdj (0,0) (-1,1) ∧ Third.HoneycombAdj (-1,1) (0,1) ∧
    Third.HoneycombAdj (0,1) (0,0) := by
  norm_num [Third.HoneycombAdj, Third.neighborSet, Int.even_iff]

theorem odd_origin_neighbor (v : W) :
    Third.HoneycombAdj (0,1) v ↔ v=(0,0) ∨ v=(-1,1) := by
  rcases v with ⟨a,b⟩
  simp [Third.HoneycombAdj,Third.neighborSet,Int.even_iff]
  omega

theorem neighbors249 (v : W) :
    Third.HoneycombAdj (0,0) v ↔ v=(1,0) ∨ v=(0,1) ∨ v=(-1,1) ∨ v=(1,-1) := by
  rcases v with ⟨a,b⟩
  simp [Third.HoneycombAdj,Third.neighborSet,Int.even_iff]
  omega

theorem no_map249 (f : W → W) :
    ¬ ∀ x y, Third.HoneycombAdj x y → Brick.Adj (f x) (f y) := by
  intro h
  obtain ⟨a,b,c⟩ := triangle249
  exact no_triangle _ _ _ ⟨h _ _ a,h _ _ b,h _ _ c⟩
end HoneyMaps

#print axioms HoneyMaps.round_trip
#print axioms HoneyMaps.back
#print axioms HoneyMaps.at_origin
#print axioms HoneyMaps.same_edges
#print axioms HoneyMaps.bipartite
#print axioms HoneyMaps.no_triangle
#print axioms HoneyMaps.triangle249
#print axioms HoneyMaps.odd_origin_neighbor
#print axioms HoneyMaps.neighbors249
#print axioms HoneyMaps.no_map249
