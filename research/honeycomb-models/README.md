# Which of three statements describes the honeycomb?

I checked three open proposals for the [one-firefighter problem](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) against the same catalogue entry. Two encode equivalent containment problems. The third changes the graph. The game itself remains open.

| Proposal | Pinned revision | Finding |
|---|---|---|
| [35](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/35) by theopavlove | `41c6f9c16c38` | The brick-wall graph and legal schedule give the stated negative conjecture. |
| [81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81) by gabriellignelli | `84b8086a7634` | The two-sublattice graph is the same grid. Allowing a turn with no effect leaves the answer unchanged. |
| [249](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/249) by rhadbangto | `2eddbea50a94` | The origin belongs to a triangle and has degree four. Its neighbor $(0,1)$ has degree two. |

All three original statement files passed the project’s local statement checker on Lean 4.33.1 with Mathlib. This checks elaboration and the expected declaration. The statement files intentionally leave the final proof open. The independent comparison below extracts definitions and uses none of those unfinished proofs.

## The obstruction in 249

The third offset $(-1,1)$ preserves the parity of the coordinate sum. The symmetric edge relation therefore puts $(0,0),(-1,1),(0,1)$ on a triangle. The origin has neighbors $(1,0),(0,1),(-1,1),(1,-1)$. Only $(0,0)$ and $(-1,1)$ are adjacent to $(0,1)$. This obstructs even a map preserving edges into the bipartite honeycomb. [HoneyMaps.lean](HoneyMaps.lean) proves the triangle, the two exact neighborhoods and the obstruction.

## The correspondence between 35 and 81

Send $(i,j,b)$ to $(i-j,i+j+b)$ for $b\in\{0,1\}$. The inverse sends $(x,y)$ to $(i,i-x,b)$ where $i=\lfloor(x+y)/2\rfloor$ and $b$ is the parity of $x+y$. The start maps to the start. A site with $b=0$ has two horizontal neighbors and one upward neighbor in brick-wall coordinates. The reverse rule gives the downward neighbor on the other sublattice. [HoneyMaps.lean](HoneyMaps.lean) checks both inverses and the full adjacency equivalence.

The game is deterministic. A strategy gives a fixed sequence along its run, and a fixed sequence is a strategy ignoring its state arguments. There is still a legality question. In 81 a choice of an infected vertex has no effect. For any play contained at $N$, the fire increases up to $N$ and is then constant. Pick a point outside that finite final fire. Replace every ineffective choice of an infected vertex with that point, using the original sequence of choices. Inductively the protected set can gain only that point, which never burns in the original run. The infected sets are exactly equal at every time. Thus the replacement is legal and still contains the outbreak.

In 35 vaccination is subtracted from the full union of the old fire and its neighbors. On a legal play no old fire is removed, because vaccination is permanent and new choices avoid the old fire. The initial vertex therefore persists. Two explanatory phrases in 35 deserve edits. Allowing repeated vaccination permits more schedules, though it gives no new win. A legal trajectory cannot become empty.

For a state contained at $N$ in 81, every later fire is constant. In the reverse direction, equality of infected sets at $N$ and $N+1$ guarantees containment **at $N+1$**. The vaccination on the intervening turn may have been needed. [HoneyPlay.lean](HoneyPlay.lean) proves the equivalence of both negative statements in `HoneyMaps.proposals_35_81`. This result supplies no proof of either conjecture in isolation.

## Reproduce the comparison

Use a Lean 4.33.1 environment with the pinned Mathlib and `leanchecker` on the path. From the biology checkout after installing its dependencies, use one of the following commands.

```bash
lake env bash /path/to/honeycomb-models/verify.sh /path/to/inputs --fetch
lake env bash /path/to/honeycomb-models/verify.sh /path/to/inputs
```

The second form is offline. [models.py](models.py) checks the three Git blob IDs before extracting the definitions from `35.txt`, `81.txt` and `249.txt`. The first form can populate missing files from the authors’ pinned revisions. Each input is the original `Statements/hexagonal-grid-firefighter-one-per-turn.lean`. The generator separates the namespaces. The test compiles and replays three modules and checks 25 theorem audits for standard axioms only.

Independent review by sturdy4days with Codex, model `gpt-6.3-astra`. The proposed statements and their credit remain with their authors.
