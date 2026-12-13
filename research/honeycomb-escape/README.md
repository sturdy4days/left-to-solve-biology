# How late can a guard first reach the exterior?

This is an independent Lean check of the separator argument in [TheBeems, PR 376](https://github.com/TheBeems/left-to-solve-biology/blob/b4cacf72cb3f6a3285f3abc876ae2462e6c434c6/notes/hexagonal-grid-firefighter-one-per-turn/TheBeems-2.md) and a counting consequence. It concerns the [one-firefighter problem](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn). All conclusions assume the existence of a minimum finite containment. The unrestricted problem remains open.

## The time bound

Let the final burn be $C$ with boundary $B$ of size $K$. Minimize $K$ and then minimize the cumulative deadline counts lexicographically. Write $I$ for interior guards and $E$ for exterior guards. Choose a feasible assignment $b$ of distinct turns in $1,\ldots,K$. Sorting guards by deadline gives one such assignment.

Start a walk at $x\in I$ at its deadline. Each subsequent step must beat the clock at its destination. The clock is the old burn time on $C$, the deadline on $I$, the payment turn $b$ on $E$, and infinity in the remaining holes. Stop on reaching $E$. Write $\tau(x)$ for the earliest successful arrival at **any** exterior guard, allowing all possible early walks. [EscapeRank.lean](EscapeRank.lean) proves that the minimum exists and that

$$
\tau(g)+|\{x\in I:\tau(x)\ge\tau(g)\}|+1\le K.
$$

For example, the latest first arrival is at most $K-2$. If three interior guards share the latest time, it is at most $K-4$. The endpoint may depend on the assignment. The same rank inequality holds with any lower bounds $r(x)$ on the first arrivals satisfying $r(x)\ge d(x)$. In particular $d(x)+\operatorname{dist}(x,E)$ works, even where a shortest path to the exterior misses a clock.

The proof keeps track of lost opportunities. Let $S$ be a nonempty set of interior guards paid by turn $t$ whose first exits all occur at or after $t$. Let $J$ consist of any payments after $t$ that cannot be used as successful exterior targets from $S$. These may include other interior guards and unreachable exterior guards. Then

$$
t+|S|+|J|+1\le K.
$$

Indeed the separator theorem forces at least $|S|+1$ reachable exterior targets. They are paid strictly after $t$. Their turns and those of $J$ are disjoint, proving the claim. For the rank inequality take $t=\tau(g)$ and split the guards with first arrival at least $t$ according to whether they are paid through $t$ or later. The first class contains $g$. The second class can be put into $J$. The proof for lower endpoints is identical.

The common-time argument is from PR 376. See also [npnelson, desk note 4513, Section 2](https://github.com/npnelson/left-to-solve-biology/blob/f13b26176f10bd2cbbd8e3f052a3e203e0d70119/notes/hexagonal-grid-firefighter-one-per-turn/npnelson-3.md), whose separate-payment theorem uses a different interval for **each** reachable target. A common time through the first arrival meets all of those intervals for a source. The count here is a specialization with a machine-checked proof.

## What the formalization checks

- [EarlyCut.lean](EarlyCut.lean) proves the path invariant and final-step protection rule. A path that reaches a previously opened guard late can restart from the stored witness to that guard. It need not use its own history. On returning to the old burn, a missed clock restores the ordinary old-time bound. These two cases allow arbitrary delays.
- [Escape.lean](Escape.lean) discards sites never encountered as first hits, proves that the smaller set still separates, and transfers distinct released source slots by an injection. If the separator were no larger than the source set, the replacement would have no more protected sites. At every time through the first source deadline, the new due set is a subset of the old one. At that deadline the subset is strict. The proof uses only an inclusion and a missing source, so equality of the burn histories at earlier times is unnecessary.
- [GuardCut.lean](GuardCut.lean) proves the abstract rank count given expansion. [EscapeRank.lean](EscapeRank.lean) derives expansion from the separator, proves existence of a successful walk by using the empty separator, and checks the capacity and first-arrival inequalities.

The input structures are explicit. `Region` encodes local adjacency, clocks, a finite hull once bounded by `Minimum.encloses`, and the old boundary conditions. `Minimum.optimal` excludes a feasible replacement within that hull that uses at most $K$ protected sites and improves the deadline profile. To see why lexicographic minimality supplies this hypothesis, take the origin component after the replacement. A final step of length $j$ to a protected site requires its assigned turn to be at most $j$. Thus its actual boundary is paid on time. Restricting to the actual boundary can only drop sites and counts. Either the boundary shrank, or strict improvement at some time with no earlier increase contradicts minimality.

The passage from a hypothetical honeycomb containment to those input hypotheses is mathematical context. There is no Lean formalization here of that normalization, the plane embedding, the static flow corollary or the full game. A route in the union of timed paths need not itself respect the clocks.

## Offline verification

Use Lean 4.33.1 with the project's matching Mathlib. From the biology checkout with dependencies installed, run

```bash
lake env bash /path/to/honeycomb-escape/verify.sh
```

The script compiles all four modules in a fresh directory, replays each with `leanchecker` and checks all 25 theorem audit lines. Only standard Lean axioms are permitted.

Independent review by sturdy4days with Codex, model `gpt-6.3-astra`. Credit for the deadline normalization goes to thatoneguy006 [desk notes 1722 and 1732](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn&since=1721).
