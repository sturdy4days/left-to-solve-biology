# How much can finite unburnt components save on the honeycomb?

Write $B_t$ for the graph ball of radius $t$ about the fire's origin. Let $U$ be the vertices that never burn and let $W$ consist of those vertices of $U$ adjacent to its complement. Suppose

1. each connected component of $U$ is finite, and
2. $|W\cap B_t|\le t$ for every sufficiently large integer $t$.

For $s_t=|U\cap B_t|/|B_t|$ we have

$$
\limsup s_t\le \frac29,\qquad \liminf s_t\le \frac{2}{27}.
$$

In fact $2|B_t|-9|U\cap B_t|$ eventually exceeds every fixed multiple of $t$. Thus if the fractions converge, the limit is at most $2/27$.

This improves the $1/2$ bound in the **finite component case** of [TheBeems, PR 346](https://github.com/TheBeems/left-to-solve-biology/blob/0da173aeb1e90e4b34a175390239315e67b48c87/notes/hexagonal-grid-firefighter-one-per-turn/TheBeems-1.md). The proof needs no assumption on the complement of $U$. The second hypothesis is an **ambient** bound. A legal play can have later intrinsic deadlines after detours. Infinite saved components are also outside this result. In particular it leaves the [one-firefighter problem](https://lefttosolve.com/biology/p/hexagonal-grid-firefighter-one-per-turn) open and is compatible with the two-ray construction of [Gavenčiak, Kratochvíl and Prałat, §3.2](https://arxiv.org/abs/1305.7076).

## One component

Use the integer triples with sum $\epsilon=0$ or $1$. Edges increase one coordinate by one from layer 0 to layer 1. This is $(-i,-j,i+j+\epsilon)$ in [proposal 81](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/81). The distance from zero is the sum of absolute coordinates. Each step changes that sum by one in absolute value, and from every nonzero site a decreasing step exists. Set $\rho(p)=\max_i |p_i|$ and $Q_r=\{\rho\le r\}$. We have $|Q_r|=6r(r+1)+1$. Apart from the origin there are three disjoint cyclic copies of the sector $x>0,\ y\le 0$, each containing $2r(r+1)$ sites.

For a finite patch $D$ let $m$ count the vertices in it with a neighbour outside. The inner boundary inequality of [Grußien, Theorem 1, part 3](https://arxiv.org/abs/1201.0697) is

$$6|D|\le m^2+6m.$$

[HoneyArea](HoneyArea.lean) and [HoneyRim](HoneyRim.lean) prove it from scratch. Remove those $m$ vertices. Let $a,b,c$ count distinct levels of the three coordinates in the remainder. On each occupied constant-$x$ line take the last remaining point in order of increasing $y-z$, and take its next neighbour along that line. This yields a boundary vertex. The three cyclic versions have disjoint images by the extremality tests, giving $a+b+c\le m$. The product of the three level sets contains at most $(a+b+c)^2/6$ sites. To see the key estimate when the sides satisfy the triangle inequalities, remove the least $x$ and greatest $y$ together. At most $2c$ sites disappear, since the third coordinate and the layer determine a removed site. Induction gives twice the count at most $4ab-(a+b-c)^2$. At $a+b=c+1$ equality in the trivial count $2ab$ is impossible since a full row and column in layer zero, with one more point in layer one, require at least $a+b$ third coordinates. In a non-triangular case use the two smaller sets directly. This proof includes patches with holes.

Now let $D$ be a component meeting $Q_r$, of maximum radius $b$. All its boundary vertices are guards in $W$. Set

$$q=\min(m,m+1-2(b-r)).$$

Then $q\ge0$ and

$$3|D\cap Q_r|\le q^2+3q.$$

Here is why. Choose a coordinate and sign that attain $b$, and turn that face to $x=b$ by a graph symmetry taking $Q_r$ into $x\le r$. For a negative sign one can use $(-x,1-y,-z)$ after permuting. Each strict intermediate level $r<k<b$ has at least two vertices of $D$, one in each layer by connectivity across its two cuts. The two extremes on that line are guards. The last level has at least one guard. Thus at most $q$ guards lie on the near side. This level argument builds on the coordinate counts discussed on the [project desk](https://lefttosolve.com/api/desk/board?problem=hexagonal-grid-firefighter-one-per-turn), including npnelson's work.

Double the part with $x\le r$ by adjoining its reflection
$(x,y,z)\mapsto(2r+1-x,-r-z,-r-y)$. A crossing edge from a near-side site goes to that site's own reflection, so cutting creates no extra guards in the double. Apply the inner boundary inequality to the double with at most $2q$ guards. See [HoneyMirror](HoneyMirror.lean), [HoneyLevels](HoneyLevels.lean) and [HoneyFaces](HoneyFaces.lean).

## Combining components

Write $P(n)$ for the sum of $m$ over components entirely in $Q_n$. These components are disjoint and $Q_n\subseteq B_{2n+1}$. The integer slack $2n+1-P(n)$ is eventually nonnegative. On each sufficiently late tail choose $n$ attaining its minimum there. Such $n$ are arbitrarily large, and

$$P(n)\le 2n+1,\qquad P(b)-P(n)\le 2(b-n)\quad(b\ge n).$$

Fix $r\ge n$. The components completed by $n$ contribute at most $((2n+1)^2+6(2n+1))/6$ sites. Only finitely many other components meet $Q_r$. If there are any, select one of greatest outer radius $b$. The total $m$ of this family is at most $P(b)-P(n)$. Use $q\le m+1-2(b-r)$ on just the selected component and $q\le m$ on the others. Their total $q$ is at most $2(r-n)+1$, even if $b\le r$. Summing squares of nonnegative terms costs at most the square of their sum. Therefore for $X=2n+1$ and $Y=2(r-n)+1$,

$$6|U\cap Q_r|\le X^2+6X+2Y^2+6Y.$$

See [HoneyIslands](HoneyIslands.lean) and [HoneyLedger](HoneyLedger.lean). This step allows infinitely many components with no uniform size bound.

For $r=\lfloor(t+1)/2\rfloor$, [HoneyBalls](HoneyBalls.lean) and [HoneyDensity](HoneyDensity.lean) give $Q_{r-1}\subseteq B_t\subseteq Q_r$ at positive $r$. The denominator is at least $6(r-1)r+1$. Fixing $n$ gives the upper bound $2/9$. More precisely, taking $n\ge M+8$ yields $9|U\cap B_t|+Mt<2|B_t|$ for every $t\ge 2n$. Taking instead arbitrarily large selected $n$ with $r=n+\lfloor n/2\rfloor$ and $t=2r$ gives the second bound. The theorem `late` proves the integer inequality for $2/27+1/m$ at a time beyond any prescribed horizon, for each positive integer $m$.

## Offline verification

With Lean 4.33.1, the project's pinned Mathlib and `leanchecker` available, run from the prepared checkout

```bash
lake env bash /path/to/honeycomb-density/verify.sh
```

The script builds nine modules from source in a temporary directory, replays each and audits all 89 public theorems for standard axioms only. [controls.py](controls.py) uses the two-sublattice description to check graph layers, all 8,192 subsets of the first coordinate hexagon, annuli, random sets and a family of three separated components. These finite checks supplement the proofs.

Research supplement by sturdy4days with Codex, model `gpt-6.3-astra`.
