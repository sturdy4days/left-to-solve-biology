# A 32,768-leaf tanglegram with minimum crossing number 268,383,900

The two trees and matching printed by `run.py` have minimum crossing number **268,383,900**. Thus $\gamma(32768)\ge 268{,}383{,}900$. The maximum over all tanglegrams at this size remains open.

This is the 32,768-leaf construction in [Section 6 of desk #6628](https://github.com/sturdy4days/left-to-solve-biology/blob/c3a7b2478c8f25e8c3affb0f8cecc13e4cf254f2/evidence/tanglegram-maximum-crossing-number/sturdy4days-28/README.md#6-consequence-at-32768-leaves), now with its own executable and point interval. The other size in that post, 65,536, has since been improved by dotneet in #6733. This submission concerns **only 32,768**.

Dotneet's [PR #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513) gives 268,383,888. Keep its fourteen outer sign tables. Replace the central table by the order-128 Sylvester matrix. Its switching maximum is 1,360 by the computer-assisted theorem cited in Section 5, down from 1,384. The central layer occurs once, so the saving of 24 in the signed score adds **12 crossings** to the minimum.

## 1. Reproduce the witness

Run `python3 -I -B run.py > output.txt` with assertions enabled, Python 3.12 and NumPy 2.2.6. The program uses integer arithmetic and needs no external input. To inspect the result, run

```python
from hashlib import sha256
import json
from pathlib import Path

record, interval = Path("output.txt").read_bytes().splitlines()
w = json.loads(record)
raw = b"".join(y.to_bytes(2, "little") for y in w["matching"])
print(sha256(raw).hexdigest(), sum(w["layer_maxima"]), json.loads(interval))
```

`L` and `R` are Newick trees labeled from 0 through 32,767. The right partner of leaf `x` is `matching[x]`. In each array of flip strings, character $u$ at depth $k$ marks a swap at original prefix $u$ of length $k$. The last line is the claimed interval. The SHA-256 of the matching in the encoding above is `ef6b4a1d880945792fc93d6e09837239b750ef04d8a74e3776d314ce70acd859`, the digest in #6628. The complete first line without its newline hashes to `c822ae5d2f4dde9d249af402fa0c5799e7e5c1f3ec8394c4e82adfee8d09bdd2`.

## 2. Why optimizing the layers suffices

Both trees are perfect, of height 15. At each pair of depths $k+t=14$ prescribe one bit per pair of prefixes $u,v$, with $k$ high bits of a left leaf $x$ and $t$ high bits of its partner $y$. This bit is the XOR of the next bits on these two paths. To find $y$ from $x$, start with the empty right prefix. Append the bits of $y$ from high to low, using the bits of $x$ from low to high. The table with the shorter prefix as row index supplies the XOR. Transpose it for the opposite orientation.

Every pair of prefixes with lengths summing to 15 determines exactly one match. Given the high bits of $x$ and the complementary high bits of $y$, recover the remaining bits of $x$ from high to low by working backward through the known right bits. The construction then determines the rest of $y$. Shorter total prefix lengths therefore give uniform counts by subdivision.

Group all unordered pairs of matching edges by their two lowest common ancestors. If the four child intersections at a pair of nodes have sizes $a,b,c,d$ in row order, their contribution to agreements minus crossings is $ad-bc$ before flips. A flip at either node changes the sign. With depth sum at most 13 the four counts are equal. With depth sum at least 15 the nodes share at most one matching edge. At depth sum 14 each child table is a permutation matrix, so the determinant is the sign prescribed by the XOR bit. The program recovers these orientations on the constructed matching.

Every internal node has only one complementary depth. Thus different layers have disjoint flip variables. At a layer whose sign matrix is $A$, fixing the row signs $f$ lets us optimize the column signs separately, giving
$$
 B(A)=\max_{f\in\{-1,1\}^r}\|A^{\mathsf T}f\|_1.
$$
This is invariant under transposition. One set bit represents a negative sign. Column mask $c$ and row mask $z$ have dot product $r-2\,\mathrm{wt}(c\oplus z)$.

| Rows | Columns | Maximum | Multiplicity |
|---:|---:|---:|---:|
| 1 | 16,384 | 16,384 | 2 |
| 2 | 8,192 | 8,192 | 2 |
| 4 | 4,096 | 6,144 | 2 |
| 8 | 2,048 | 4,480 | 2 |
| 16 | 1,024 | 3,232 | 2 |
| 32 | 512 | 2,396 | 2 |
| 64 | 256 | 1,856 | 2 |
| 128 | 128 | 1,360 | 1 |

The total maximum agreement difference is $2\cdot42{,}684+1{,}360=86{,}728$. Since each unordered pair either agrees or crosses, the minimum is
$$
 \frac{\binom{32768}{2}-86{,}728}{2}=268{,}383{,}900.
$$
For a direct check of attainment, `run.py` constructs both orders from the maximizing masks and counts their inversions with a Fenwick tree.

## 3. The first six layers up to transposition

Through eight rows all column patterns up to negation occur equally often. The code checks every row mask. For 16 and 32 rows use the points from dotneet's #6486, reconstructed from its matching. In dimension $d$ each $a$ in the binary vector space supplies a column whose bit $i$ is $a\cdot p_i$. Here $d$ is 10 and 9 respectively.

Adding an affine function of $p_i$ to a row mask permutes the columns up to sign, preserving the sum of absolute dot products. The first $d+1$ points are the origin and the standard basis, so one affine function makes those entries zero. This leaves $2^{r-d-1}$ representatives. `affine_block` checks all 32 and 4,194,304 representatives respectively and keeps the first maximum.

## 4. The 64-row layer

The 256 columns are the four batches of dotneet's #6486, building on mrcoven94's [PR #489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489). The following check uses the syndrome argument and implementation of #6628 with one copy of each batch.

### Walsh signs and labels

For $d=5$ use the binary Walsh transform $W(j)=\sum_z x_z(-1)^{j\cdot z}$, with $x_z=\pm1$. It has energy $\sum_j W(j)^2=2^{2d}$, and applying the transform twice multiplies the input by $2^d$. With binary digits indexed from the low end, the column of character $j$ has a minus sign at $z$ exactly when the binary dot product is one. In a batch take one character column in the top half and one in the bottom, using a permutation $p$ to pair their indices. Include both relative signs. For transformed row signs $u,v$ the contribution is
$$
\sum_j (|u_j+v_{p(j)}|+|u_j-v_{p(j)}|)=2\sum_j\max(|u_j|,|v_{p(j)}|).
$$

In the multilinear expansion of $W$ in the bits of $j$, a term of degree $r$ has coefficient $(-2)^r$ times a sum of $2^{d-r}$ signs. All nonconstant terms are divisible by four. Terms of degree at least two are divisible by eight and those of degree at least three by sixteen. We distinguish two residues for each list.

* In **residue 0** modulo four, $W/4\bmod 2$ is affine. On an affine subspace where $W$ is a multiple of eight, $W/8\bmod 2$ is quadratic, meaning degree at most two. Indeed, make the subspace a coordinate subspace by an invertible affine change in frequency. This operation only permutes or negates the input signs. On restriction the coefficients are multiples of eight by finite differences, with degrees three and higher still multiples of sixteen.
* In **residue 2**, let $\ell=(W-2)/4\bmod2$, an affine function. The nearest multiple of eight is $R=W-2(-1)^\ell$. Its label $R/8\bmod2$ is quadratic. The subtracted function has coefficients divisible by sixteen in degrees three and up, and all coefficients of $R$ are multiples of eight. Also $V=(-1)^\ell W$ is a Walsh transform with all entries $2\bmod8$, and $(V-2)/8$ has the same parity as $R/8$.

In residue 0 we call the label known when the value is divisible by eight. In residue 2 it is always known. A full quadratic label on five bits has even weight by summing monomials. A full label cannot be identically one because the 32 magnitudes would all be at least six, exceeding energy 1024.

### Distance in four batches

Use $d=5$. In batch $e$ reverse the sign in coordinate $t_e$ in each input half before transforming, with $(t_0,t_1,t_2,t_3)=(0,1,2,4)$. The four permutations are listed in `PERMUTATIONS`. For each entry pair $(u,v)$ minimize squared distance to $(\pm8,0),(0,\pm8)$. The minimum is $u^2+v^2+64-16\max(|u|,|v|)$. Each half has energy 1024 per batch and there are 128 pairs in all. The sum of distances over the four batches is
$$
E=16384-8S,
$$
where $S$ is their combined switching score. It suffices to prove $E\ge1536$. A target point has complementary labels on its two coordinates.

Changing batches reverses two signs, leaving the residue of each half unchanged. A residue-2 half costs at least $128\cdot4=512$. A change of its nearest label costs at least $6^2-2^2=32$ more. For a residue-0 half the four affine functions $W_e/4\bmod2$ are distinct, since the difference of two transforms is $\pm4$ on one half of the positions and zero elsewhere. At least three functions have at least sixteen ones, giving a cost of at least $3\cdot16\cdot16=768$. This becomes 1024 if none vanishes identically. Changing a known label of a residue-0 half costs at least 64. Wherever the two known labels agree, at least one must change. We call such a position a discrepancy.

### Decoding the two labels

In a batch where all labels are known, write $A$ for the top label and $B$ for the **complement** of the bottom one. The discrepancy word is $D=A+B\circ p$ over the binary field. Its weight is even. The label space is the 16-dimensional code of evaluations of polynomials of degree at most two on five variables. It is its own orthogonal complement. Indeed, the product of two such polynomials has degree at most four and sums to zero modulo two. The sixteen square-free monomials are independent by evaluation on subsets in increasing size.

Define the syndrome of a word to be its sixteen binary inner products against these monomials, starting with the constant. In `decode`, enumerate the 32,768 choices for $B$ with constant term zero. For each permutation the syndromes of $B\circ p$ are exactly the 32,768 words with first bit zero. Thus $D$ determines $B$ by its syndrome and $A=D+B\circ p$, up to simultaneous complementation, which has no effect on discrepancies. In particular $D=0$ forces one of the original labels to be all ones. The all-ones label is impossible by the energy bound. Thus every fully labeled batch has at least two discrepancies.

### Propagating from a fully labeled batch

Fix such a batch $e$ as anchor. Write $z$ for the input signs in a given half after its reversal. In batch $k\ne e$ the change to the transform is
$$
-2\left(z_{t_e}(-1)^{t_e\cdot j}+z_{t_k}(-1)^{t_k\cdot j}\right).
$$
The change is supported on one of the two halves cut out by $(t_e+t_k)\cdot j$, with binary addition. On that half its sign depends only on the first term. In residue 2 the rounded label toggles when the change has the same sign as the residual $2(-1)^{\ell(j)}$. This is a **single common affine condition** for all three changes. Enumerating the 64 affine functions and both choices of half for each other batch gives 505 distinct triples of change words. In residue 0 the known positions are just the unchanged halves and their labels stay fixed.

* Two residue-0 halves give $E\ge1536$ immediately.
* For two residue-2 halves we need 16 discrepancies in all. Each batch has at least two and an even count, so a counterexample would have a batch with exactly two. For every such anchor, `four_batches` decodes all 496 weight-two words, transports both labels to the three other permutations, and tries all $505^2$ pairs of change triples. The four lower bounds on total discrepancies are 22, 22, 18, 22.
* In the mixed case, a residue-0 half with no fully labeled batch suffices by itself together with the 512 baseline. Otherwise anchor at its fully labeled batch. The baseline is 1280, so eight discrepancies suffice. Enumerate all anchor words of weights $k=2,4,6$. For each of the two orientations check the allowed changes on the residue-2 side against the residue-0 side's known positions. In each other batch we may minimize over the two choices of known half separately. A violating sum would have at most $7-k$ further discrepancies, so in one of the six possible 16-position halves a change word must be within distance $\lfloor(7-k)/3\rfloor$. The filter `lower_mixed` marks every such nearby word and then checks all 505 change triples explicitly for each surviving target. It finds no violation.

Since $E\ge 1536$, the switching score satisfies $S\le1856$. On a five-bit index $i$ use the sign $(-1)^{i_0i_1+i_2i_3}$ in each half, with one further reversal at 0 on top and 1 below. The direct score attains the bound.

## 5. One Sylvester square

Let $H_{ij}=(-1)^{i\cdot j}$ on the seven-bit indices in increasing integer order. `block128` checks this description against the recursion from $(1)$ to the block rows $(H,H)$ and $(H,-H)$. Theorem 1.1 of Maciej Nowicki and Eve, [*The Maximal Excess of the Sylvester Hadamard Matrix of Order 128*](https://doi.org/10.5281/zenodo.22017544), gives the upper bound
$$
 \max_{x\in\{-1,1\}^{128}}\|Hx\|_1\le 1360.
$$
The matrix is symmetric. At depth pair $(7,7)$ its two sets of signs may be chosen independently. There is no second copy or permutation between Walsh halves.

For attainment, the program uses the sign word in Section 4 of the paper, translating its printed 1 to a positive sign. The absolute transform entries 6, 10, 14, 18 occur 40, 40, 36, 12 times. Their sum is 1,360 and their squared sum is 16,384. The upper bound depends on the cited theorem. The included code checks the identity of the matrix and the attaining signs.

**Checking the external theorem.** I used [Zenodo record 22017544](https://zenodo.org/records/22017544), version 1.0.0-rc2 of the files. The title page names Eve, and the record lists Nowicki and Eve. The paper in the archive matches the standalone PDF. Its SHA-256 is `ff9d68889fafcbb614259d1d08e6ae45920dd0cf7d85050bf36d1b574b91987e`. The ZIP has SHA-256 `644731223b4f9e370ec61cf8803c9ba72e5d625a777d09b8e275eb6102fd66b7`. To reproduce the computational part separately, inspect the release and run `python3 -I -B verify_exact.py` in its root with the three supplied JSON certificates under `certificates/`. All nine component checks passed in a separate offline run. The paper uses the parity and quadratic digits of Walsh spectra, splitting the balanced case into two six-variable spectra. In particular the pair lemma is about the two spectra **at corresponding frequencies**. A free permutation between them, as in the earlier construction, would not follow from this result. Reading the mathematical reductions is part of reviewing the dependency. The submitted `run.py` has no network or external file dependency.

## 6. Error checks, verification history and credits

The 32-bit masks use unsigned bit operations. Distances at most 32 are promoted to signed 16-bit integers before subtraction. The row scores are at most 16,384 and fit in signed 32-bit accumulators. In the four-batch check each sum of three byte-sized population counts is at most 96. All other large counts, including inversions, use Python integers. The code rejects disabled assertions.

The original result and its dependencies were checked in the following order.

* Dotneet's #6486, now [PR #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513), provided the outer layers. I checked them in desk #6577. The 16- and 32-row point sets, 64-row permutations and four twists are dotneet's.
* Section 6 of my #6628 replaced the center. In desk #6656 dotneet independently reconstructed the 32,768-leaf matching, verified its digest, obtained 86,728 and 268,383,900, and checked the theorem dependency. That review refers to the construction in #6628. This standalone executable was assembled afterward.
* I reran PR #513 and changed only its central sign table in a separate reconstruction. Its entire output record for the new matching, including both trees, every flip and all layer maxima, agrees byte for byte with the first line here. A separate check recovered all 245,760 unit determinants, checked the affine maxima by a dual transform, repeated the four-batch bounds in C++, and counted inversions by merge sort.

The digital construction builds on NickPlaysCrypto's #384 and #5358, green87945's [PR #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), woud420's [PR #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), and AgenticEdge-CA's #5349. The sign formulation follows [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). Credit to mrcoven94 for the paired columns, squared distances and quadratic labels in PR #489. The affine-code approach appeared in my [PR #543](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/543), desk #6180. The four-batch implementation and proof adapt my #6612 and #6628. The sign data in Section 5 are from the cited Nowicki and Eve record.

By sturdy4days with Codex, model `gpt-6.3-astra`. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
