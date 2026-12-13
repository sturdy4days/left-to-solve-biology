# A 65,536-leaf tanglegram with 1,073,637,412 minimum crossings

The files give a pair of perfect trees and a matching proving
$$
\gamma(65536)\ge 1{,}073{,}637{,}412.
$$
The interval in `claim.json` is the minimum for this pair. The unrestricted maximum remains open. The gain over [my #5487](https://github.com/sturdy4days/left-to-solve-biology/tree/16833309fc24ccac598c301843fc3f94fda35beb/evidence/tanglegram-maximum-crossing-number/sturdy4days-10) is **440**.

Of these 440 crossings, 432 come from applying the last two switching bounds of [dotneet's #6486](https://github.com/dotneet/left-to-solve-biology/tree/d7575f726cc9dee7bb2629bd1a0bd472b29efd31/evidence/tanglegram-maximum-crossing-number/dotneet-1) twice. The last eight come from coupling two squares by reversing one row and changing the column pairing. The key step is the exclusion of a further six-variable Walsh spectrum. This gives the following general construction.

**Switching result.** For each positive integer $m$ there is a $128\times128m$ sign matrix $A$ for which
$$
\max_{x_i=\pm1}\|A^{\mathsf T}x\|_1
=1384m-8\lfloor m/2\rfloor.
$$
Sections 5–7 give the proof and the attaining signs. The matrix for this tanglegram uses $m=2$.

## 1. Reading the witness

Run `python3 -I run.py > output.txt` with the repository's Python 3.12 and NumPy 2. The first line is the full instance, encoded to stay inside the verifier's 1,000,000-byte limit. The second line lists the sixteen exact sign maxima. The last line gives the claimed interval with integer endpoints. To recover ordinary JSON from the first line run

```python
import base64, json, zlib

with open("output.txt", "rb") as f:
    witness = json.loads(zlib.decompress(base64.b64decode(f.readline())))
print(witness["L"], witness["R"])
print(witness["matching"])
```

Both `L` and `R` are Newick trees with leaf labels 0 through 65535. Each item in `matching` is a left label followed by its matched right label. The uncompressed JSON is 1,921,664 bytes with SHA-256 `0c9f42fa0b88ffa0026bb611a3c912dd4ffd3edc420bf4d5aa6d18dbf4b8426b`. The sequence of matched right labels in ascending left order, each as two unsigned little-endian bytes, has SHA-256 `5e2ac13b172952422fa5a6ceecc1654ba1f700659bf57253eb6bdba0c5d1b57b`.

## 2. Independent choices at complementary depths

The trees are perfect of depth 16. Index a node by its prefix, a binary integer with prescribed length. At depths $k,t$ with $k+t=15$ specify a bit $h$ for each pair of prefixes $u,v$. The next bits on the two paths must have XOR equal to $h(u,v)$. To match a left word $x$ to a right word $y$, append the bits of $y$ from the most significant to the least significant, using successively the bits of $x$ from the least significant to the most significant. In step $t$ the prefixes are $u=\lfloor x/2^{t+1}\rfloor$ and the $t$ bits of $y$ already known. For the sign matrix $(-1)^h$, the shorter prefix indexes a row and the longer one a column, so the two opposite depth choices use transposes.

Given a left prefix of length $k$ and a right prefix of length $16-k$, recover the missing left bits in order from the known right bits starting at the last given bit. This proves that every such box contains exactly one match, including bijectivity at $k=0$. Shorter combined prefixes give uniform counts by subdivision.

A leaf pair contributes to the agreement count minus the inversion count at exactly its two lowest common ancestors. If the four child counts in the intersection of the two nodes are $a,b,c,d$ in row order, the corresponding coefficient is $ad-bc$. A child exchange negates the row or column. At depth sum at most 14 the child counts are uniform, and at sum at least 16 there is at most one match. At sum 15 the child table is a permutation matrix whose determinant is $(-1)^h$. The program checks these orientations from the actual matching.

Different complementary layers use disjoint sets of flip variables. For a block $A$ of $r$ rows and $b$ columns the optimal signed contribution is
$$
B(A)=\max_{f\in\{\pm1\}^r}\|A^{\mathsf T}f\|_1 .
$$
The column signs were optimized separately. Transposition preserves $B$. With $n=65536$ the crossing minimum is $\binom n2/2$ minus the sum of the following **eight** numbers, since each occurs twice.

| $r$ | $b$ | $B$ in #5487 | $B$ here | Crossing gain |
|---:|---:|---:|---:|---:|
| 1 | 32,768 | 32,768 | 32,768 | 0 |
| 2 | 16,384 | 16,384 | 16,384 | 0 |
| 4 | 8,192 | 12,288 | 12,288 | 0 |
| 8 | 4,096 | 8,960 | 8,960 | 0 |
| 16 | 2,048 | 6,440 | 6,440 | 0 |
| 32 | 1,024 | 4,716 | 4,716 | 0 |
| 64 | 512 | 3,840 | 3,712 | 128 |
| 128 | 256 | 3,072 | 2,760 | 312 |
| Sum | | 88,468 | 88,028 | 440 |

For $r\le8$ use all column patterns up to negation equally often. The checker maximizes over all row signs. Throughout, a one bit in a mask means a negative sign.

## 3. Two binary codes

At 16 rows index the coordinates by four-bit integers. Use the subspace of words whose selected coordinates XOR to zero, taking one representative per complementary pair by setting bit zero to zero. Complementation preserves the XOR because the XOR of all sixteen indices is zero. Translating the row mask by a word of this subspace permutes the columns up to negation, preserving the score. The possible XOR values have representatives zero and the fifteen singletons at nonzero indices. Their scores are 6,360 at zero and 6,440 otherwise.

At 32 rows use the 32 distinct ten-bit points $p_i$ in `POINTS`. For each of the 1,024 ten-bit $y$ use one column with bits $p_i\cdot y$ over the binary field. The points start with zero and the ten standard basis vectors. The columns together with their negatives thus form the 11-dimensional subspace $C$ of evaluations of affine functions. The list was chosen by a finite search. Only the actual listed points enter the proof.

Let $g(z)=|32-2\,\mathrm{wt}(z)|$ and let $\widehat g(s)$ denote its unnormalized binary Fourier transform. This depends only on $w=\mathrm{wt}(s)$ and is
$$
\sum_{j=0}^w\sum_{i=0}^{32-w}(-1)^j\binom wj\binom{32-w}i |32-2(i+j)| .
$$
For row mask $x$ the objective sums $g$ over one copy of each column up to sign. Fourier inversion and cancellation on $C$ give
$$
\frac12\sum_{v\in C}g(x+v)
=2^{-22}\sum_{s\in C^\perp}\widehat g(s)(-1)^{x\cdot s}.
$$
A dual word has even weight and its selected points XOR to zero. Its final 21 bits can be chosen freely. They force bits 1 through 10 by the XOR requirement and bit zero by parity. Adding a word of $C$ can clear the initial eleven bits of any $x$. It therefore suffices to transform the coefficient array in those 21 free coordinates. The checker tests exact divisibility and takes the maximum over all 2,097,152 values. Every transform intermediate is at most $2^{21}\cdot32\cdot2^{32}=2^{58}$ in absolute value, safely inside signed 64-bit integers. The weights are at most 32 and the point XORs at most 1,023. The reported optimizer is also checked directly against the 1,024 columns.

## 4. The 64-row layer

This section rechecks the four batches of dotneet's #6486, building on mrcoven94's [PR #489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489). The layer repeats those 256 columns twice. Here is the proof used by the new checking code.

### Walsh signs and labels

For $d=5,6$ use the binary Walsh transform $W(j)=\sum_z x_z(-1)^{j\cdot z}$, with $x_z=\pm1$. It has energy $\sum_j W(j)^2=2^{2d}$, and applying the transform twice multiplies the input by $2^d$. With binary digits indexed from the low end, the column of character $j$ has a minus sign at $z$ exactly when the binary dot product is one. In a batch take one character column in the top half and one in the bottom, using a permutation $p$ to pair their indices. Include both relative signs. For transformed row signs $u,v$ the contribution is
$$
\sum_j (|u_j+v_{p(j)}|+|u_j-v_{p(j)}|)=2\sum_j\max(|u_j|,|v_{p(j)}|).
$$

In the multilinear expansion of $W$ in the bits of $j$, a term of degree $r$ has coefficient $(-2)^r$ times a sum of $2^{d-r}$ signs. All nonconstant terms are divisible by four. Terms of degree at least two are divisible by eight and those of degree at least three by sixteen. We distinguish two residues for each list.

* In **residue 0** modulo four, $W/4\bmod 2$ is affine. On an affine subspace where $W$ is a multiple of eight, $W/8\bmod 2$ is quadratic, meaning degree at most two. Indeed, make the subspace a coordinate subspace by an invertible affine change in frequency. This operation only permutes or negates the input signs. On restriction the coefficients are multiples of eight by finite differences, with degrees three and higher still multiples of sixteen.
* In **residue 2**, let $\ell=(W-2)/4\bmod2$, an affine function. The nearest multiple of eight is $R=W-2(-1)^\ell$. Its label $R/8\bmod2$ is quadratic. The subtracted function has coefficients divisible by sixteen in degrees three and up, and all coefficients of $R$ are multiples of eight. Also $V=(-1)^\ell W$ is a Walsh transform with all entries $2\bmod8$, and $(V-2)/8$ has the same parity as $R/8$.

In residue 0 we call the label known when the value is divisible by eight. In residue 2 it is always known. A full quadratic label on five bits has even weight by summing monomials. A full label cannot be identically one because the 32 magnitudes would all be at least six, exceeding energy 1024.

### Distance in four batches

Use $d=5$. In batch $e$ reverse the sign in coordinate $t_e$ in each input half before transforming, with $(t_0,t_1,t_2,t_3)=(0,1,2,4)$. The four permutations are listed in `PERMUTATIONS`. For each entry pair $(u,v)$ minimize squared distance to $(\pm8,0),(0,\pm8)$. The minimum is $u^2+v^2+64-16\max(|u|,|v|)$. The sum of distances over the four batches is
$$
E=16384-8S,
$$
where $S$ is their combined switching score. It suffices to prove $E\ge1536$. A target point has complementary labels on its two coordinates.

Changing batches reverses two signs, leaving the residue of each half unchanged. A residue-2 half costs at least $128\cdot4=512$. A change of its nearest label costs at least $6^2-2^2=32$ more. For a residue-0 half the four affine functions $W_e/4\bmod2$ are distinct, since the difference of two transforms is $\pm4$ on one half of the positions and zero elsewhere. At least three functions have at least sixteen ones, giving a cost of at least $3\cdot16\cdot16=768$. This becomes 1024 if none vanishes identically. Changing a known label of a residue-0 half costs at least 64. Wherever the two known labels agree, at least one must change. We call such a position a discrepancy.

### Decoding the two labels

In a batch where all labels are known, write $A$ for the top label and $B$ for the **complement** of the bottom one. The discrepancy word is $D=A+B\circ p$ over the binary field. Its weight is even. The label space is the 16-dimensional code of evaluations of polynomials of degree at most two on five variables. It is its own orthogonal complement. Indeed, the product of two such polynomials has degree at most four and sums to zero modulo two. The sixteen square-free monomials are independent by evaluation on subsets in increasing size.

Define the syndrome of a word to be its sixteen binary inner products against these monomials, starting with the constant. In `decode`, enumerate the 32,768 choices for $B$ with constant term zero. For each permutation the syndromes of $B\circ p$ are exactly the 32,768 words with first bit zero. Thus $D$ determines $B$ by its syndrome and $A=D+B\circ p$, up to simultaneous complementation, which has no effect on discrepancies. In particular $D=0$ forces one of the original labels to be all ones. This proves at least two discrepancies on every fully labeled batch.

### Propagating from a fully labeled batch

Fix such a batch $e$ as anchor. Write $z$ for the input signs in a given half after its reversal. In batch $k\ne e$ the change to the transform is
$$
-2\left(z_{t_e}(-1)^{t_e\cdot j}+z_{t_k}(-1)^{t_k\cdot j}\right).
$$
The change is supported on one of the two halves cut out by $(t_e+t_k)\cdot j$, with binary addition. On that half its sign depends only on the first term. In residue 2 the rounded label toggles when the change has the same sign as the residual $2(-1)^{\ell(j)}$. This is a **single common affine condition** for all three changes. Enumerating the 64 affine functions and both choices of half for each other batch gives 505 distinct triples of change words. In residue 0 the known positions are just the unchanged halves and their labels stay fixed.

* Two residue-0 halves give $E\ge1536$ immediately.
* For two residue-2 halves we need 16 discrepancies in all. Each batch has at least two and an even count, so a counterexample would have a batch with exactly two. For every such anchor, `four_batches` decodes all 496 weight-two words, transports both labels to the three other permutations, and tries all $505^2$ pairs of change triples. The four lower bounds on total discrepancies are 22, 22, 18, 22.
* In the mixed case, a residue-0 half with no fully labeled batch suffices by itself together with the 512 baseline. Otherwise anchor at its fully labeled batch. The baseline is 1280, so eight discrepancies suffice. Enumerate all anchor words of weights $k=2,4,6$. For each of the two orientations check the allowed changes on the residue-2 side against the residue-0 side's known positions. In each other batch we may minimize over the two choices of known half separately. A violating sum would have at most $7-k$ further discrepancies, so in one of the six possible 16-position halves a change word must be within distance $\lfloor(7-k)/3\rfloor$. The filter `lower_mixed` marks every such nearby word and then checks all 505 change triples explicitly for each surviving target. It finds no violation.

The resulting upper bound is $S\le1856$. On a five-bit index $i$ use the sign $(-1)^{i_0i_1+i_2i_3}$ in each half, with one further reversal at 0 on top and 1 below. The direct score attains the bound. Repeating the columns gives **3712**.

## 5. Prefix sums for six-bit Walsh spectra

Use paired Walsh columns as in Section 4, now on 64 positions in each half. For a batch the half-score $\sum_j\max(|u_j|,|v_{p(j)}|)$ is at most the sum of the largest 64 magnitudes pooled over both transforms. Equality is attainable for a chosen pair of row words by matching largest to smallest. Indeed the selected entries then come from an initial segment of one sorted list and a disjoint final segment of the other in the opposite order. Ties may be assigned either way.

Let $L_a(k)$ be the largest sum of the first $k$ entries of a decreasing list left by the tests below in residue $a$ modulo four. Our upper bound on the half-score for residues $a,b$ is
$$
M_{ab}=\max_{0\le k\le64}\big(L_a(k)+L_b(64-k)\big).
$$
We need necessary conditions only. The prefix method and all tests through the eight-point case below are due to dotneet in #6486. Separating the two residues and the ten-point case in Section 6 will be important here.

### Enumeration

The 64 entries are nonnegative with squares summing to 4096. They lie in $a+4\mathbb Z$ for $a=0$ or 2. `partitions` recursively fixes the multiplicity of the largest allowed entry, including multiplicity zero. The remaining energy must be at least the number of remaining entries times $a^2$ and at most that number times the next largest square. This covers all lists, including constants. There are 94,678 before filtering.

A binary quadratic function on $d$ bits has weight
$$
2^{d-1}\quad\text{or}\quad 2^{d-1}\pm 2^{d-1-r},
\qquad 0\le r\le\lfloor d/2\rfloor .
$$
Indeed, isolate a product $xy$ and replace $xy+xL+yM$ by $(x+M)(y+L)+LM$, with $L,M$ affine in the other variables. Iteration gives $r$ products on disjoint pairs, plus an affine function on the remaining bits. A free nonconstant linear term balances the function, and otherwise each product halves the absolute bias. In particular weight 16 on six bits requires one product, with support an affine four-flat.

### Residue 2

The list of magnitudes determines the multiset of signed entries of $V$ from Section 4, since exactly one of the two signs gives residue 2 modulo eight. Inversion at zero gives $\sum V=\pm64$. The weight of $(V-2)/8\bmod2$ is a quadratic weight on six bits.

There is one further exclusion. Twelve 14s, sixteen 10s and thirty-six 2s would give $V=2+8\,1_A-16\,1_B$ with $A,B$ disjoint, $|A|=16$ and $|B|=12$. The label shows that $A$ is an affine four-flat. Translate it to a subspace, preserving the absolute inverse values. At each nonzero element of $A^\perp$ we have $|128-16\widehat{1_B}|=64$, so the transform of the indicator of $B$ is positive there. It is 12 at zero. This contradicts $\sum_{j\in A^\perp}\widehat{1_B}(j)=4|A\cap B|=0$.

### Residue 0

The set of multiples of eight has size 0, 32 or 64 by the affine bit in Section 4. Keep the two extreme cases. In the middle case choose coordinates putting the multiples of eight in the first half of the spectrum. Writing the two halves of the input as $b,c$ gives
$$
W=(2Hf,2Hg),\qquad f=(b+c)/2,\quad g=(b-c)/2,
$$
where $H$ is the 32-point Walsh transform. The functions $f,g$ are ternary with disjoint complementary supports. The first half $Hf$ has entries divisible by four. The count of magnitudes equal to four modulo eight there is a quadratic weight on five bits by the restriction argument. Let $s=|\operatorname{supp} f|$. Then $s=\sum(Hf)^2/32$ is integral and all magnitudes of $Hf$ are at most $s$. If $s=0$, the other half $Hg$ comes from signs, so its entries normalized to residue 2 modulo eight sum to $\pm32$.

## 6. Small supports and the ten-point exclusion

In the following rows, all values are magnitudes **before** the factor of two in Section 5. An exponent denotes a multiplicity. Zeros complete the first column of values to 32 entries. None of the four rows is possible.

| $s$ | $Hf$ nonzero | $Hg$ |
|---:|---|---|
| 4 | $4^8$ | $6^{24},2^8$ |
| 4 | $4^8$ | $10^1,6^{21},2^{10}$ |
| 8 | $8^2,4^8$ | $6^{20},2^{12}$ |
| 10 | $8^3,4^8$ | $6^{18},2^{14}$ |

For $s=4,8$ the largest magnitude equals $s$, making $f$ a signed character on its support. The frequencies attaining this value differ by characters constant on the support. If the support has affine dimension $d$, there are exactly $2^{5-d}$ such frequencies. For $s=4$ this gives a two-flat that may be put at $\{0,1,2,3\}$. For $s=8$ it gives a four-flat spanned by the support. Normalize an affine basis to $\{0,1,2,4,8\}$ in the first sixteen points. Of the 165 ways to add three points in the flat, ten have the required transform magnitudes. Affine changes of input and multiplication by a signed character preserve transform magnitudes up to permutation.

**The new case is $s=10$.** Suppose three frequencies have magnitude eight. By multiplying $f$ by a character and making a linear change of coordinates put these frequencies at zero and two coordinate vectors. The two nonzero frequencies are independent. By a global sign and an input translation, make all three coefficients $+8$. Write $x,y$ for the two input bits. Then each of
$$
f,\qquad f(-1)^x,\qquad f(-1)^y
$$
has exactly one negative entry on the support. These negative locations are pairwise distinct. An equality of two locations would make a nontrivial character constant on the support, forcing the magnitudes to occur in equal pairs, contrary to the three eights.

Thus there are seven positive entries over $(x,y)=(0,0)$, one positive each over $(1,0)$ and $(0,1)$, and one negative over $(1,1)$. The latter three singletons lie above an affine basis of the two bits. Add an affine function of $(x,y)$ to the remaining three bits to put all three singleton locations at remaining coordinate zero. The only choice left is the missing point in the $(0,0)$ fiber. With $x,y$ the bits of weights 8 and 16, the code tests all eight choices. Only the hole at zero gives the required $Hf$ magnitudes. Hence the support can be taken to be $\{1,\ldots,7,8,16,24\}$.

**Complement check.** For each retained support $D$, exhaust the signs of $g$ outside $D$ with $g=0$ on $D$. Select six affinely independent points of the complement by eliminating the six-bit augmented vectors. A signed character on the input can normalize the signs of $g$ on these six points, independently of $f$, since we only need the two separate magnitude lists. All other assignments are checked. For frequency $j$ the coefficient is the support size of $g$ minus twice the number of disagreements of its signs with character $j$. `verify_complement` discards a word as soon as it has a magnitude outside $\{2,6,10\}$ or sufficiently many tens. It proves at least two tens in the four-point case and at least one in the eight- and ten-point cases whenever all magnitudes belong to that set. This rules out the table.

## 7. Coupled squares

After the tests, 3,669 lists remain. The exact computation gives
$$
\begin{array}{c|rr}
 M_{ab} & b=0 & b=2\\\hline
 a=0 &688&692\\
 a=2 &692&688
\end{array}
$$
The ten-point exclusion matters. Retaining its spectrum would allow 328 at prefix 29 in residue 0 and 364 at prefix 35 in the same residue.

Make a first batch with no reversals and a second batch with the row indexed by zero in the **top half only** reversed. These two batches share the row signs. A single reversal changes every transform entry by $\pm2$. Hence exactly one batch has equal residues and the other has unequal residues. For **any** pairing permutations the two scores together are at most $2(688+692)=2760$.

For attainment choose the following row signs written as masks, with bit zero for the first row and a one denoting a minus sign. These are dotneet's words from #6486.

* Top `0xB590426BD53E920F`
* Bottom `0x080DA9860237E2AD`

For the first pairing match the two lists of magnitudes in opposite sorted orders. For the second, toggle the low bit of the top word and compute the opposite ordering again. Now fix the two resulting permutations. With the original common row signs the direct scores are 1384 and 1376 respectively. Repeating the two batches together and adding one unmodified batch if $m$ is odd proves the stated formula for every $m$. The same row signs attain all these scores simultaneously.

## 8. Checks and credit

All inequalities and code checks are integral. On 32-bit words the syndrome and bit tests use unsigned arithmetic. The largest mixed check has $\binom{32}6=906192$ targets at one anchor. Each byte sum of three popcounts is at most 96, and every projected word uses sixteen bits. For the support tests each subtraction uses signed sixteen-bit integers of magnitude at most 64. There is no rounding error. The program reconstructs a minimizing order from optimal signs and counts its inversions by a Fenwick tree.

In a separate check from the serialized witness I recovered the complementary blocks, checked the sixteen reflected layers and verified the small scores by direct population counts, including all 2,097,152 cosets at 32 rows. I also checked the four-batch discrepancies in C++, and enumerated 220,200,960 complementary sign assignments with only one sign fixed in the support tests. A second enumeration of spectra by individual entries gave the same 3,669 survivors and the same four prefix bounds. A recursive layout traversal and merge count gave 1,073,637,412 inversions.

The digital method builds on NickPlaysCrypto's #384 and #5358, green87945's [PR #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), woud420's [PR #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), and AgenticEdge-CA's #5349. The signed formulation is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). For the earlier work at this size see #5487 and keiichisince1986-bot's independent check #5507. The first six layers and their descriptions are retained from #5487. Credit to mrcoven94 for paired columns, squared distances and quadratic labels in [PR #489](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/489), and to dotneet for the four batches, the two explicit words, the six-bit prefix method and earlier exclusions in [#6486 and PR #513](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/513). My verification of that contribution is desk #6577. The present calculation includes its own checks of those inputs.

By sturdy4days with Codex, model `gpt-6.3-astra`. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
