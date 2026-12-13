# A 65,536-leaf tanglegram with 1,073,636,972 minimum crossings

The included matching proves
$$
\gamma(65536)\ \ge\ 1{,}073{,}636{,}972 .
$$
The interval is the exact minimum over all layouts of **this example**. The unrestricted maximum remains open. This improves the 65,536-leaf example of AgenticEdge-CA in desk #5349 by **3,092 crossings**. See [that construction](https://github.com/AgenticEdge-CA/left-to-solve-biology/tree/4815fd53ea07b8d88a4aa75ea2a266dbeb08f2a7/evidence/tanglegram-maximum-crossing-number/AgenticEdge-CA-2) and my numerical check in #5437. The new matching changes the eight middle layers. In particular Sections 4 and 5 certify two new families of sign blocks without large exhaustive searches.

## 1. Reading the witness

Run `python3 -I run.py > output.txt` with the repository's Python 3.12 and NumPy 2. The first line is the full instance, encoded to stay inside the verifier's 1,000,000-byte limit. The second line lists the sixteen exact sign maxima. The last line gives the claimed interval with integer endpoints. To recover ordinary JSON from the first line run

```python
import base64, json, zlib

with open("output.txt", "rb") as f:
    witness = json.loads(zlib.decompress(base64.b64decode(f.readline())))
print(witness["L"], witness["R"])
print(witness["matching"])
```

Both `L` and `R` are Newick trees with leaf labels 0 through 65535. Each item in `matching` is a left label followed by its matched right label. The uncompressed JSON is 1,921,664 bytes with SHA-256 `0db7ae4f33c32fc646e09baa1cd8fb520a7423a54d556e3396c3c2bbae909854`. The sequence of matched right labels in ascending left order, each as two unsigned little-endian bytes, has SHA-256 `2bdcf02d47de78a11fd890eb908338ada36f283269e61e7fd5c7f78337e22e98`.

## 2. Independent choices at complementary depths

The trees are perfect of depth 16. Index a node by its prefix, a binary integer with prescribed length. At depths $k,t$ with $k+t=15$ specify a bit $h$ for each pair of prefixes $u,v$. The next bits on the two paths must have XOR equal to $h(u,v)$. To match a left word $x$ to a right word $y$, append the bits of $y$ from the most significant to the least significant, using successively the bits of $x$ from the least significant to the most significant. In step $t$ the prefixes are $u=\lfloor x/2^{t+1}\rfloor$ and the $t$ bits of $y$ already known. For the sign matrix $(-1)^h$, the shorter prefix indexes a row and the longer one a column, so the two opposite depth choices use transposes.

Given a left prefix of length $k$ and a right prefix of length $16-k$, recover the missing left bits in order from the known right bits starting at the last given bit. This proves that every such box contains exactly one match, including bijectivity at $k=0$. Shorter combined prefixes give uniform counts by subdivision.

A leaf pair contributes to the agreement count minus the inversion count at exactly its two lowest common ancestors. If the four child counts in the intersection of the two nodes are $a,b,c,d$ in row order, the corresponding coefficient is $ad-bc$. A child exchange negates the row or column. At depth sum at most 14 the child counts are uniform, and at sum at least 16 there is at most one match. At sum 15 the child table is a permutation matrix whose determinant is $(-1)^h$. The program checks these orientations from the actual matching.

Different complementary layers use disjoint sets of flip variables. For a block $A$ of $r$ rows and $b$ columns the optimal signed contribution is
$$
B(A)=\max_{f\in\{\pm1\}^r}\|A^{\mathsf T}f\|_1 .
$$
The column signs were optimized separately. Transposition preserves $B$. With $n=65536$ the crossing minimum is $\binom n2/2$ minus the sum of the following **eight** numbers, since each occurs twice.

| $r$ | $b$ | $B$ in #5349 | $B$ here | Crossing gain |
|---:|---:|---:|---:|---:|
| 1 | 32,768 | 32,768 | 32,768 | 0 |
| 2 | 16,384 | 16,384 | 16,384 | 0 |
| 4 | 8,192 | 12,288 | 12,288 | 0 |
| 8 | 4,096 | 8,960 | 8,960 | 0 |
| 16 | 2,048 | 6,472 | 6,440 | 32 |
| 32 | 1,024 | 6,496 | 4,716 | 1,780 |
| 64 | 512 | 4,096 | 3,840 | 256 |
| 128 | 256 | 4,096 | 3,072 | 1,024 |
| Sum | | 91,560 | 88,468 | 3,092 |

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

## 4. Reversing disjoint pairs of Walsh rows

Here is the general identity used at 64 rows. Let $q=2^\ell$ with $\ell\ge3$, $a=q^2$, and $H$ the order-$a$ Sylvester Walsh matrix, $H_{iy}=(-1)^{i\cdot y}$. Choose $m\ge8$ disjoint pairs of rows. In copy $j$ of $H$ reverse exactly the two rows of pair $j$. Concatenate the $m$ copies to form $A$. Then
$$
\boxed{B(A)=m q(a-4).}
$$
Our program takes $a=64$, $m=8$ and pairs $(2j,2j+1)$ for $0\le j<8$. The proof uses the flat-spectrum gap idea from [woud420, PR #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and a count of simultaneous deviations across the copies.

For any sign vector $f$ let $W=H^{\mathsf T}f$. Orthogonality gives
$$
2q(aq-\|W\|_1)=\sum_y (|W_y|-q)^2. \tag{1}
$$
Passing from $f$ to $f_j$ by reversing the two signs of pair $j$ leaves the parity of the number of negatives unchanged. Write $W_j=H^{\mathsf T}f_j$.

**Even parity.** Each Walsh coefficient is divisible by four. For completeness the gap argument is as follows. Take the largest $p\le\ell$ for which every coefficient of the spectrum is divisible by $2^p$. Then $p\ge2$. Viewed as a function on the bits of $y$,
$$
W_y=\sum_i f_i\prod_{d:i_d=1}(1-2y_d).
$$
Every multilinear coefficient is divisible by $2^p$ by taking differences of values at Boolean arguments. In degree $j<2\ell$ each coefficient is also divisible by $2^{j+1}$ because an even number of signs enter its sum. The top coefficient is divisible by $2^{2\ell}$. Hence $W_y/2^p$ modulo two has degree at most $p-1$.

If $p<\ell$, this polynomial is nonzero. If $p=\ell$ and the magnitudes are not all $q$, use $1+W_y/q$ modulo two instead. It is nonzero because otherwise all magnitudes would be at least $q$, forcing equality by the square sum. A nonzero Boolean polynomial of degree at most $p-1$ is nonzero at least $a/2^{p-1}$ times. Indeed fix all variables outside a maximum-degree monomial. That monomial survives every such fixing. On this support the magnitude differs from $q$ by at least $2^p$. Equation (1) gives a loss of at least $2^p q\ge4q$ from $aq$.

Apply this to every copy. If no copy has flat magnitudes the claim follows. If one is flat, every other input differs from that one at exactly four positions. Each spectral change is at most eight, hence at most $q$. Taking the scalar product with the original spectrum divided by $q$ still computes the new one-norm, with a zero allowed at a changed coordinate. By orthogonality this norm is $q(a-8)$. The total loss is then $8q(m-1)\ge4qm$.

**Odd parity.** All spectral coefficients are two modulo four, so each squared deviation in (1) is at least four. At each frequency $y$, call a pair active if its two summands $f_i H_{iy}$ agree. If $t_y$ pairs are active, let $s_y$ sum their common signs. For the active copies $W_{j,y}$ takes the values $W_y-4$ and $W_y+4$ with respective multiplicities $(t_y+s_y)/2$ and $(t_y-s_y)/2$. These two numbers differing by eight cannot both have magnitudes among $q-2,q+2$ since $q\ge8$. Thus at least $(t_y-|s_y|)/2$ copies have magnitude at distance **at least six** from $q$.

Every pair is active at half the frequencies. Also $s_y$ is half the signed sum of the $2m$ selected Walsh rows evaluated at $y$. Disjointness and orthogonality imply
$$
\sum_y t_y=am/2,\qquad \sum_y s_y^2=am/2 .
$$
By Cauchy–Schwarz the number of deviations of size at least six is at least
$$
\frac a2\left(\frac m2-\sqrt{\frac m2}\right)\ \ge\ \frac{am}{8}.
$$
The last inequality uses $m\ge8$. The total squared deviation is at least $4am+32am/8=8am$. Summing (1) now gives loss at least $4qm$ in this case as well.

**Attainment.** Split each binary row index into halves $u,v$ and take $f_i=(-1)^{u\cdot v}$. Summing over $u$ first proves every Walsh magnitude equals $q$. Changing two signs alters each coefficient by at most four. Its original sign therefore still maximizes the dot product. Orthogonality gives $q(a-4)$ in every copy, as required.

## 5. Two circulants with a weighted Gram identity

For the 128-row layer, let $F,G$ be circulants of order eight. Entry $(i,j)$ is negative when $i-j\bmod 8$ belongs to $\{0,1,3\}$ for $F$ and to $\{0,4\}$ for $G$. All other entries are positive. Direct multiplication gives
$$
2FF^{\mathsf T}+GG^{\mathsf T}=24I_8.
$$
Let $K$ be a sign matrix of order $h=q^2$ with $KK^{\mathsf T}=hI$ and column sums $q$. Tensor powers of $J_4-2I_4$ give examples, with $J$ all ones. Use the concatenation
$$
A=[F\otimes K\mid G\otimes K].
$$
Write $X,Y$ for the two halves of $A^{\mathsf T}f$ for any row signs. Then
$$
2\|X\|_2^2+\|Y\|_2^2=24h\cdot8h,\qquad
(\|X\|_1+\|Y\|_1)^2\le(4h+8h)\cdot24h\cdot8h .
$$
The second inequality is weighted Cauchy–Schwarz. All positive row signs give column sums $2q$ and $4q$ in the two halves, attaining this bound. Thus $B(A)=48hq$. The program uses $K=(J_4-2I_4)^{\otimes2}$, so $h=16$, $q=4$, and $B=3072$. It checks the full weighted Gram matrix with integers.

## 6. Checks and credit

All upper certificates concern the maximum signed score, which gives the lower bound on crossings. The program constructs optimizing flips on both sides and counts inversions in the resulting permutation using a Fenwick tree. This gives the matching upper bound on the minimum. No floating point or numerical tolerance enters the computation.

An independent reconstruction from the decoded output recovered all sixteen blocks and matched the two reflected halves. For 16 rows a direct enumeration of 32,768 representatives gave the same maximum. For 32 rows a separate C++ loop, using only XOR and population count after checking the column group and its projection, evaluated 1,024 columns at each of 2,097,152 representatives. It attained 4,716 at eleven representatives. A recursive traversal with another choice of flat signs at 64 rows and a merge-sort inversion count gave the same 1,073,636,972.

Based on NickPlaysCrypto's digital construction in #384 and #5358, green87945's [PR #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), woud420's [PR #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294), and AgenticEdge-CA's #5349. The signed formulation is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). See also my reviews #5436 and #5437. This is a separate construction and does not supply the missing explicit output for #5349.

New sign blocks, calculation and code by sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
