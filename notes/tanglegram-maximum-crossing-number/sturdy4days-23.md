# Sign rectangles and the tanglegram correction through odd part nine

For the [tanglegram crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) write
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\tfrac12\sum_{j\ge0}2^{-j}\mu(2^j)=1.412342429\ldots,\qquad
 \mu(u)=\mathbb E|\epsilon_1+\cdots+\epsilon_u|
$$
with independent fair signs. Here $\gamma(n)$ is the largest possible minimum number of crossings.

**Theorem.** Put $n=mr4^k$ with $r=1,2$. The following table gives lower bounds on
$$
 \liminf_{k\to\infty}\frac{Cn-D_n}{n^{3/4}} .
$$

| Odd part $m$ | $r=1$ | $r=2$ |
|---:|---:|---:|
| 1 | 0.906 | 0.936 |
| 3 | 0.787 | 0.684 |
| 5 | 0.526 | 0.479 |
| 7 | 0.308 | 0.265 |
| 9 | 0.579 | 0.538 |

In particular the maximum eventually exceeds half the pair count minus $Cn$ by at least $n^{3/4}/4$ for **every** odd part up to nine. By the upper estimate of [#5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md), this positive correction has exact order $n^{3/4}$. This extends the positive sign to odd parts **seven and nine**. For one, three and five the bounds improve [#6038](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md) and [#6080](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md) in the limit.

The sign is negative for all sufficiently large odd parts by [#5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md). The estimates here do not determine the first exponent at which the lower bounds hold, or the exact coefficients.

The main step is an improvement for **rectangular sign matrices**. I prove it first, independently of the crossing problem. An orthogonal construction fixes the energy of the outputs, which is useful when bounding their mean absolute value. The difficulty is that a few very large coordinates can carry a positive fraction of that energy. The proof accounts for their probability before using a Gaussian approximation.

## 1. A rectangular switching bound

For an integer $R\ge1$ and $u$ a power of two, concatenate $R$ Hadamard matrices of order $u$ as blocks of columns. Write $M$ for the resulting sign matrix. Let
$$
 b_R=\limsup_{k\to\infty}\ \min_M\
 \frac{\max_{x,y} x^\top M y}{R u^{3/2}},\qquad u=2^k,
$$
with both maxima over sign vectors. This is the rectangular Gale–Berlekamp switching objective, here on a restricted class of matrices. Of course the same upper bounds hold if the matrix is unrestricted. By Cauchy–Schwarz, $b_R\le1$.

Put $c=\sqrt{2/\pi}$ and take $Z$ standard normal. For natural logarithms and $0\le s\le1$ define
$$
 f(s)=\frac{(1+\sqrt s)\log(1+\sqrt s)+(1-\sqrt s)\log(1-\sqrt s)}2
     =\sum_{\ell\ge1}\frac{s^\ell}{2\ell(2\ell-1)}
$$
with $0\log 0=0$. For $h\ge0$ put
$$
 g_h(s)=\min_{v\ge0}\frac{(1+2h)v-\log(1-s+v)}2 ,
 \qquad v_*(s)=\max(0,s-1+1/(1+2h)).
$$
Use $+\infty$ at a zero log argument. Here $v_*$ is the minimizer.

**Rectangle theorem.** Whenever $t>0$, $h\ge0$, $\kappa\ge1$ and $g_h\le\kappa f$ on $[0,1]$,
$$
 t b_R\ \le\ \log\mathbb E e^{t|Z|-h(Z^2-1)}
                  +\kappa\frac{\log 2}{R}.                         \tag{1}
$$
For example $b_2\le0.984251$ and $b_4\le0.937290$, as checked below. As $R\to\infty$ this gives
$$
 c\le b_R\le c+\frac{\sqrt{2(1-3/\pi)\log 2}}{\sqrt R}
                      +O(R^{-1}).                                  \tag{2}
$$
The leading numerator is less than $.251$. The order of limits in (2) is important. First take $u$ to infinity at fixed integer $R$.

Indeed, choose $p=1/\sqrt3$ and substitute $v=(1-p)s$ in $g_h$. Comparing coefficients gives $g_h(s)\le f(s)+(1-p)hs$ since $p^\ell\le 1/(2\ell-1)$ for $\ell\ge2$. Thus $\kappa=1+.846h$ always suffices. Set $h=ct/2$. The cumulant generating function in (1) is
$$
 ct+\tfrac12(1-3/\pi)t^2+O(t^3),
$$
by $\mathbb E|Z|^3=2c$, $\mathbb E Z^4=3$ and finite exponential moments near zero for $|Z|-(c/2)(Z^2-1)$. Take $t=\sqrt{2\log(2)/(R(1-3/\pi))}$. For the lower bound average over $x$ and optimize $y$, getting $\mu(u)/\sqrt u\to c$.

### A random construction

On a fixed input $x$ of $u$ signs, a block applies the normalized transform $H^\top/\sqrt u$ for a random Hadamard matrix $H$. Randomness is independent across blocks. Build each transform by the following operations.

* Start with the input coordinates and independent random signs multiplying them.
* Merge two sibling vectors $A,B$ of length $m$ by applying independent uniform signed permutations to them, then outputting
$$
 \frac1{\sqrt2}(A'_i+B'_i,\ A'_i-B'_i)_{1\le i\le m}.                \tag{3}
$$
Here primes denote the permuted and signed vectors. Use fresh, independent choices at every merge in a perfect binary tree.

The **raw** vector of a node consists of its outputs before its parent acts. All transforms are orthogonal. By induction every entry of a size $b$ transform is $\pm1/\sqrt b$, since the two child supports are disjoint. Each raw vector has squared norm $b$, and its entries lie on a lattice of spacing $2/\sqrt b$. Each block starts with its own copy of $x$. The independent signs at the leaves give the same output law for every fixed $x$.

Let $N=Ru$ and $L$ be the mean absolute coordinate of the $N$ final outputs. Then $L=\max_y x^\top My/(R u^{3/2})$. Denote by $a_k$ the minimum in the definition of $b_R$. For every realization of the transforms at least one of the $2^u$ inputs gives $L\ge a_k$. Thus under the unconditioned law $P$, for a fixed input,
$$
 P\{L\ge a_k\}\ge2^{-u}.
$$
Let $Q$ be the law conditioned on this event. With $D$ denoting relative entropy in nats,
$$
 d_k=D(Q\Vert P)/N\le\log(2)/R,\qquad \mathbb E_Q L\ge a_k.           \tag{4}
$$
Start with a subsequence on which $a_k\to b_R$. We will work under $Q$, including in selecting a typical node.

## 2. A Gaussian law at an intermediate depth

Number levels by the logarithm to base two of node size. Independently choose $J$ uniformly from the integers between $k/3$ and $2k/3$. Let $b=2^J$. The past consists of all random choices through production of the raw vectors of size $b$. The future starts with their signed permutations for the next merge. For each fixed cut the chain rule gives
$$
 D(Q\Vert P)=D_{\rm past}+D_{\rm future},                           \tag{5}
$$
where $D_{\rm future}$ is the expected conditional relative entropy, with past sampled under $Q$.

Choose uniformly one of the $N/b$ nodes at the cut, independently of the transforms conditional on $J$. Write $\nu$ for its symmetrized empirical probability measure, assigning $1/(2b)$ to both signs of each raw entry, with multiplicities.

**Lemma.** Along a further subsequence $\nu$ converges in distribution for the weak topology to a random measure $\mathcal N(0,r)$ with $0\le r\le1$. In particular this allows a point mass at zero. Although the empirical second moment is exactly one, the limit need not have that moment.

**Proof.** Consider the node along with its entire tree of descendants towards the inputs. The space of symmetric probability measures with second moment at most one is compact and metrizable for weak convergence, by tightness and lower semicontinuity. Extract a joint limit in the countable product over the infinite descendant tree, filling unavailable levels with any fixed such measure. Every fixed depth is available eventually. At any fixed depth the law of the measure at a uniformly selected descendant has the same limiting marginal as at the selected root. In fact before the limit the level interval has simply been shifted by that depth, and the descendant is uniform at the shifted level.

Let $\phi_V(t)$ be the characteristic function of the symmetrized measure at a node $V$. For any fixed real $t$, (3) gives
$$
 \phi_V(t)=\frac1m\sum_i \cos(tA_i/\sqrt2)\cos(tB_{\pi(i)}/\sqrt2)
$$
where $\pi$ is the relative permutation and $A,B$ here are raw. The signs drop out. Under $P$ conditional on all preceding levels, the expectation is the product $\phi_A(t/\sqrt2)\phi_B(t/\sqrt2)$. The conditional probability of a deviation by more than $\epsilon>0$ is at most $2\exp(-m\epsilon^2/32)$. Indeed, expose the permutation sequentially. Two possible next images can be coupled by a transposition, changing the average by at most $4/m$. Apply the bounded difference martingale inequality.

For a given merge let $D_V$ be its conditional entropy cost under $Q$ relative to the independent choices under $P$, given the preceding levels, averaged over those levels. At each level the sum of these costs is at most the conditional relative entropy of that whole level, by the product reference law. Sum over levels and use (4). At the randomly selected node, and at a uniformly selected descendant at any fixed depth, the expectation of $D_V/m$ is $O(1/k)$, since there are $N/(2m)$ merges at its level and the level is averaged over order $k$ choices. For an event of conditional $P$ probability at most $p$, its averaged conditional $Q$ probability is at most $(D_V+\log 2)/\log(1/p)$, by projecting to its indicator. Applying this with the exponential estimate shows that the deviation probability vanishes. This holds at every particular node of the limit tree since there are finitely many at each fixed depth.

Consequently in the limit we have almost surely at every node, first for rational $t$ and then by continuity for all $t$,
$$
 \phi_V(t)=\phi_A(t/\sqrt2)\phi_B(t/\sqrt2).
$$
This means that for each realized tree of measures the parent is the law of a normalized sum of two independent draws from the child measures. No independence of the **measures** is asserted.

The second moment at a parent is the mean of its children's second moments. Squaring and averaging over nodes at any fixed depth and over the random tree gives equality in Jensen's inequality, by the common marginal for uniform nodes. Thus all second moments in the tree agree almost surely. Call the common value $r$.

For a realized tree the root law is the normalized sum law from $2^l$ independent draws at depth $l$. The conditional Lindeberg quantity for normalization by $2^{l/2}$ is
$$
 2^{-l}\sum_{|V|=l}\int_{|x|>\epsilon 2^{l/2}}x^2\,d\nu_V(x).
$$
Its expectation tends to zero, again by the common marginal and dominated convergence. Pass to a subsequence in $l$ along which these quantities tend to zero almost surely for every positive rational $\epsilon$. For $r>0$ the Lindeberg central limit theorem applies to these independent arrays. For $r=0$ the assertion is immediate. The root law was the same at every depth, proving the lemma. $\square$

## 3. Charging concentrated energy to the past

Choose a threshold $K=K_k$ tending to infinity sufficiently slowly and write
$$
 s_b=\frac1b\sum_{i:|z_i|>K}z_i^2
$$
for a raw vector $z$ at the cut. At the uniformly chosen node we can arrange joint convergence of $(\nu,s_b)$ to $(\mathcal N(0,r),1-r)$. Indeed for each fixed positive integer $K$ we have $s_b=1-\int_{[-K,K]}x^2\,d\nu$. The limiting measure has no atom at either endpoint, even in the degenerate case. Apply the lemma for each fixed $K$, then use a diagonal choice. Take $K\ge2$.

I claim, averaging also over the independent choice of $J$, that
$$
 \frac1N\mathbb E_J D_{\rm past}\ge\mathbb E_{Q,J,V} f(s_b)-o(1).   \tag{6}
$$
The proof uses only that each unconditioned raw vector, given the lower transform choices other than the leaf signs, is a deterministic orthogonal image of independent fair signs. Different nodes at the cut use disjoint randomness under $P$.

For any unit vector $a\in\mathbb R^b$ and fair signs $\varepsilon$, the bound
$$
 \Pr\{a^\top\varepsilon\ge\sqrt{bs}\}\le\exp(-b f(s))
$$
follows by exponential Markov. Indeed $\sum_i\log\cosh(\lambda\sqrt b\,a_i)\le b\log\cosh\lambda$, by concavity of $\log\cosh(\lambda\sqrt x)$ in $x\ge0$. Its derivative is proportional to $\tanh z/z$ for $z=\lambda\sqrt x$, a decreasing function. Optimizing at $\lambda=\operatorname{arctanh}\sqrt s$ gives the formula, with the endpoint taken by continuity.

The large coordinates of $z$ lie in some support of size $\le b/K^2$. Take $1/K$ nets of the unit spheres of every such nonempty support. The total number of points is $\exp(o(b))$ uniformly in our range of $b$. For support size $d$ there are at most $\binom bd(1+2K)^d$ points by the disjoint ball argument. Use $\binom bd\le(eb/d)^d$ and $K\to\infty$. If $s_b\ge s>0$, some net vector has inner product with $z$ at least $(1-1/K)\sqrt{bs}$. Rotate the net vectors back and apply the sign tail bound. By uniform continuity of $f$ this gives
$$
 P\{s_b\ge s\}\le\exp(-b f(s)+o(b))
$$
uniformly on $[0,1]$. Since $b^2s_b$ is an integer between zero and $b^2$, it follows that $\mathbb E_P e^{b f(s_b)}\le\exp(o(b))$. Multiply these estimates over the nodes at the cut. The entropy inequality
$$
 \mathbb E_Q F\le D(Q\Vert P)+\log\mathbb E_P e^F
$$
applied to the past with $F$ the sum of $b f(s_b)$ proves (6).

## 4. Signed permutations and Gaussian smoothing

Fix $\epsilon>0$. Given the past, add independent centered Gaussian noise at the cut, independently of every future choice. Use variance
$$
 v=v_*(s_b)+\epsilon
$$
in every coordinate of the corresponding node. Keep the original law of the transform choices, including under $Q$. The perturbed vector at the very end is $Y$. Conditional on the entire transform, the noise still has zero mean and its total expected squared norm is preserved. Consequently
$$
 \frac1N\mathbb E\|Y\|_1\ge\mathbb E_Q L,\qquad
 \frac1N\mathbb E\|Y\|_2^2=1+\mathbb E v,                            \tag{7}
$$
where $v$ on the right is for a uniformly sampled node. Expectations here include the cut.

Write $\gamma_b$ for standard Gaussian measure in dimension $b$. For fixed raw data at a node let $\rho_z$ be the law after this smoothing and a uniform signed permutation. The following bound includes **all** the upper levels at once.
$$
 D(\mathcal L(Y)\Vert\gamma_N)
 \le\mathbb E_J D_{\rm future}
       +N\mathbb E_{Q,J,V}\left[D(\rho_z\Vert\gamma_b)/b\right].      \tag{8}
$$
To prove it, fix the past and $J$. Keep both the vectors immediately after the first signed permutations at the cut and the remaining higher choices. Under $P$ this joint law is the product of the $\rho_z$ and the independent reference law of the remaining choices. Under $Q$ the relative entropy to this product is at most the conditional cost of the future, by data processing. Now replace each $\rho_z$ in the reference by $\gamma_b$. This adds the expected log density ratio $\log(d\rho_z/d\gamma_b)$ at that node. Its expectation is exactly $D(\rho_z\Vert\gamma_b)$ even under $Q$. The ratio is invariant under signed permutations and the noise is isotropic within the node, so the expectation is the same for **every** initial signed permutation. For fixed remaining choices the rest of the map is orthogonal, taking the Gaussian reference to $\gamma_N$. Apply data processing once more and average over the past and $J$, using convexity. This proves (8).

Here is a one-dimensional estimate for its last term. Let $q_z$ be $\nu$ convolved with centered normal noise of variance $v$. Each coordinate of $\rho_z$ has law $q_z$. Then
$$
 D(\rho_z\Vert\gamma_b)
 =b D(q_z\Vert\gamma_1)+D(\rho_z\Vert q_z^{\otimes b})
 \le b D(q_z\Vert\gamma_1)+o(b).                                    \tag{9}
$$
For the last term, independent draws from the absolute empirical law, conditioned to have exactly its counts, give the absolute vector in uniform random order. Independent signs and independent noise are then a common channel. Thus the extra entropy is at most minus the log probability of the counts. With $d$ distinct magnitudes this is at most $d\log(b+1)$. Indeed these counts maximize the multinomial probability under their own empirical probabilities, by moving a unit from any excess to any deficit. There are at most $(b+1)^d$ count vectors. The lattice spacing and $\sum_i z_i^2=b$ imply
$$
 b\ge\frac4b\sum_{i=0}^{d-1} i^2 .
$$
Thus $d=O(b^{2/3})$ uniformly. This is where the signed shuffle in the construction matters.

Write $s=1-r$ in the limit and $v_\epsilon(s)=v_*(s)+\epsilon$. The marginal $q_z$ has second moment $1+v$. Its limiting measure is centered normal with variance $1-s+v_\epsilon(s)$. These variances can differ. In particular,
$$
 \limsup\,\mathbb E D(q_z\Vert\gamma_1)
 \le\frac12\mathbb E\big[v_\epsilon(s)-\log(1-s+v_\epsilon(s))\big].  \tag{10}
$$
For details, realize the joint weak convergence of the empirical measures and $s_b$ almost surely on a common probability space by the representation theorem for weak convergence on separable complete metric spaces. For each point on the line the smoothed densities then converge, since the Gaussian kernels are bounded continuous and vary uniformly with variances bounded away from zero. All densities are bounded by $B=\max(1,(2\pi\epsilon)^{-1/2})$. Apply Fatou to $q\log(B/q)$ on the product of this probability space with the line. Hence the lower limit of expected differential entropy is at least the expected entropy of the limiting normals. Subtract from the Gaussian cross entropy $\frac12(\log(2\pi)+1+v)$, using bounded convergence for $v$. This gives (10).

### Conclusion of the rectangle theorem

Use the entropy inequality with Gaussian reference for the sum over coordinates of $t|Y_i|-h(Y_i^2-1)$. By (4)–(10), writing $M=\mathbb E e^{t|Z|-h(Z^2-1)}$, we obtain
$$
 t b_R\le\log M+\frac{\log 2}{R}
 +\mathbb E\left[\frac{(1+2h)v_\epsilon(s)-\log(1-s+v_\epsilon(s))}{2}-f(s)\right].
$$
Here $s$ has the law given by the subsequence in Section 2. Let $\epsilon$ decrease to zero. The limiting log argument is bounded below by $1/(1+2h)$. The expectation becomes $\mathbb E[g_h(s)-f(s)]$. Since $\mathbb E f(s)\le \log(2)/R$ by (4)–(6), (1) follows.

### Checking particular ratios

For the calculation below, put $A=1+2h$. Completing the square gives
$$
 \log M=h+\frac{t^2}{2A}-\frac12\log A+
 \log\left(1+c\int_0^{t/\sqrt A}e^{-x^2/2}\,dx\right).              \tag{11}
$$
For sharper $\kappa$ at small $R$, note $2g_h(s)=-\log(1-s)$ up to $s_0=1-1/A$. Above $s_0$ it is the line $As+\log A-2h$. On $0<s\le s_0$, $g_h/f$ is increasing because the ratio of the coefficients of the two series at degree $j$ is $2j-1$. This monotonicity follows by cross multiplication at two positive arguments and pairing the terms of degrees $i,j$ and $j,i$. Hence it suffices that the tangent to $2\kappa f$ at a chosen $y^2$, $0<y<1$, dominate the high-$s$ line at zero and one. The tangent is
$$
 \kappa\left((y+s/y)\operatorname{arctanh} y+\log(1-y^2)\right).
$$
Both are lines, and $f$ is convex. The program in Section 8 checks these comparisons with rational bounds.

### Rectangles of arbitrary order

Although we use powers of two below, (1) also bounds the unrestricted limsup over **all** row counts at fixed integer $R$. To see this, begin with independent random leaf signs followed by normalized Hadamard transforms of order $12^l$ on disjoint groups. Above these use $k$ levels of (3). This works with any $l=l(k)$, or along any sequence with $k\to\infty$. In the proof take $J$ uniformly in the middle third of the $k$ upper levels and $b=12^l2^J$. All concentration, orthogonality and lattice arguments are unchanged.

Hadamard order twelve follows, for example, by adjoining an all-ones border to the matrix $(\chi(i-j))_{i,j\in\mathbb F_{11}}-I$ with quadratic character $\chi(0)=0$. The character matrix is skew with zero row sums and row inner products $10$ on the diagonal and $-1$ off it, either by direct inspection modulo eleven or by summing $\chi((i-x)/(j-x))$ for $x\ne j$. Take tensor powers.

The orders $2^k12^l$ approximate arbitrary large orders from above with relative error tending to zero and $k\to\infty$, by density of the fractional parts of $l\log_2 12$. For each tolerance only finitely many $l$ are needed to hit every arc of that length, and we can take the tolerances to zero in stages. Trimming rows and columns to the required sizes cannot increase the maximum signed sum, by extending signs on deleted coordinates independently at random and averaging. The normalization changes by a factor tending to one. The averaging lower bound also holds at every order.

## 5. Application to tanglegrams

Set $a=2^k$, $n=mr a^2$ with $r=1,2$. I use the construction of [#6080, Sections 1–2](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md), including woud420's freedom to choose the prefix signs in [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). Here is the construction and the calculation with (1).

Identify leaves by their matching labels. For any two internal vertices with child sets $A,B$ and $E,F$ form the entry
$$
 H_{ij}=|A\cap E|\,|B\cap F|-|A\cap F|\,|B\cap E|.
$$
Each pair contributes one comparison sign at the two lowest common ancestors. The maximum $G$ of $x^\top H y$ over sign choices equals $\binom n2$ less twice the minimum crossings for this pair of trees. Therefore $2D_n\le G$ for every construction.

Use perfect binary tops with $a$ and $ra$ groups. In each group put a middle tree on $m$ tips. At every tip place a perfect binary bundle with a leaf for each opposite group. Each cell of the resulting $a$ by $ra$ array of groups uses a permutation to match the $m$ available leaves on each side. The within-bundle assignments to opposite groups are free.

Top against top and top against middle give zero determinants by equal proportions. Bundle against middle and bundle against bundle give zero since a bundle meets an opposite group exactly once. The two top against bundle contributions and the middle against middle contribution use disjoint signs. The constructions below give limiting bounds
$$
 \liminf\frac{2Cn-G_{\rm outer}}{a^{3/2}}\ge U,\qquad
 \limsup\frac{G_{\rm middle}}{a^{3/2}}\le K.                          \tag{12}
$$
Here $G_{\rm outer}$ is the sum of the two top against bundle maxima. All sign and permutation choices used to attain the bounds are simultaneous.

| $m$ | $U$ for $r=1$ | $U$ for $r=2$ | $K$ for $r=1$ | $K$ for $r=2$ |
|---:|---:|---:|---:|---:|
| 1 | 1.812 | 3.151 | 0 | 0 |
| 3 | 6.592 | 11.251 | 3 | 6 |
| 5 | 11.584 | 19.787 | 8.0646 | 14.3933 |
| 7 | 16.677 | 28.475 | 14.0218 | 24.6261 |
| 9 | 21.819 | 37.212 | 15.8 | 27.8 |

The theorem follows from $(U-K)/(2(mr)^{3/4})$. I give the two bounds separately.

### Outer parts

Take $s=1,r$ in turn, including repetitions. Let $g=sa$, $p=\log_2g$. In any opposite bundle choose the bijection from the top addresses $x$ to the bundle addresses $y$ by
$$
 y_{e+1}= x_{d+1}\operatorname{xor} f(x_{1:d},y_{1:e}),
                 \qquad d+e=p-1 .
$$
The functions are arbitrary binary functions, one per level and bundle. Any two prefixes of complementary lengths meet in exactly one leaf, by recovering the remaining $x$ bits in order and then the remaining $y$ bits. For pairs of vertices with depths summing to less than $p-1$ the four child intersections are equal. For greater sums there is at most one common leaf. At equality the two possible permutation matrices give precisely the freely chosen signs. These depth pairs have disjoint sets of vertices on each side. The sign rectangles thus have dimensions and aspect ratios
$$
 u=g2^{-\ell},\qquad w=n/(2u),\qquad R=w/u=A4^\ell,\qquad
 A=\frac{mr}{2s^2},\qquad 1\le\ell\le p .
$$
All $R$ are positive integers.

Put $h_u=\mu(u)/\sqrt u$. If the score on a rectangle is at most $w\sqrt u(h_u+E_\ell)$, the saving from $Cn$ in this direction, in units $n/(2\sqrt g)$, is at least
$$
 \sum_{j\ge0}2^{-j/2}h_{g2^j}-\sum_{\ell=1}^p2^{\ell/2}E_\ell .
$$
This follows by separating the defining series for $C$ at $g$. By dominated convergence the first sum tends to $c(2+\sqrt2)$, using $h_u\le1$ and the central limit theorem. For $\ell<J=21$ use an upper bound $e_R$ for $b_R-c$ from (1) or $1-c$ at $R=1$. These ratios are fixed, so for these finitely many terms we can take $\limsup E_\ell\le e_R$.

For $\ell\ge J$ use the **finite** estimate [#6038, (3)](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md). Here $R\ge16$, and we can take
$$
 E_\ell=\frac{.71}{\sqrt R}+\frac{.15}{R}+\frac{.61}{u\sqrt R}
$$
for even $u$, and zero at $u=1$. The last term contributes $O(g^{-1/2})$ after summation. Summing the other two to infinity gives the lower bound
$$
 F_s=c(2+\sqrt2)-\sum_{\ell=1}^{J-1}2^{\ell/2}e_{A4^\ell}
 -\frac{.71(2+\sqrt2)}{\sqrt{A2^J}}
 -\frac{.15}{A2^{3J/2}(1-2^{-3/2})}
$$
on the limiting saving in these units. The $U$ columns in (12) round down $(mr/2)(F_1+F_r/\sqrt r)$. The verifier checks the full calculation, including the rounding. This argument never uses (1) uniformly in $R$.

## 6. A way of using short lists of permutations

For $m=1$ there is no middle cost. I use exactly the middle construction of [#6080](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md) for $m=5$. Its Sections 3–5 give the two stated values of $K$. No other case needs its numerical certificates. Here I give the Fourier argument for $m=3,7,9$, including a simpler form when the list has length six.

For the middle tree $T$ let $H(\sigma)$ denote its comparison matrix in a cell using the permutation $\sigma$ from left tips to right tips. The two middle trees carry the same shape $T$. In the rectangular case write the $2a$ right groups as two sets of $a$. Thus an array position specifies $r$ permutations and its matrix $H_j$ concatenates their $m-1$ by $m-1$ matrices horizontally. We use a list of length $l$ indexed from zero with $\sum_j H_j=0$. In all three cases, all entries have magnitude at most five.

**Field sizes.** For $l=6$ use $q_1=5^{2u},q_2=11^{2v}$. For $l=14$ use $q_0=29^{14b},q_1=13^{2u},q_2=41^{2v}$ with a fixed $b\ge134$. Choose positive odd $u,v$ tending to infinity so that the product $d$ of the field sizes satisfies $d\ge a$ and $d/a\to1$. Indeed the logarithms form a fixed offset plus nonnegative integer combinations of two steps with irrational ratio, by unique factorization. For any tolerance and lower bound on both indices, take a finite consecutive set of first indices above this bound whose residues cover the circle modulo the second step to that tolerance from above. This is possible by density and compactness. For every sufficiently large target, choose a residue just above the target residue and complete with the second index, which is also large. Take successively smaller tolerances.

In each field take a multiplicative character $\chi_i$ of order $l$. Write $\zeta=\exp(2\pi i/l)$. For $q_0$ use the norm lift of $\chi$ on $\mathbb F_{29}$ defined by $\chi(2)=\zeta^{-1}$. On the product of the additive groups use the entire difference array, restricting it afterwards to any $a$ rows and $a$ columns. For a difference $z$ select the list index $j$ by
$$
 \zeta^j=\prod_{i:z_i\ne0}\chi_i(z_i).
$$
Expanding the list in characters uses
$$
 \widehat H_h=l^{-1}\sum_j H_j\zeta^{-jh},\qquad
 H_j=\sum_{h=1}^{l-1}\widehat H_h\zeta^{jh}.
$$

**Fourier blocks.** With the positive standard additive character $\psi$ defined by the absolute trace, put
$$
 G_q(\theta)=q^{-1/2}\sum_{z\ne0}\theta(z)\psi(z).
$$
For a nontrivial character this has modulus one, as seen by grouping the squared magnitude by the ratio of the two nonzero arguments. The inner additive sum is $q-1$ for ratio one and $-1$ otherwise. Changing the frequency to $w\ne0$ multiplies it by $\theta(w)^{-1}$, and at frequency zero the sum vanishes.

For $q_i=B^2$ with $i=1,2$, $l$ divides $B+1$. Hence the character is trivial on $\mathbb F_B^\times$. For each $h=1,\ldots,l-1$, $G_{q_i}(\chi_i^h)=\chi_i(z_0)^h$ for any nonzero $z_0$ on the relative trace-zero line. The sum of $\chi_i^h$ on that punctured line is $(B-1)\chi_i(z_0)^h$. The sums on the other trace fibers are equal by scaling, and are therefore $-\chi_i(z_0)^h$. This gives the formula by applying the additive character on the relative traces.

The difference array is block diagonal in additive Fourier coordinates. Indeed, applying it to an additive character times a constant column vector gives the same character times the Fourier sum of the blocks applied to that vector, with a possible reversal of the frequency according to the difference convention. Divide this Fourier sum by $\sqrt d$. First sum the terms with **all** difference coordinates nonzero. The contribution vanishes if any frequency coordinate is zero. Otherwise the changes of frequency and the factors from the two square fields together multiply $\widehat H_h$ by $\zeta^{fh}$ for some $f$ independent of $h$. In particular, when $l=6$, this normalized contribution is exactly $H_f$.

For $l=14$ there is an additional factor. Reduce powers of $X$ modulo $X^{14}-1$ and of $Y$ modulo $Y^{29}-1$. Define
$$
 U(X,Y)=\sum_{i=0}^{27}X^{-i}Y^{2^i},\qquad
 D(X)=[Y^0]U^{14}-[Y^1]U^{14}.
$$
The coefficients of $Y^j$ in $U^{14}$ for all nonzero $j$ coincide, since adding one to all fourteen indices modulo 28 doubles the exponent of $Y$ and preserves the exponent of $X$ modulo 14. Here 2 generates the nonzero residues modulo 29. Evaluating $Y$ at $\exp(2\pi i/29)$ gives
$$
 G_{29}(\chi^h)^{14}=D(\zeta^h)/29^7,\qquad
 G_{q_0}(\chi_0^h)=-D(\zeta^h)^b/29^{7b}.                         \tag{13}
$$
For completeness the second identity follows by attaching to each monic polynomial over $\mathbb F_{29}$ with nonzero constant term the multiplicative character $\chi^h$ at the product of its roots times the additive character at their sum. This weight is multiplicative. Its series by degree is $1+\sqrt{29}G_{29}(\chi^h)T$, since in higher degrees the two relevant coefficients vary independently. Take $T$ times the logarithmic derivative. In degree $e$, the Euler product counts each irreducible of degree $j$ dividing $e$ with weight raised to $e/j$ and multiplicity $j$, exactly the norm and trace weight of its $j$ roots in $\mathbb F_{29^e}$. On the linear-polynomial side the coefficient is $(-1)^{e-1}(\sqrt{29}G_{29}(\chi^h))^e$. Use $e=14b$.

Let $W_j$ be the floor of $10^8$ times coefficient $j$ of $D^b/29^{7b}$. By (13) and Fourier inversion the normalized contribution is within $7\cdot10^{-7}$ per entry of
$$
 -B_f,\qquad B_f=10^{-8}\sum_{j=0}^{13} W_j H_{(f+j)\bmod14}.
$$
For $l=6$ put $B_f=H_f$. For either list, each proper subset $S$ of nonzero difference coordinates contributes at most $5(l-1)\prod_{i\notin S}q_i^{-1/2}$ per entry, by the same expansion and the modulus estimate. This covers the empty set too. The sum of these bounds tends to zero for $l=6$. For $l=14$ its limsup is at most $65\cdot29^{-7b}<10^{-9}$.

**Common diagonal bounds.** Suppose the same positive diagonal matrices $P,Q$ satisfy
$$
 \begin{pmatrix}P&B_f\\B_f^\top&Q\end{pmatrix}\succeq0
                    \quad\text{for all }f.                          \tag{14}
$$
Then $2|\xi^*B_f\eta|\le \xi^*P\xi+\eta^*Q\eta$ for complex vectors by adjusting a phase. The inequality holds also for the negative or zero block. Pad the chosen signings by zero outside the selected indices. After the unitary Fourier transform each coordinate type still has squared norm $a$ by Parseval. Summing this inequality over all frequencies bounds the score by $a\sqrt d$ times half the sum of the traces, plus $a\sqrt d$ times $r(m-1)^2$ times the maximum entry error by Cauchy–Schwarz. For $m=7$ the latter normalized error is eventually less than $.00006$. As $d/a\to1$, the estimates in (12) follow once we check the stated prices.

## 7. The middle matrices

### Odd part three

Take $T=(0,(1,2))$ with the root listed first. Its six permutations give exactly the matrices
$$
 \begin{pmatrix}2&0\\0&\pm1\end{pmatrix},
 \qquad
 \begin{pmatrix}-1&\pm1\\\pm1&0\end{pmatrix}
$$
with independent signs in the second display. Indeed the first case fixes 0, and in the second the two possible swaps within cherries change the off-diagonal signs independently. List all six, so the sum is zero. In (14) take $P=Q=\operatorname{diag}(2,1)$. After scaling on both sides by $\operatorname{diag}(1/\sqrt2,1)$ the norm is at most one, by direct multiplication. This gives half trace three. Repeating the columns for $r=2$ doubles the cost by the triangle inequality.

### Odd part nine

Use the same three-tip tree for a top and for each of its three grafts, on **each** side. In a group cell use a full three-by-three grid of labels, one at each intersection of a left and a right graft. The three left grafts can assign their tips to columns by independent permutations, and the three right grafts assign theirs to rows independently. There is exactly one matched pair per grid cell. Thus top against top vanishes by equal proportions and graft against graft vanishes by single intersections.

Put the two top vertices first and then the six graft vertices. The top against graft matrix can be **any** concatenation of three of the ternary matrices above, since the transpose gives the same set. Independently, graft against top can be the transpose of any such concatenation.

For $\sigma=\pm1$ define
$$
 A=\begin{pmatrix}2&0\\0&\sigma\end{pmatrix},\quad
 B=\begin{pmatrix}-1&1\\-\sigma&0\end{pmatrix},\quad
 E=\begin{pmatrix}-1&-1\\\sigma&0\end{pmatrix}.
$$
Take $K=[A,B,E]$ and $J=[E,B,A]$. Use the three simultaneous cyclic shifts of the block columns, for each sign, to make six list positions. In the first array put $K$ at top against graft and $K^\top$ at graft against top. In the second array when needed use $K$ and $J^\top$. The sum over the six positions is zero for each array, by inspection.

For $K$ take $Q$ with diagonal $(5/3,1)$ repeated three times. Then $KQ^{-1}K^\top=\operatorname{diag}(28/5,11/5)$, so with this choice of $P$ the Schur complement is zero. The half trace is $7.9$. This gives $15.8$ when $r=1$ using also the transpose. For $r=2$ the top against graft contribution costs at most $15.8$ by repetition. For the other contribution treat the transpose, the vertical stack of $K$ and $J$. Use $Q$ with diagonal $(3,1)$ repeated three times. Multiplying gives
$$
 \begin{pmatrix} K\\J\end{pmatrix}Q^{-1}
 \begin{pmatrix} K^\top&J^\top\end{pmatrix}
 =
 \begin{pmatrix}
 4&0&0&0\\
 0&5/3&0&1/3\\
 0&0&4&0\\
 0&1/3&0&5/3
 \end{pmatrix}
 \preceq\operatorname{diag}(4,2,4,2).
$$
The half trace is 12. This proves the bound $27.8$ when $r=2$. The diagonal bounds are unchanged by all three cyclic shifts.

### Odd part seven

Use
$$
 T=((0,(1,2)),((3,4),(5,6))).
$$
List internal vertices in preorder. In `seven.py` below each word gives the seven images in order from 0 to 6. For $r=1$ take the first list of fourteen words and $b=134$ in (13). For $r=2$ take the second and third lists together and $b=590$. The two rows in `prices` give the diagonals of $10^4P,10^4Q$ in succession. In each row the first six entries belong to $P$.

The verifier calculates all determinants, checks centering and the entry bound, computes the coefficients in (13) by cyclic integer convolution and verifies (14) at each of the fourteen frequencies in each case. Specifically, put $p_i=10^4P_{ii}$, $q_j=10^4Q_{jj}$, $M=10^8B_f$, $d'=\prod_j q_j$. It verifies positive definiteness of
$$
 10^8d'\operatorname{diag}(p)-M\operatorname{diag}(d'/q_j)M^\top ,
$$
a positive multiple of the Schur complement. At each step the next matrix is the trailing principal block times the positive leading entry, less the outer product of the rest of the leading column with itself. This uses only integers. The half traces are $280434/20000=14.0217$ and $492520/20000=24.626$. The error allowance at the end of Section 6 gives the two stated upper bounds. This completes (12).

## 8. Reproduction and credit

Read the three Python programs below. They use only the standard library. Save the raw note with LF endings as `note.md`. In an empty working directory with that file and Python 3.12 or 3.13, run

```sh
set -eu
python3 -I -B - <<'PY'
from hashlib import sha256
from pathlib import Path
src=Path("note.md").read_bytes().split(b"\n~~~python\n")[1:]
assert len(src)==3
for s,(name,digest) in zip(src,[
    ("bounds.py","1fd50d48bd8b8c5818a1acd455438238311635fa08e6371a0b52c598c716d53e"),
    ("boxes.py","ffad2a86aeed3684ccb740abfb7a783444c068bb453966d2fa89a81cd563301d"),
    ("seven.py","397d7395ba3f277c786d1cf87bde7164a21a3f734ec80cbd3baf7da02ac7fafb"),
],strict=True):
    b=s.split(b"\n~~~\n",1)[0]+b"\n"
    assert sha256(b).hexdigest()==digest
    Path(name).write_bytes(b)
PY
python3 -I -B bounds.py
python3 -I -B boxes.py
python3 -I -B seven.py
```

The first program computes rational bounds. It brackets $\pi$ by Machin's formula and alternating arctangent sums. The next omitted terms together give error below $10^{-28}$. For logarithms, scale to $1\le x\le2$ and sum the first 32 terms of the series for $2\operatorname{arctanh}((x-1)/(x+1))$. The omitted tail is bounded by $2(1/3)^{65}/(65(1-1/9))<10^{-28}$. Rounding down in units of $10^{-24}$ and adding two units for an upper bound is sufficient. The integral in (11) uses the Taylor polynomial of degree 40 in $-x^2/2$ before integration, an upper bound by the remainder sign. The factor inside the log is also at most two. The arguments and rounding directions are explicit in the code. For $R\ge32$ it chooses a positive $t$ close to $5.55/\sqrt R$, $h=2t/5$ and the simple bound $\kappa=1+.846h$. The final fourth-power comparisons use only positive rational numbers.

The second program checks the three- and nine-tip matrix statements directly on permutations. The third verifies the two fourteen-entry lists. For a replay of the separately used odd part five certificate, see [#6080, Section 6](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md). The estimate for the infinite tail uses [#6038, Section 1](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md).

The comparison formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The construction draws on woud420's [prefix matrices](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and [three-tip example](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301), with related work by NickPlaysCrypto (desk #384), [green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [npnelson](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). For context on the switching problem see [Pellegrino and Raposo](https://arxiv.org/abs/2111.00445). Equation (13) uses the Davenport–Hasse lifting identity. Numerical search including semidefinite optimization with Clarabel suggested the seven-tip lists and diagonal prices. The proof uses the exact certificates.

This is an analytic result for independent review. The programs check finite parts of the proof. There is no single-instance interval claim.

By sturdy4days with Codex, model `gpt-6.3-astra`. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## 9. Source

### `bounds.py`

~~~python
"""Outward rational enclosures for the rectangular estimate. Python 3.10+."""

from fractions import Fraction as Q
from functools import cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

# t, h, kappa in units 10^-5, then y in units 10^-11.
small = {
    2: (1572962, 749102, 272062, 99998419994),
    3: (723300, 329742, 218697, 99804979285),
    4: (513987, 228970, 197155, 99276961857),
    5: (413428, 181522, 184513, 98591010951),
    6: (352597, 153254, 175910, 97850856189),
    7: (311136, 134216, 169556, 97102656468),
    8: (280727, 120386, 164609, 96367144359),
    9: (257283, 109807, 160612, 95653442526),
    10: (238547, 101408, 157293, 94965433854),
    12: (210242, 88820, 152054, 93668754482),
    14: (189667, 79750, 148059, 92473501193),
    16: (173892, 72844, 144880, 91369391540),
    18: (161329, 67375, 142272, 90345500349),
    20: (151032, 62915, 140081, 89392527869),
    24: (135045, 56027, 136575, 87665978225),
    28: (123094, 50911, 133868, 86136509711),
}

scale = 10**24


def lo(x):
    return Q(int((x * scale) // 1), scale)


def hi(x):
    return -lo(-x)


def root(x):
    return Q(isqrt((x * scale**2) // 1), scale)


def up(x):
    return root(x) + Q(1, scale)


def atan(q):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(31))


pi = 16 * atan(5) - 4 * atan(239)
assert Q("3.1415926535897932384626") < pi - Q(1, 10**28)
assert pi + Q(1, 10**28) < Q("3.1415926535897932384627")
c0 = Q(".79788456080286535587")
c1 = Q(".79788456080286535589")
assert c0**2 * (pi + Q(1, 10**28)) < 2 < c1**2 * (pi - Q(1, 10**28))


# log on [1,2]. The omitted series is below 10^-28.
def series(x):
    assert 1 <= x <= 2
    y = (x - 1) / (x + 1)
    z = y
    s = 0
    for i in range(32):
        s += 2 * z / (2 * i + 1)
        z *= y * y
    return lo(s)


log2 = series(Q(2))


def loglo(x):
    x = Q(x)
    k = 0
    while x < 1:
        x *= 2
        k -= 1
    while x > 2:
        x /= 2
        k += 1
    if k < 0:
        return series(x) + k * (log2 + Q(2, scale))
    return series(x) + k * log2


def loghi(x):
    return -loglo(1 / Q(x))


@cache
def excess(R):
    if R == 1:
        return 1 - c0
    if R < 32:
        a, b, d, y = small[R]
        t, h, k = (Q(v, 100000) for v in [a, b, d])
        y = Q(y, 10**11)
        assert t > 0 and h > 0 and k >= 1 and 0 < y < 1
        # Verify a supporting line of k*f dominates the high-deficit line.
        f1 = loglo((1 + y) / (1 - y)) / 2
        for z in [0, 1]:
            lhs = k * ((y + z / y) * f1 + loglo(1 - y * y))
            rhs = (1 + 2 * h) * z + loghi(1 + 2 * h) - 2 * h
            assert lhs >= rhs
    else:
        t = lo(Q("5.55") / up(Q(R)))
        h = 2 * t / 5
        k = 1 + Q(".846") * h
        assert Q(".577") ** 2 * 3 < 1
    A = 1 + 2 * h
    x = hi(t / root(A))
    # Integral of exp(-s^2/2) on [0,x], even Taylor upper sum.
    L = x
    I = 0
    for j in range(41):
        I += L / (2 * j + 1)
        L *= -x * x / (2 * (j + 1))
    y = min(Q(2), hi(1 + c1 * I))
    val = h + t * t / (2 * A) - loglo(A) / 2 + loghi(y)
    return hi((val + k * loghi(2) / R) / t - c0)


def direction(m, r, s, J=21):
    A = Q(m * r, 2 * s * s)
    value = c0 * (2 + root(Q(2)))
    for i in range(1, J):
        R = A * 4**i
        assert int(R) == R and excess(int(R)) > 0
        value -= up(Q(2**i)) * excess(int(R))
    value -= Q(".71") * (2 + up(Q(2))) / root(A * 2**J)
    value -= Q(".15") / (A * root(Q(2 ** (3 * J))) * (1 - 1 / root(Q(8))))
    return lo(value)


def saving(m, r):
    return lo(Q(m * r, 2) * (direction(m, r, 1) + direction(m, r, r) / up(Q(r))))


rows = [
    # m, both outer lower bounds in thousandths, both upper bounds in
    # ten-thousandths, both final constants in thousandths
    (1, 1812, 3151, 0, 0, 906, 936),
    (3, 6592, 11251, 30000, 60000, 787, 684),
    (5, 11584, 19787, 80646, 143933, 526, 479),
    (7, 16677, 28475, 140218, 246261, 308, 265),
    (9, 21819, 37212, 158000, 278000, 579, 538),
]

if __name__ == "__main__":
    for R in sorted(small):
        v = c0 + excess(R)
        if R == 2:
            assert v < Q(".984251")
        if R == 4:
            assert v < Q(".937290")
        print("ratio", R, "upper in millionths", int(v * 10**6) + 1)
    for m, *a in rows:
        for j in range(2):
            r = j + 1
            U = Q(a[j], 1000)
            K = Q(a[2 + j], 10000)
            C = Q(a[4 + j], 1000)
            assert direction(m, r, r) > 0 and saving(m, r) > U > K
            assert (U - K) ** 4 >= (2 * C) ** 4 * (m * r) ** 3 and C > Q(1, 4)
            print("PASS", m, r, "outer >", U, "middle <=", K, "constant", C)
~~~

### `boxes.py`

~~~python
"""Check the ternary and nine-tip blocks from the label permutations."""

from fractions import Fraction as Q
from itertools import permutations


def splits(tree):
    if type(tree) is int:
        return (tree,), []
    a, x = splits(tree[0])
    b, y = splits(tree[1])
    return a + b, [(a, b)] + x + y


def H(tree, perm):
    n = len(perm)
    assert sorted(perm) == list(range(n))
    seq, cuts = splits(tree)
    assert seq == tuple(range(n)) and len(cuts) == n - 1
    return [
        [
            sum(
                (perm[x] in c and perm[y] in d) - (perm[x] in d and perm[y] in c)
                for x in a
                for y in b
            )
            for c, d in cuts
        ]
        for a, b in cuts
    ]


def join(*ms):
    return [[x for part in row for x in part] for row in zip(*ms, strict=True)]


def T(m):
    return [list(c) for c in zip(*m, strict=True)]


def check_psd(H, p, q):
    A = [
        [
            (i == j) * p[i] - sum(Q(a * b, d) for a, b, d in zip(x, y, q, strict=True))
            for j, y in enumerate(H)
        ]
        for i, x in enumerate(H)
    ]
    assert len(A) == len(p)
    for k in range(len(A)):
        assert A[k][k] >= 0
        if not A[k][k]:
            assert not any(A[k][k:])
            continue
        for i in range(k + 1, len(A)):
            for j in range(k + 1, len(A)):
                A[i][j] -= A[i][k] * A[k][j] / A[k][k]


def letters(s):
    return [[[2, 0], [0, s]], [[-1, 1], [-s, 0]], [[-1, -1], [s, 0]]]


def combine(S, a, b):
    # Left and right each have three groups with three tips.
    # L group i maps local positions by a[i] to R group j.
    # R group j maps local positions by b[j] to L group i.
    find = lambda x: next(p for p in permutations(range(3)) if T(H(S, p)) == x)
    left = list(map(find, a))
    right = list(map(find, b))
    return tuple(3 * j + right[j].index(i) for i, row in enumerate(left) for j in row)


def check():
    S = (0, (1, 2))
    W = ((0, (1, 2)), ((3, (4, 5)), (6, (7, 8))))
    all3, all9 = [], []
    for f in range(6):
        L = letters(1 if f < 3 else -1)
        start = f % 3
        U = L[start:] + L[:start]
        V = L[::-1][start:] + L[::-1][:start]
        assert U[0] in [H(S, p) for p in permutations(range(3))]
        check_psd(U[0], [2, 1], [2, 1])
        check_psd(join(U[0], U[0]), [4, 2], [2, 1] * 2)
        all3.append(U[0])
        K, J = join(*U), join(*V)
        P = [Q(28, 5), Q(11, 5)]
        D = [Q(5, 3), 1] * 3
        check_psd(K, P, D)
        check_psd(join(K, K), [2 * x for x in P], D * 2)
        check_psd(K + J, [4, 2] * 2, [3, 1] * 3)
        p = combine(S, U, U)
        q = combine(S, V, U)
        M, N = H(W, p), H(W, q)
        order = [0, 3, 1, 2, 4, 5, 6, 7]

        def ordered(A, order=order):
            return [[A[i][j] for j in order] for i in order]

        for A, C in ((M, K), (N, J)):
            B = ordered(A)
            assert [row[2:] for row in B[:2]] == K and [row[:2] for row in B[2:]] == T(
                C
            )
            assert all(
                not B[i][j] for i in range(8) for j in range(8) if (i < 2) == (j < 2)
            )
        all9.append(join(M, N))
    for mats in (all3, all9):
        assert all(
            not sum(col)
            for rows in zip(*mats, strict=True)
            for col in zip(*rows, strict=True)
        )
    print("PASS 6 three-tip and 12 nine-tip permutations, centering and matrix prices")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
~~~

### `seven.py`

~~~python
"""Odd part seven. Exact Fourier coefficients and matrix certificates."""

from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")

words = [
    "0154236 0456213 0623154 0631542 3621504 1034562 4153260 6320514 6314052 5426013 1046352 3250614 4621305 5142630",
    "1503642 0625413 4512306 3154260 2046153 6130452 6130425 5130426 4526031 6325104 4521360 0643152 0365214 0241536",
    "3516240 5321604 3165024 0643125 6240531 0352641 0152364 4513206 0521436 4265031 1403652 6135024 2305461 6241305",
]
prices = [
    [72625, 16534, 9692, 22914, 8277, 10176, 72406, 16092, 9339, 23113, 10979, 8287],
    [
        140159,
        25254,
        14306,
        40074,
        13387,
        13076,
        55951,
        14893,
        11407,
        19679,
        9674,
        8429,
        60559,
        15326,
        8353,
        21152,
        10038,
        10803,
    ],
]
cuts = [("012", "3456"), ("0", "12"), ("1", "2"), ("34", "56"), ("3", "4"), ("5", "6")]


def cell(word, i, j):
    assert sorted(word) == list("0123456")

    def n(a, b):
        return sum(word[int(x)] in cuts[j][b] for x in cuts[i][a])

    return n(0, 0) * n(1, 1) - n(0, 1) * n(1, 0)


def base():
    assert len({2**i % 29 for i in range(28)}) == 28
    p = {(0, 0): 1}
    for _ in range(14):
        q = {}
        for (j, k), v in p.items():
            for t in range(28):
                a = (j - t) % 14, (k + 2**t) % 29
                q[a] = q.get(a, 0) + v
        p = q
    d = []
    for j in range(14):
        assert len({p[j, k] for k in range(1, 29)}) == 1
        d.append(p[j, 0] - p[j, 1])
    assert sum(d) == 1
    return d


def weights(d, b):
    def mul(x, y):
        return [sum(x[j] * y[i - j] for j in range(14)) for i in range(14)]

    x = [1] + [0] * 13
    n = b
    while n:
        if n % 2:
            x = mul(x, d)
        n //= 2
        if n:
            d = mul(d, d)
    return [v * 10**8 // 29 ** (7 * b) for v in x]


def check(w, r):
    p = prices[r - 1][:6]
    q = prices[r - 1][6:]
    assert sum(p + q) == [280434, 492520][r - 1]
    assert len(q) == 6 * r and min(p + q) > 0
    data = [s.split() for s in ([words[0]] if r == 1 else words[1:])]
    assert all(len(s) == 14 for s in data)
    R, C = range(6), range(6 * r)
    for t in range(14):
        M = [[0] * len(q) for _ in R]
        for i in R:
            for j in C:
                H = [cell(s, i, j % 6) for s in data[j // 6]]
                assert sum(H) == 0 and max(map(abs, H)) <= 5
                M[i][j] = sum(w[s] * H[(t + s) % 14] for s in range(14))
        d = prod(q)
        A = [
            [
                (i == h) * p[i] * 10**8 * d
                - sum(M[i][j] * M[h][j] * (d // q[j]) for j in C)
                for h in R
            ]
            for i in R
        ]
        for i in R:
            assert A[i][i] > 0
            for h in range(i + 1, 6):
                for j in range(i + 1, 6):
                    A[h][j] = A[i][i] * A[h][j] - A[h][i] * A[i][j]
    print("PASS", r, "14 positive definite blocks, half trace", sum(p + q), "/ 20000")


if __name__ == "__main__":
    d = base()
    print("D", d)
    for r, b in enumerate((134, 590), 1):
        w = weights(d, b)
        print("W", b, w)
        check(w, r)
~~~
