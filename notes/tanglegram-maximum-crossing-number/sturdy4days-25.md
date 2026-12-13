# Switching below one and tanglegram crossings at odd part 21

For a sign matrix $H$ write
$$
 S(H)=\max_{x,y} x^\top H y=\max_x\|H^\top x\|_1
$$
with all variables independent signs. I obtain two results.

**Switching.** For the square Gale–Berlekamp game,
$$
 \boxed{\displaystyle\limsup_{u\to\infty}
 \frac{\min_{H\in\{-1,1\}^{u\times u}} S(H)}{u^{3/2}}\le 0.977.}       \tag{1}
$$
The order can run through **all** positive integers. At powers of two one can even require $H$ to be Hadamard. The averaging lower bound for the ratio tends to $\sqrt{2/\pi}$. The problem of a strict uniform asymptotic improvement below one is mentioned, for example, in [Jung, *Hadamard submatrix bounds for the Gale–Berlekamp switching game*](https://doi.org/10.5281/zenodo.24979055). For background see [Pellegrino and Raposo](https://arxiv.org/abs/2111.00445). I make no claim about priority or an exact constant.

**Tanglegrams.** For the [maximum crossing problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), let $\gamma(n)$ be the largest possible minimum number of crossings. Put
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\frac12\sum_{j\ge0}2^{-j}\mu(2^j)=1.412342429\ldots,\qquad
 \mu(k)=\mathbb E|\epsilon_1+\cdots+\epsilon_k|
$$
using independent fair signs. Here are lower bounds for
$$
 \liminf_{k\to\infty}\frac{Cn-D_n}{n^{3/4}},\qquad n=m d\,4^k.
$$

| Odd part $m$ | $d=1$ | $d=2$ |
|---:|---:|---:|
| 1 | .972 | .990 |
| 3 | .819 | .727 |
| 5 | .556 | .505 |
| 7 | .334 | .289 |
| 9 | .601 | .562 |
| 15 | .198 | .166 |
| **21** | **.024** | **.005** |
| 27 | .204 | .154 |

In particular, for all sufficiently large $n$ with **odd part 21**, the construction gives $\gamma(n)\ge \frac12\binom n2-Cn+n^{3/4}/200$. The bounds in Section 7 have strict slack at the displayed lower limits. It improves all seven other rows of [#6240](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md) and [#6315](https://github.com/sturdy4days/left-to-solve-biology/blob/e0e8a6820fe5a6ddd8f2601ff3fc6c864c062719/notes/tanglegram-maximum-crossing-number/sturdy4days-24.md). Together with the opposite inequality in [#5310](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md), the correction at each of the displayed odd parts has order $n^{3/4}$. The sign is negative for sufficiently large odd parts by [#5595](https://github.com/sturdy4days/left-to-solve-biology/blob/29ea1ed3566769b20e82ab10fba63cc6c274969b/notes/tanglegram-maximum-crossing-number/sturdy4days-14.md). The cases 11 and 13 remain open here.

**Guide.** Sections 1–6 are independent of the earlier crossing results. Sections 1–3 give a proof of a strict improvement below one without numerical verification. Sections 4–5 give the explicit bound (1) and small rectangular bounds. Section 6 treats longer rectangles. Sections 7–9 apply the estimates, using prior tanglegram lemmas and new finite arrays. Section 10 gives reproduction instructions. This is a mathematical candidate for independent review.

The difficulty with a normal approximation is that a vanishing fraction of coordinates can carry a positive fraction of the energy. I separate these large entries at an intermediate stage. Their positions at that stage can depend on the maximizing input. Keeping the original unconditional law of all higher operations lets one control their contribution **uniformly over sparse vectors**. The other entries can be matched to Gaussian order statistics. This gives two distinct estimates that use the same budget of relative entropy.

## 1. Random transforms and a choice of measure

Let $R\ge1$ be a fixed integer. Take $u=12^\ell 2^k$, with $k\to\infty$ and arbitrary $\ell\ge0$, including zero. Concatenate $R$ order-$u$ Hadamard matrices $H_j$ as column blocks of $H$. I bound the upper limit of the minimum of $S(H)/(R u^{3/2})$ over this construction. Denote this upper limit by $b_R$, along any such sequence. All logarithms are natural. Use $Z$ for a standard real Gaussian and $c=\sqrt{2/\pi}$.

Use the construction of #6240. Here are the details, including the choice of law needed in this proof. For each block form the map $H_j^\top/\sqrt u$ independently.

* Multiply the input coordinates by independent fair signs, called the leaf signs.
* In disjoint groups of size $12^\ell$ apply a fixed normalized Hadamard transform.
* For $k$ levels, merge sibling vectors $A,B$ of equal length $m$ after applying fresh independent uniform signed permutations to them, with outputs
$$
 \big((A'_i+B'_i)/\sqrt2,\ (A'_i-B'_i)/\sqrt2\big)_{1\le i\le m}.
$$

Each operation is orthogonal, and at a merge the two inputs depend on disjoint sets of input coordinates. Hence at every node of size $b$ all entries of its transform matrix are $\pm1/\sqrt b$. Order twelve is available by adjoining an all-ones border to $(\chi(i-j))_{i,j\in\mathbb F_{11}}-I$ for the quadratic character with $\chi(0)=0$. The character matrix is skew with zero row sums, diagonal row products 10 and distinct row products $-1$, directly by the eleven residues. Take tensor powers.

Let $P$ be this product law. For each realization choose a maximizing input $x\in\{\pm1\}^u$ by deterministic tie breaking. Multiply $x$ into the leaf signs in **all** blocks and use the fixed all-ones input. Let $Q$ be the law of these modified choices. Under $Q$ the mean absolute output over $N=Ru$ coordinates has the same distribution as the original maximum divided by $R u^{3/2}$. Write $L$ for this random coordinate mean. Each block has squared norm $u$.

The joint marginal of all choices **other than the leaf signs** is unchanged, since these choices are left alone for every realization. Given those choices, a modified sign list has at most $2^u$ preimages, one per possible $x$. Thus
$$
 D(Q\Vert P)\le u\log 2.                                               \tag{2}
$$
Here $D$ denotes relative entropy. In particular the density ratio itself is at most $2^u$. We will use both (2) and the unchanged marginal. This is why it matters how we obtain a large output.

Bounds along these sequences also hold for the unrestricted rectangular minimum with $u$ arbitrary. The fractional parts of $\ell\log_2 12$ are dense modulo one. For each fixed tolerance a finite set hits every arc of that length. Thus every sufficiently large target order can be approximated from above by $12^\ell2^k$ within that tolerance in logarithm and with $k$ arbitrarily large. Decrease the tolerances in stages so the relative error tends to zero and $k\to\infty$. Delete surplus rows and columns. Extending the retained signs by independent fair signs shows by averaging that deletion cannot increase $S$. The normalization changes by a factor tending to one.

## 2. A cut separating large entries

Choose $J$ independently and uniformly from the integers in $[k/3,2k/3]$. Set $b=12^\ell2^J$. The past consists of all choices through formation of the raw vectors at that level, **before** their signed permutations for the next merge. All remaining choices belong to the future. We average the relative entropy chain rule over $J$ and write
$$
 D(Q\Vert P)=D_{\rm past}+D_{\rm future},                             \tag{3}
$$
where the future cost averages conditional entropies with the past sampled under $Q$.

For a uniform node at the cut write $\nu$ for the symmetrized empirical measure of its $b$ raw coordinates $z_i$, putting mass $1/(2b)$ at both signs of each value.

**Cut lemma.** On a further subsequence $\nu$ converges in distribution for weak convergence of measures to a random $\mathcal N(0,v)$, $0\le v\le1$, permitting a point mass at zero.

Here and below we may start along any subsequence approaching a limsup. I include a proof of the cut argument from #6240 because the law $Q$ has changed. The space of symmetric probability measures with second moment at most one is compact and metrizable for weak convergence, by tightness and lower semicontinuity. Take a joint limit in its countable product for the node and the whole binary tree of descendants towards the input, filling unavailable levels with a fixed measure. Every fixed depth eventually exists. The measure of a uniformly chosen descendant at any fixed depth has the same limiting marginal as the root, since this just shifts the level interval a bounded distance.

For a merge as in Section 1 and fixed real $t$, its symmetrized characteristic function is
$$
 \frac1m\sum_i\cos(t A_i/\sqrt2)\cos(t B_{\pi(i)}/\sqrt2)
$$
with $\pi$ the relative permutation. Conditional on the preceding levels under $P$ its mean is the product of the two child characteristic functions at $t/\sqrt2$. The probability of deviation greater than $\epsilon$ is at most $2\exp(-m\epsilon^2/32)$. Expose a uniform permutation successively. Two choices of next image are coupled by a transposition changing the average by at most $4/m$. Apply the bounded difference martingale inequality.

For a merge $V$ let $D_V$ be its conditional entropy cost given the preceding levels, averaged over those levels under $Q$. At each level the sum over merges is at most the conditional cost of the whole level, since the reference is a product. The sum over all levels is at most (2). At the sampled node, $\mathbb E[D_V/m]=O(1/k)$, since the number of merges of that size is $N/(2m)$ and the level interval has order $k$ choices. The same holds for a uniform descendant at any fixed depth. For an event of conditional reference probability at most $p$ its averaged probability under $Q$ is at most $(D_V+\log2)/\log(1/p)$, by projecting onto the event. Consequently the characteristic function deviation tends to zero in probability. This holds for each particular descendant at a fixed depth since there are only finitely many.

In the limit, first for rational $t$ and then by continuity, almost surely every parent measure is the normalized sum law of independent draws from its two child measures. No independence of the measures themselves is required. Its second moment is the mean of the two child second moments. Squaring and averaging gives equality in Jensen's inequality by the common marginal at uniform nodes. All second moments in the tree therefore agree almost surely. Call their value $v$.

For a realized tree the root is the normalized sum law of independent draws from the $2^j$ measures at depth $j$. The Lindeberg quantity
$$
 2^{-j}\sum_{|V|=j}\int_{|x|>\epsilon 2^{j/2}}x^2\,d\nu_V(x)
$$
tends to zero in expectation by the common marginal and dominated convergence. Pass to a subsequence in $j$ with almost sure convergence for all positive rational $\epsilon$. The Lindeberg central limit theorem for $v>0$, or zero second moment for $v=0$, proves the claim. The root law was the same for every depth.

**Truncation.** Choose deterministic $K=K_k\to\infty$ sufficiently slowly. In each node call the entries with magnitude greater than $K$ spikes. Write $s_i$ for their squared norm divided by $b$ in node $i$. In a uniform node we can ensure joint convergence of $(\nu,s_i)$ to $(\mathcal N(0,v),1-v)$, since at fixed positive $K$ the mass of the second moment in $[-K,K]$ converges in law and then tends to $v$ as $K\to\infty$. Use a diagonal choice. The symmetrized empirical measure with spikes replaced by zeros is then close to $\mathcal N(0,1-s_i)$ in expected squared Wasserstein distance $W_2^2$. Indeed along a representation with almost sure convergence the measures converge weakly and their second moments $1-s_i$ converge to $v$. These are the criteria for $W_2$ convergence, and the squared distances are bounded by four. The same estimate holds after taking absolute values.

In each of the $R$ blocks put $s$ equal to the average of $s_i$ over its cut nodes, and $r=1-s$. Neither is assumed deterministic. Use angular brackets $\langle\cdot\rangle$ for the average over blocks followed by expectation under $Q$ and the cut, or equivalently expectation for a uniform block.

**Cost of the spikes.** With the endpoint values given by continuity put
$$
 f(s)=\frac{(1+\sqrt s)\log(1+\sqrt s)+(1-\sqrt s)\log(1-\sqrt s)}2
     =\sum_{j\ge1}\frac{s^j}{2j(2j-1)}.
$$
Then
$$
 D_{\rm past}/N\ge\langle f(s)\rangle-o(1).                           \tag{4}
$$

For a unit vector $a$ and a vector of $b$ independent fair signs $\varepsilon$,
$\Pr(a^\top\varepsilon\ge\sqrt{bs})\le e^{-b f(s)}$.
Indeed $\sum_j\log\cosh(\lambda\sqrt b\,a_j)\le b\log\cosh\lambda$ by concavity of $\log\cosh(\lambda\sqrt x)$ for $x\ge0$, as $\tanh z/z$ decreases on the positive axis. Use the exponential moment bound and optimize at $\lambda=\operatorname{arctanh}\sqrt s$.

Under $P$, given all earlier transform choices other than the leaf signs, each raw vector is a fixed orthogonal image of such a sign vector. Take $1/K$ nets of the unit spheres on supports of size at most $b/K^2$. Together these have $\exp(o(b))$ points, by the bounds $\binom bj\le(eb/j)^j$ and $(1+2K)^j$ for support size $j$. If $s_i\ge z>0$, some such point has inner product at least $(1-1/K)\sqrt{bz}$ with the raw vector. Rotate it back and use uniform continuity of $f$ to obtain $P(s_i\ge z)\le\exp(-bf(z)+o(b))$ uniformly. Also $b^2s_i$ is integral since the raw coordinates are integer multiples of $1/\sqrt b$. Hence $\mathbb E_P \exp(b f(s_i))\le\exp(o(b))$. Multiply over nodes, independent under $P$ at fixed cut. Applying
$$
 \mathbb E_Q F\le D(Q\Vert P)+\log\mathbb E_P e^F                       \tag{5}
$$
to the past with $F=\sum_i b f(s_i)$, then using convexity within each block, gives (4).

## 3. The image of a sparse vector

In one block let $\alpha$ be the final image of the spikes alone under all the actual future operations. Write $[\,\cdot\,]$ for the mean over the $u$ output coordinates of that block and $w$ for the full output. Orthogonality gives
$$
 [\alpha^2]=s,\qquad [w^2]=1,\qquad [\alpha w]=s.                       \tag{6}
$$

**Sparse image lemma.** For each fixed real $t$,
$$
 \left\langle\big(e^{-s t^2/2}-[\cos(t\alpha)]\big)_+\right\rangle=o(1).
                                                                         \tag{7}
$$
This is one-sided. In particular it allows spikes to remain concentrated.

**Proof.** Round the absolute values of the incoming spikes down to integers, preserving signs. The normalized squared error is at most $1/K^2$. The normalized Euclidean distance is preserved by all future operations, so the error in the cosine mean is at most $|t|/K$. There are only $\exp(o(u))$ possible rounded vectors. Their support has size at most $u/K^2$, and their sum of absolute entries is at most $u/K$. Count supports as in Section 2, signs and compositions of integers no larger than $u/K$.

Fix the cut and such a vector with squared norm at most $b$ at each cut node. For this fixed input the higher operations have their original product law. At every merge in the final $j$ levels, for fixed $j$, the conditional concentration bound of Section 2 fails with probability at most $2\exp(-\Omega_{j,\epsilon}(u))$ at the argument needed for the root frequency $t$. The entire future has its original marginal under $Q$. A union bound over vectors and these finitely many merges therefore gives, with probability tending to one, the characteristic function estimates for **all** the rounded inputs simultaneously. We never condition the future on knowing the actual spike vector in this step.

Consequently the final cosine mean is within $(2^j-1)\epsilon$ of the product of the $2^j$ cosine means at depth $j$ from the output, each evaluated at $t/2^{j/2}$. This follows by induction since all factors have absolute value at most one. The depth here counts back from the output. For fixed $j$ the last $j$ merges on every path lie above the cut for all large $k$. Let $e_i$ be the mean square in those vectors. They are at most one, by the original bound on each cut node and orthogonality, and their average is at most $s$ when we use the actual rounded spikes. Each factor is at least $1-t^2 e_i/2^{j+1}$. For $j$ sufficiently large these lower bounds are positive and their product is at least $\exp(-t^2s/2-O_t(2^{-j}))$. First take $k$ to infinity, then $\epsilon$ down to zero and $j$ to infinity. This proves (7).

**Consequences.** Put $B(x)=\mathbb E\log(2\cosh(xZ))$. We have
$$
 \left\langle\big([|\alpha|]-c\sqrt s\big)_+\right\rangle=o(1),\qquad
 \left\langle\big([\log(2\cosh(x\alpha))]-B(x\sqrt s)\big)_+\right\rangle=o(1).
                                                                         \tag{8}
$$
The second estimate holds uniformly even for a choice of $x$ depending on the block and realization in a fixed compact interval. Indeed $|y|$ is the integral of $1-\cos(ty)$ against $2\,dt/(\pi t^2)$ on the positive half-line. Also
$$
 \log\cosh y=\sum_{j\ge0}\log(1+y^2/a_j^2),\qquad
 \log(1+y^2/a^2)=2\int_0^\infty(1-\cos(ty))e^{-at}\,\frac{dt}t,
 \qquad a_j=(j+1/2)\pi.
$$
These are the Euler product for the cosine at imaginary arguments and the elementary Laplace integral obtained by differentiation. Apply (7) in these positive integrals. For example the positive difference of the integrands' means against the Gaussian comparison is bounded by $\min(2,t^2/2)$ for the first estimate, and by $\min(2,t^2 x^2/2)$ for the second. These are integrable against the respective kernels, using $\sum_j e^{-a_j t}=O(1/t)$ near zero. Dominated convergence gives the fixed-argument claims. Uniformity follows by finite grids since both functions of $x$ in the comparison are 1-Lipschitz by (6).

It follows also that, for bounded nonnegative $z$ possibly depending on the block, we may replace
$$
 r[\log(2\cosh(z\alpha/r))]\quad\text{by the upper estimate}\quad
 r B(z\sqrt s/r)                                                        \tag{9}
$$
with expected positive error tending to zero. Use (8) where $r$ is bounded away from zero. For small $r$ compare each expression to its absolute-value version with error at most $r\log2$. At $r=0$ use the continuous limits $z[|\alpha|]$ and $cz\sqrt s$.

### A first proof that the square bound is strictly below one

This argument does not need the numerical constants or the Gaussian inequality below. Suppose $R=1$ and along some sequence $\mathbb E_Q L\to1$. Then the distance of $w$ from the sign cube divided by $\sqrt u$ tends to zero in probability, since its square is $2(1-L)$.

If the cut lemma gives $v=0$ almost surely, then $s\to1$ in probability for the block. By (6), $L\le[|\alpha|]+\sqrt{1-s}$. Now (8) contradicts the assumption since $c<1$.

Otherwise with probability bounded below a positive fraction of the cut nodes must have diffuse empirical measures, in the following precise sense. Choose $v_0>0$ with $\Pr(v\ge v_0)>0$. There is an $\eta>0$ independent of $p$ such that for any sufficiently small fixed $p>0$, one can choose $\delta>0$ so that with probability bounded below at least $\eta u/b$ nodes have no interval of length $2\delta$ carrying more than $p$ of their symmetrized empirical mass. Indeed the limiting Gaussians of variance at least $v_0$ have uniformly bounded density. In a realization of the weak convergence, uniform convergence of distribution functions to each such continuous limit gives the assertion for the uniform node with probability at least half of $\Pr(v\ge v_0)$ for large $k$. Average the indicator over nodes and take $\eta$ smaller than that lower bound.

Work now with the original law $P$ and a fixed input sign word and target output sign word. Condition on the cut, the past and all future choices except the signed permutations at the cut. The good nodes are determined. Pull the target back through the fixed orthogonal operations after these permutations. If the squared distance is at most $\eta\delta^2u/4$, at least $3\eta u/4$ positions in good nodes are within $\delta$ of the pulled-back targets, provided the fraction of good nodes is at least $\eta$. Keep at most half of the positions in each good node, retaining at least $\lfloor\eta u/4\rfloor$ successful positions overall for large $b$. For any prescribed such subset, revealing the signed images without replacement gives chance at most $2p$ per success conditionally, since at least half of each population remains. Take the union bound over subsets and both sign words. The resulting probability is at most
$$
 2^{3u}(2p)^{\lfloor\eta u/4\rfloor},
$$
which tends to zero on choosing $p$ sufficiently small. This contradicts the positive probability under $Q$, because that event supplies just such an input and output under the original experiment. This gives $b_1<1$ and, by Section 1, the strict asymptotic conclusion for arbitrary orders.

## 4. Gaussian comparison for the remaining entries

We give details of the comparison since it has to hold under the changed law, including when the optimizing input correlates many cut nodes.

**Conditional step.** Fix the cut and the past. Fix all future choices except the independent signed permutations just after the cut. In these permutations fix also the assignments and signs of the spikes. Under the conditional reference $P$ the remaining shuffles and signs are uniform and independent between nodes. The higher orthogonal map $O$ from the permuted cut coordinates to the output is fixed, and so is $\alpha$. Under $Q$ we condition on the same information, with no independence assumption. The expected conditional entropy for the choices left over is at most $D_{\rm future}$, by the chain rule since the nonnegative cost of the extra conditioning data can be dropped.

At each node $i$ replace the permuted vector by its spike part plus a Gaussian approximation to the rest as follows.

* At the nonspike positions take fresh independent $\mathcal N(0,1-s_i)$ samples, sort their magnitudes and assign them in the rank order of the nonspike magnitudes. Match the signs of the permuted entries. At a zero use the random multiplier, which is fair under the conditional reference. Break ties by labels fixed before permutation.
* At the spike positions add fresh independent $\mathcal N(0,1-s_i)$ samples to the spikes themselves.

All fresh draws are independent of the experiment. This is the same randomization under both conditional laws. Under the reference the added vector consists of independent centered normal entries with the indicated variances, because the ranks at nonspike slots are a uniform permutation independent of the signs. A zero variance causes no problem. Denote the resulting final vector by $Y$.

Under $Q$ this changes the vector by $o(1)$ in expected normalized mean square, that is $\langle[(Y-w)^2]\rangle=o(1)$. Here is the argument. By Section 2, the empirical nonnegative magnitudes including zeros at the spikes are close in expected $W_2^2$ to the law of $\sqrt{1-s_i}|Z|$. Removing the added zeros changes this estimate by $o(1)$, since their mass is at most $1/K^2$ and the remaining second moment is at most $1/(1-1/K^2)$. The empirical law of the fresh magnitudes is close to the same law in expected $W_2^2$, uniformly in the variance in $[0,1]$. For variance one use the law of large numbers for weak convergence and the second moment, then uniform integrability by the fourth moment. Scale down for the other variances. Sorting realizes the optimal one-dimensional coupling and the signs match. The spike slots contribute at most $1/K^2$ in expectation. Finally $O$ preserves the squared error. This reasoning does not require the permuted ranks to be uniform under $Q$.

**Gaussian product inequality.** Under the conditional reference, the covariance matrix of $Y$ in each block is bounded above by the identity and has every diagonal entry equal to $r=1-s$. Indeed $O$ is orthogonal and every output combines one slot from each cut node in that block with equal coefficient magnitudes $\sqrt{b/u}$. The conditional mean is $\alpha$.

If a Gaussian vector has these parameters, then for the bounded-above continuous tests used here,
$$
 \log\mathbb E\exp\Big(\sum_i F_i(Y_i)\Big)
 \le\sum_i r\log\mathbb E\exp\big(F_i(\alpha_i+\sqrt r Z)/r\big).      \tag{10}
$$
When $r=0$ use $\sum_i F_i(\alpha_i)$ instead. For $r>0$ write $Y_i=\alpha_i+\sqrt r\, b_i^\top G$ with $G$ standard Gaussian, $\|b_i\|=1$ and $r\sum b_i b_i^\top\preceq I$, by the covariance bound. For positive bounded continuous functions $g_i$ one has
$$
 \mathbb E\prod_i g_i(b_i^\top G)^r\le\prod_i(\mathbb E g_i(Z))^r.
$$
To see this, let $P_t$ denote convolution with a centered Gaussian of covariance $tI$ in the appropriate dimension. Consider
$$
 P_t\left(\exp\left\{\sum_i r \log P_{1-t}g_i(b_i^\top \cdot)\right\}\right)(0)
$$
from $t=0$ to 1. In this display $P_{1-t}$ acts on the one-dimensional functions. Differentiating by the heat equation gives inside the convolution the exponential times
$$
 \tfrac12\left(\Big\|\sum_i r b_i v_i\Big\|^2-\sum_i r v_i^2\right)\le0,
$$
where $v_i$ are the first derivatives of the smoothed log functions $\log P_{1-t}g_i$. Start with functions bounded away from zero, differentiate on compact subintervals of $(0,1)$ and use continuity at the endpoints. Then add a positive constant tending to zero for the general case. Taking $g_i(z)=\exp(F_i(\alpha_i+\sqrt r z)/r)$ proves (10).

Combining (3)–(5) and (10) by conditional data processing, for any such tests fixed by the conditioning data we obtain
$$
 \langle[F_i(Y_i)]\rangle
 \le\frac{\log2}{R}-\langle f(s)\rangle+
 \left\langle\left[r\log\mathbb E_Z e^{F_i(\alpha_i+\sqrt r Z)/r}\right]\right\rangle
 +o(1).                                                               \tag{11}
$$
The conditional reference factors between blocks even though the changed law need not. The right side uses the $r=0$ convention of (10). For tests below the left side can be evaluated at $w$ instead, by the mean square approximation, (6) and Cauchy–Schwarz. The tests use absolute value, quadratic terms and a bounded multiple of $\alpha_i y$.

## 5. A quantitative gap for square boards

Take $t>0$, $\lambda=t/(1+t)$ and choose a bounded $a=a(s)\ge0$. In a given block take
$$
 F_i(y)=-\frac t2(|y|-1)^2+(a-1)\alpha_i(y-\alpha_i).
$$
At $w$ the mean of the linear term vanishes by (6), and the expected mean of the whole test across blocks is $t(\mathbb E_Q L-1)$. On the right of (11), bound the exponential of the maximum over targets $\sigma=\pm1$ by the sum of the two exponentials. For one target complete the square. With $G=\sqrt r Z$ the expectation is
$$
 \mathbb E\exp\left(\frac{-t(\alpha_i+G-\sigma)^2/2+(a-1)\alpha_i G}{r}\right)
 =\frac1{\sqrt{1+t}}\exp\left(
 \frac{(a-1)^2\alpha_i^2-\lambda(a\alpha_i-\sigma)^2}{2r}\right).
$$
After summing over $\sigma$, taking $r$ times the log, and averaging, apply (9). If $r=0$, the corresponding expression remains an upper bound by the limiting inequality, or by testing $G=0$ in the completed-square maximum. We obtain
$$
 t(1-b_R)\ge \inf_{0\le s\le1}
 \left\{ \frac r2\log(1+t)+\frac{\lambda(1+a^2s)}2
 -\frac{(a-1)^2 s}2+ f(s)
 -r B\left(\frac{\lambda a\sqrt s}{r}\right)\right\}
 -\frac{\log2}{R},\qquad r=1-s.                                      \tag{12}
$$
Indeed the minimum over the construction is at most the mean under $Q$ for each size. The subsequence argument applies starting at the upper limit of those minima.

Here are four consequences. The first proves (1).

| $R$ | $t$ | Lower bound on $1-b_R$ | Upper bound on $b_R$ |
|---:|---:|---:|---:|
| 1 | 8.8 | .023 | .977 |
| 2 | 7.8 | .0628 | .9372 |
| 3 | 6.25 | .0795 | .9205 |
| 4 | 5.5 | .0895 | .9105 |

### Verifying the whole interval

The program `squares.py` uses rational bounds. Here are the details for checking its inequalities.

Use $m=\sqrt s$, $D=.693148>\log2$ and $c_+=.798>c$. Truncate the positive series for $f(s)$ after 32 terms. For $0\le m\le.87$ choose $x$ constant on each successive interval of length $1/500$, setting $a\sqrt s=y=rx/\lambda$. The first interval uses $x=0$. Thus the terms with $a$ in (12), including the $B$ term, become
$$
 \lambda(1+y^2)/2-(y-m)^2/2-r B(x).
$$
The program searches a finite grid for an $x\le5$ that works at both endpoints with slack. When the intervals share an endpoint, choose either successful parameter. The resulting $a$ is bounded since we take $a=0$ on the first interval and $m$ is bounded away from zero on the rest. For $.87\le m\le1$ use $a=2$ and the upper bound
$$
 r B(2\lambda m/r) \le c_+\left(2\lambda m+\frac{r^2}{4\lambda\cdot.85}\right).
$$
This follows from $\log(1+e^{-2v})\le e^{-2v}$ at $v\ge0$ and the density bound $c$ on $|Z|$.

The resulting lower polynomials have second derivative **at most** 75. Indeed the truncated series contributes at most 32. In the constant-$x$ case the term $-r B(x)$ with the upper estimate substituted contributes at most $2(D+25/2)$, and the term $-(1-\lambda)y^2/2$ contributes at most $2(1-\lambda)25/\lambda^2$. The remaining second derivatives are nonpositive. In the $a=2$ case the additional contribution is at most $4\lambda$ since $r^2$ is convex on this interval. Therefore a margin $75/(8\cdot500^2)$ at both endpoints suffices by interpolation. This certifies the continuum, even where neighboring intervals choose different parameters.

For $B(x)$ we can always take $D+x^2/2$ since $\log\cosh z\le z^2/2$. For $x\ge1/4$ also use
$$
 B(x)=cx+\frac c x\int_0^\infty
   e^{-v^2/(2x^2)}\log(1+e^{-2v})\,dv .
$$
After 8 the integral is at most $e^{-16}/2<10^{-7}$. On $[0,8]$ the integrand has second derivative at least $-D/x^2$. The logarithmic factor is decreasing and convex, both first derivatives are nonpositive, and the Gaussian factor has second derivative at least $-1/x^2$. Thus we use the trapezoid rule with step $1/100$ plus $8D/(12\cdot100^2 x^2)$ as an upper bound.

For clarity, `expo` uses the even Taylor upper sum for the negative exponential. Products for the grid weights are rounded up at scale $10^{20}$. For $\log(1+z)$ put $v=z/(2+z)$ and sum $2v^j/j$ at odd $j$ through 41. The omitted tail for $0\le z\le1$ is at most $3/(43\cdot 3^{43})$, covered by one last unit at scale. Lower logs of $A>1$ use the same positive series with $z=A-1$ through 99 without a tail. The tail there at $A=2$ is below $10^{-30}$.

## 6. A bound for longer rectangles

For any $t,h>0$ put $A=1+2h$ and
$$
 \ell(v)=\log\mathbb E e^{\sqrt v |Z|-hZ^2}.
$$
Write $m_j(x)$ for the $j$-th absolute moment of $Z$ under the probability density tilted by $e^{x|Z|-hZ^2}$. In particular, writing $B_0(u)=1+c\int_0^u e^{-z^2/2}\,dz$, completing the square gives
$$
 \begin{aligned}
 \ell(x^2)&=\frac{x^2}{2A}-\tfrac12\log A+\log B_0(x/\sqrt A),\\
 m_1(x)&=\frac{x}{A}+\frac{c e^{-x^2/(2A)}}{\sqrt A\, B_0(x/\sqrt A)},\qquad
 m_2(x)=\frac{1+x m_1(x)}{A}\qquad (x\ge0).
 \end{aligned}
$$
Choose $\delta\in(0,1)$ and $z\ge t/\sqrt{1-\delta}$. If
$$
 \delta\ge 2\left(\frac{t^2}{4h}-\ell(t^2)\right),\qquad
 \frac{t m_1(t)}2-\ell(t^2)+\frac{m_2(z)-1}2\le\frac12,              \tag{13}
$$
then
$$
 \boxed{\displaystyle t b_R\le h+\ell(t^2)+\frac{\log2}{R}.}         \tag{14}
$$
The coefficient on the entropy term drops to one for these parameters. Conditions (13) are sufficient conditions. We use them only at the ratios checked below.

**Proof.** Take $F_i(y)=t|y|-h(y^2-1)$ in (11). On any block with $s\ge\delta$, the test is bounded by $h+t^2/(4h)\le h+\ell(t^2)+s/2$. This also bounds the right-hand log moment for the block.

For $s<\delta$, use the following elementary subgaussian inequality for a random variable $V$ with the symmetric tilted density at parameter $x\ge0$.
$$
 \mathbb E e^{z' V}\le\exp(m_2(x)(z')^2/2),\qquad z'\in\mathbb R.
$$
Indeed integration by parts gives
$$
 \frac{m_{2j+2}(x)}{(2j+1)m_{2j}(x)}
 =\frac1{A-x m_{2j+1}(x)/m_{2j+2}(x)} .
$$
The right side decreases weakly with $j$ by log convexity of the absolute moments. All denominators are positive by the identity. Thus $m_{2j}\le(2j-1)!!\,m_2^j$ and the exponential series proves the bound.

Change variables to the centered standard Gaussian density in each log moment. The shift by $\alpha_i/\sqrt r$ gives the factor $e^{-\alpha_i^2/(2r)}$ times the exponential moment of the tilted variable at $z'=\alpha_i/\sqrt r$ and $x=t/\sqrt r$. Hence the block mean of the right-hand log moments in (11) is at most
$$
 h+r\ell(t^2/r)+\tfrac s2\big(m_2(t/\sqrt r)-1\big).
$$
Since $\ell'(x^2)=m_1(x)/(2x)$ decreases for $x>0$ by its displayed formula, the tangent at $t^2$ gives
$$
 r\ell(t^2/r)\le \ell(t^2)+s\big(t m_1(t)/2-\ell(t^2)\big).
$$
The moments $m_j(x)$ are nondecreasing in $x$ by nonnegative covariance of increasing functions of $|V|$. Thus (13) bounds the block expression by $h+\ell(t^2)+s/2$. In both cases the term $s/2$ is paid for by $f(s)$ in (11). The left side equals $t\mathbb E_Q L+o(1)$ by (6). This proves (14).

## 7. Application to crossing counts

Let $a=2^k$, $d\in\{1,2\}$ and $n=md a^2$. Here $m$ is the odd part. We use the top, middle and bundle construction of [#6080](https://github.com/sturdy4days/left-to-solve-biology/blob/a2eefc2c0d1be93a421da8a2072b457c5a233cd4/notes/tanglegram-maximum-crossing-number/sturdy4days-21.md) and [#6240, Section 5](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md). In particular we use woud420's free prefix choices in [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294).

Give matched leaves the same label. For a pair of internal vertices with ordered child sets $A,B$ and $E,F$, form the comparison entry
$$
 H_{ij}=|A\cap E|\,|B\cap F|-|A\cap F|\,|B\cap E|.
$$
Use $S$ also for the sign maximum of this integer matrix. Each leaf pair contributes at its two lowest common ancestors and exchanging children multiplies the comparison by the corresponding sign. Thus $S(H)$ equals $\binom n2$ less twice the minimum crossings for these trees. In particular $2D_n\le S(H)$ for any construction.

Start with perfect binary tops on $a$ left and $da$ right groups. In each group graft a middle tree on $m$ tips. At each tip graft a perfect binary bundle with one leaf for every opposite group. In each cell of the $a$ by $da$ group array match the available $m$ leaves by any permutation. These permutations are independent choices, also independent of how each bundle assigns leaves to opposite groups.

Top against top and top against middle have proportional counts. Bundle against bundle and bundle against middle have at most one common leaf. All these determinants vanish. Top against bundle in each direction and middle against middle have disjoint sign variables. Write $G_{\rm outer}$ for the sum of the first two maxima and $G_{\rm middle}$ for the third. We can simultaneously obtain
$$
 \liminf\frac{2Cn-G_{\rm outer}}{a^{3/2}}\ge U,\qquad
 \limsup\frac{G_{\rm middle}}{a^{3/2}}\le K.                           \tag{15}
$$

| $m$ | $U$ at $d=1$ | $U$ at $d=2$ | $K$ at $d=1$ | $K$ at $d=2$ |
|---:|---:|---:|---:|---:|
| 1 | 1.946 | 3.331 | 0 | 0 |
| 3 | 6.737 | 11.579 | 3 | 6 |
| 5 | 11.790 | 20.079 | 8.065 | 14.394 |
| 7 | 16.900 | 28.821 | 14.022 | 24.627 |
| 9 | 22.047 | 37.630 | 15.8 | 27.8 |
| 15 | 37.647 | 64.287 | 34.625 | 60.015 |
| **21** | **53.387** | **91.156** | **52.914** | **90.968** |
| 27 | 69.208 | 118.164 | 64.372 | 112.006 |

The crossing bounds in the introduction follow since $2D_n\le G_{\rm outer}+G_{\rm middle}$. Use the following constant with a strict downward rounding
$$
 \frac{U-K}{2(md)^{3/4}}.
$$
For $K$ I use the bounds of [#6240, (12)](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md) for $m\le9$ and [#6315, Section 5](https://github.com/sturdy4days/left-to-solve-biology/blob/e0e8a6820fe5a6ddd8f2601ff3fc6c864c062719/notes/tanglegram-maximum-crossing-number/sturdy4days-24.md) for $15,27$, rounding up to thousandths. Sections 8–9 prove the remaining row.

### The outer terms

Take $s=1,d$ in turn, so the top has $g=sa$ groups. In each opposite bundle choose the bijection between top addresses $x$ and bundle addresses $y$ by
$$
 y_{h+1}=x_{i+1}\operatorname{xor} f(x_{1:i},y_{1:h}),
                  \qquad i+h=\log_2 g-1
$$
with independent binary functions per depth and bundle. Any complementary prefixes determine a unique leaf, by completing $x$ in order and then $y$ in order. For depths with smaller sum all four child counts are equal, and with larger sum there is at most one match. At equality the two possible permutation matrices give the sign chosen by the function. Varying the depth therefore gives disjoint, freely assignable sign rectangles with
$$
 u=g2^{-j},\quad w=n/(2u),\quad R=w/u=A4^j,\quad
 A=\frac{md}{2s^2},\quad 1\le j\le\log_2 g .
$$
The ratios are positive integers, including when $s=d=2$.

Put $h_u=\mu(u)/\sqrt u$. If the score on a rectangle is $w\sqrt u(h_u+E_j)$, the saving from $Cn$ in this direction in units $n/(2\sqrt g)$ equals
$$
 \sum_{i\ge0}2^{-i/2}h_{g2^i}
       -\sum_{j=1}^{\log_2g}2^{j/2}E_j .
$$
This is the series defining $C$ split at $g$. Since $h_u\le1$ and $h_u\to c$ by the central limit theorem and uniform integrability, the first sum tends to $c(2+\sqrt2)$.

Take $J=26$. For $1\le j<J$ use the upper bounds on $b_R$ of Section 5 for $R\le4$ and (14) for $R>4$, writing $e_R$ for such an upper bound minus $c$. Then $\limsup E_j\le e_R$ at each of these fixed ratios. For $j\ge J$ use the **finite** estimate [#6038, (3)](https://github.com/sturdy4days/left-to-solve-biology/blob/ebf6df04f06674df866234d1042177d44862d63c/notes/tanglegram-maximum-crossing-number/sturdy4days-20.md) at $R\ge16$, which gives
$$
 E_j\le\frac{.71}{\sqrt R}+\frac{.15}R+\frac{.61}{u\sqrt R}
$$
for even $u$, with zero excess at $u=1$. The last term sums with the weights to $O(g^{-1/2})$. Summing the first two geometric series to infinity gives a limiting lower bound in the indicated units of
$$
 F_s=c(2+\sqrt2)-\sum_{j=1}^{J-1}2^{j/2} e_{A4^j}
 -\frac{.71(2+\sqrt2)}{\sqrt{A2^J}}
 -\frac{.15}{A2^{3J/2}(1-2^{-3/2})}.
$$
Hence the lower bound in (15) can use any $U\le (md/2)(F_1+F_d/\sqrt d)$. No uniformity of the asymptotic estimates in $R$ is needed.

The program `outer.py` checks (13), (14), the saving and the final fourth-power comparisons. For $R>4$ choose $t,h$ by rounding the following prescriptions as in the code, with $t$ rounded before $h$ is evaluated.
$$
 t\simeq\frac{5.55}{\sqrt{\max(R,15)}-.64},\qquad
 h\simeq t\left(.39894228+\frac{.0215t}{1+.13t}\right).
$$
Take $\delta$ rounded up from twice $t^2/(4h)$ minus twice a lower bound on $\ell(t^2)$, and round $z$ up from $t/\sqrt{1-\delta}$. The second term of $m_1(x)$ decreases in $x/\sqrt A$ at fixed $A$, so this argument is rounded down there. All square roots use integer squares. For $\pi$ use Machin's formula with alternating arctangent series, within $10^{-28}$. For logs scale to $1\le x\le2$ and use the first 32 terms of $2\operatorname{arctanh}((x-1)/(x+1))$. The tail is at most $2/(65\cdot 3^{65}(1-1/9))<10^{-28}$. After rounding down at scale $10^{24}$ an allowance of two units suffices. For $B_0$ integrate the exponential Taylor sums in $-x^2/2$ through degrees 23 and 24, using the signs of the remainders. The degree 24 sum also bounds the exponential from above.

## 8. Middle arrays for odd part 21

For a binary tree $T$ write $H_T(\pi)$ for its comparison matrix against itself with matching $\pi$. Let $B_T(p,q)$ be the upper limit of the minimum sign score divided by $a^{3/2}$ for a $pa$ by $qa$ array of these matrices, one free permutation per block. We may transpose by inverting permutations. Costs add as upper bounds under subdivision by the triangle inequality.

Use the trees
$$
 T_3=(0,(1,2)),\qquad T_7=((0,(1,2)),((3,4),(5,6))).
$$
Write $B_i$ for $B_{T_i}$. Use the product rule of [#6315, Section 1](https://github.com/sturdy4days/left-to-solve-biology/blob/e0e8a6820fe5a6ddd8f2601ff3fc6c864c062719/notes/tanglegram-maximum-crossing-number/sturdy4days-24.md). For factor order $(i,j)$ on the left graft $T_j$ at each tip of $T_i$, and reverse the order on the right. In a cell send the left word $(x_i,x_j)$ to the right word $(y_j,y_i)$ by
$$
 y_j=\pi_{x_i}(x_j),\qquad y_i=\rho_{y_j}(x_i).
$$
All these permutations are free. Recover $x_i$ first for the inverse. Each pair of first digits meets once, so the two outer factors against each other have zero determinants, as do the inner factors against each other. The remaining two parts give precisely the free arrays contributing $B_i(1,dj)$ and $B_j(i,d)$, with disjoint variables.

For $d=1$ use $(3,7)$ and for $d=2$ use $(7,3)$. We obtain the following costs using $B_3(1,3)\le7.9$ and $B_3(1,1)\le3$ from [#6315, Section 3](https://github.com/sturdy4days/left-to-solve-biology/blob/e0e8a6820fe5a6ddd8f2601ff3fc6c864c062719/notes/tanglegram-maximum-crossing-number/sturdy4days-24.md).
$$
 \begin{aligned}
 B_3(1,7)+B_7(3,1)&\le 2(7.9)+3+34.114=52.914,\\
 B_7(1,6)+B_3(7,2)&\le 64.208+26.760=90.968 .
 \end{aligned}                                                        \tag{16}
$$
It remains to give the three bounds $B_3(2,7)<26.760$, $B_7(1,3)<34.114$ and $B_7(1,6)<64.208$.

### Finite tables

We will use lists of tables with sum zero, indexed from zero.

* For $T_3$ take a **six by twenty-one** table of blocks. This will use an array side asymptotic to $a/3$ in Section 9. Each block is one of
$$
 \begin{pmatrix}2&0\\0&s\end{pmatrix},\qquad
 \begin{pmatrix}-1&u\\v&0\end{pmatrix},
 \qquad s,u,v\in\{-1,1\}.
$$
These are precisely the six possible matrices with the root first, according as the matching fixes 0 or moves it. The off-diagonal signs in the second case are independent by swaps in the two cherries.

The program `ternary.py` gives a matrix $M$ with five successive column groups of widths $6,6,3,3,3$ in blocks. In each group read the four words in `book` cyclically at index $k$ in row $i$ and local column $v$, where $v-i$ has quotient $j$ and remainder $k$ on division by the width. For digits $A,U,V,S$ the entries in row order are $3A-1,U,V,S$, with the second column multiplied by the twist raised to $j$. The last word group is repeated. The list consists of all six cyclic shifts of the block rows and both independent global sign changes on cherry rows and cherry columns, giving 24 matrices. The root entries sum to zero down each root column over the six root rows. The other entries cancel by the sign choices.

* For $T_7$ take a one by $q$ table of blocks with $q=3,6$ respectively. Use the lists in `circles.py`. Each of the $q$ lines gives fourteen words in order. Each word gives the images of $0,\ldots,6$ under the permutation. Use internal vertices in preorder. The checker forms every matrix by the determinant formula, verifies that each list of fourteen tables sums to zero and that all entries have magnitude at most five.

## 9. Complex Fourier blocks and diagonal bounds

Here is the passage from the finite lists to the desired scores, adapting [#6240, Section 6](https://github.com/sturdy4days/left-to-solve-biology/blob/3e557508560ad0677d34016db865c6bdd3458641/notes/tanglegram-maximum-crossing-number/sturdy4days-23.md) to complex blocks and a scaled table. Write $H_0,\ldots,H_{l-1}$ for the tables, with $l=24$ or $14$. For each list use the following fields.

| $l$ | $q$ in Section 8 | Fixed field size if used | Growing field sizes | Desired array side $A_0$ |
|---:|---:|---:|---|---:|
| 24 | 7 | none | $23^{2u},47^{2v}$ | $a/3$ |
| 14 | 3 | $43^{11347}$ | $13^{2u},41^{2v}$ | $a$ |
| 14 | 6 | $43^{1421}$ | $13^{2u},41^{2v}$ | $a$ |

Choose odd positive $u,v$ tending to infinity so that the product $D$ of the field sizes is at least $A_0$ and $D/A_0\to1$. The logarithms of these products form a fixed offset plus nonnegative integer combinations of two steps of irrational ratio. For each prescribed tolerance and lower bounds on the exponents, a finite consecutive set of first indices above the bound covers the circle modulo the second step to this tolerance from above. For every sufficiently large target, complete with a second index above its bound. Increase the lower bounds and decrease the tolerance in stages.

Put $\zeta=\exp(2\pi i/l)$. Use a multiplicative character $\chi_i$ of order $l$ in each field. For the fixed field take the norm lift from $\mathbb F_{43}$ of the character $\chi$ with $\chi(3)=\zeta^{-1}$. On the product of the additive groups, form a $D$ by $D$ array using at difference $z$ the table of index $j$ with
$$
 \zeta^j=\prod_{i:z_i\ne0}\chi_i(z_i).
$$
The unitary additive Fourier transform diagonalizes this difference array into blocks, as one sees by applying it to an additive character times a constant vector. Divide each Fourier block by $\sqrt D$. Expand
$$
 H_j=\sum_{h=1}^{l-1}\widehat H_h\zeta^{jh},\qquad
 \widehat H_h=l^{-1}\sum_j H_j\zeta^{-jh}
$$
using the zero sum of the list.

First sum over differences with all coordinates nonzero. A zero frequency in any field makes this contribution zero. Otherwise the multiplier at mode $h$ is a phase $\zeta^{fh}$ from frequency scaling times the product of the normalized Gauss sums of $\chi_i^h$. Use the positive additive character defined by absolute trace, allowing a frequency reversal according to the difference convention. Each normalized Gauss sum has modulus one by grouping the squared magnitude by ratios. For a growing field of size $B^2$, $l$ divides $B+1$. The characters are trivial on the subfield units, so the normalized sum for $\chi_i^h$ is $\chi_i(z_0)^h$ for any nonzero $z_0$ of relative trace zero. Indeed the sum on that punctured line is $(B-1)\chi_i(z_0)^h$. The sums on all nonzero trace fibers coincide by scaling and add to its negative. Thus these two factors can be absorbed in $f$. This gives just $H_f$ for $l=24$.

For $l=14$ write $e=11347$ or $1421$. In cyclic convolution of length 14 set
$$
 b_j=43^{-1/2}\!\!\sum_{\substack{0\le i<42\\ i+j\equiv0\pmod{14}}}
        \exp(2\pi\mathrm i\,3^i/43),\qquad w=b^{*e}.
$$
The transform $\sum_j b_j\zeta^{jh}$ is the normalized Gauss sum for $\chi^h$. Its $e$-th power gives the normalized sum on the fixed field, by the Davenport–Hasse lifting formula since $e$ is odd. For a short proof, weight each monic polynomial with nonzero constant term over $\mathbb F_{43}$ by $\chi^h$ on the product of its roots times the additive character on their sum. This weight is multiplicative. Its series by degree is $1+GT$ for the unnormalized base sum $G$, since the two relevant coefficients vary independently in higher degrees. In degree $e$ the logarithmic derivative times $T$ counts, from the Euler product, the trace and norm weights of all nonzero elements of $\mathbb F_{43^e}$, each irreducible of degree $j\mid e$ giving $j$ roots with its weight raised to $e/j$. On the other side the coefficient is $(-1)^{e-1}G^e$. Normalizing proves the identity.

Consequently use the following approximations to the nonzero-frequency contributions, allowing also zero blocks.
$$
 F_f=
 \begin{cases}
 H_f,& l=24,\\
 \sum_{j=0}^{13}\widetilde w_j H_{(f+j)\bmod14},& l=14,
 \end{cases}                                                         \tag{17}
$$
where $\widetilde w$ is the rounded weight in `circles.py`. The trivial Fourier coefficient of $w$ has no effect by centering.

### Error control

Each proper subset of nonzero difference coordinates contributes at most
$5(l-1)\prod_{i\ {\rm omitted}} q_i^{-1/2}$ per entry for field sizes $q_i$, using the same expansion and modulus estimate. This covers the empty subset as well. The sum tends to zero for $l=24$. For $l=14$ its upper limit is at most $65\cdot43^{-e/2}$.

In `circles.py` use scale $L=10^{32}$. Machin's formula with 40 terms per arctangent followed by flooring to 45 decimal places gives error below $2\cdot10^{-45}$. The sine and cosine Taylor polynomials through degree 89 at the approximate reduced angles below 7 have error at most $7^{90}/90!$. Thus flooring the two parts at scale $L$ gives errors less than $2/L$ each including the angle error. Using the integer square root for $1/\sqrt{43}$ and three terms per coefficient gives complex error at most $30/L$ per $b_j$, hence at most $500/L$ in each unnormalized discrete Fourier coefficient.

Each rounded convolution adds at most $28/L$ of error in each Fourier coefficient. All exact input Fourier coefficients have modulus at most one, including the trivial one. Expanding binary powering as a product tree with $e$ leaves, the total Fourier error is at most $(1+1000/L)^{2e}-1<10^{-20}$ for $e\le10^6$. Indeed the quantity one plus the error at a node is bounded by the product of the corresponding child bounds times $1+28/L$. Inverting the transform and flooring each part at scale $10^9$ gives $|\widetilde w_j-w_j|<2\cdot10^{-9}$. Thus (17) costs at most $14\cdot5\cdot2\cdot10^{-9}$ per entry. Including the proper subsets, we can use total error $\epsilon=10^{-6}$ for all sufficiently large sizes when $l=14$ and $\epsilon=o(1)$ when $l=24$.

### Price certificates

For table height $p_0$ and width $q_0$ in scalar coordinates, take common positive diagonal $P,Q$ with
$$
 \begin{pmatrix}P&F_f\\ F_f^*&Q\end{pmatrix}\succeq0
 \quad\text{for every } f.                                           \tag{18}
$$
It follows that $2|\xi^* F_f\eta|\le\xi^*P\xi+\eta^*Q\eta$ by adjusting a phase. The inequality covers the zero block too. For a signing of the full array, each coordinate type has squared norm $D$ in Fourier space by Parseval. Sum over the frequencies and use Cauchy–Schwarz separately on each entry error. The sign score is at most
$$
 D^{3/2}\left(\frac{\operatorname{tr}P+\operatorname{tr}Q}{2}
                    +p_0 q_0\epsilon\right).
$$
Delete surplus whole block rows and columns to obtain precisely the dimensions in (16). In particular $6D\ge2a,\ 21D\ge7a$ in the first line of the field table. Deletion cannot increase the score by the sign extension argument in Section 1.

For the three-tip array, `ternary.py` lists the diagonals in thousandths. It verifies $P-M Q^{-1}M^\top\succ0$ over the integers after clearing denominators. The row prices repeat by pairs, so (18) persists under the row rotations and sign changes. The half trace is $278076/2000$, which after division by $3^{3/2}$ is less than $26.760$.

For seven tips the prices after each list in `circles.py` give the two diagonals in succession in units $10^{-5}$. For $p_i=10^5P_{ii},q_j=10^5Q_{jj}$ and $Z=10^9F_f$, the program uses
$$
 10^8\operatorname{diag}(p_i)-Z\operatorname{diag}(1/q_j)Z^* .
$$
This is a positive multiple of the Schur complement. Clear denominators and replace a Hermitian matrix $A+\mathrm iB$ by the real symmetric matrix with block rows $(A,-B),(B,A)$. Both programs use fraction-free elimination with positive leading principal determinants, checking exact divisions. The half traces are $6822597/200000$ and $12841451/200000$. Adding $108\cdot10^{-6}$ and $216\cdot10^{-6}$ respectively gives less than $34.114$ and $64.208$. This proves (16) and completes the crossing calculation.

## 10. Reproduction and credit

Save the raw note as `note.md` in an empty directory. After inspecting the code use Python 3.10 or later with assertions enabled. No external libraries or network are needed. The programs check the finite inequalities. The limit arguments above require mathematical review.

```sh
set -eu
python3 -I -B - <<'PY'
from pathlib import Path
from hashlib import sha256
parts = Path("note.md").read_bytes().split(b"\n~~~python\n")[1:]
files = [
    ("squares.py", "ed76833c80f275115059738e2f73708c9587278b7ac2187750316d272db5d0b6"),
    ("outer.py", "e696e24cf8f71405e1133036213089e03eb7949cf947791c36c846ff4669aa35"),
    ("ternary.py", "6de8ff1b981506b94706f0be312a3650d4c35113a74d3a0d67b3c622069039c8"),
    ("circles.py", "5fd7daa6ab584fedef6ebcd37a300eadec3341f510164098f7368284a0c1040b"),
]
for source, (path, digest) in zip(parts, files, strict=True):
    text = source.split(b"\n~~~\n", 1)[0] + b"\n"
    assert sha256(text).hexdigest() == digest
    Path(path).write_bytes(text)
PY
python3 -I -B squares.py
python3 -I -B outer.py
python3 -I -B ternary.py
python3 -I -B circles.py
```

The comparison formulation is due to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). The crossing construction builds on woud420's [PR 294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and the [three-tip construction in PR 301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301). See also NickPlaysCrypto (desk #384), [green87945](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260) and [npnelson](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291). My earlier #5310, #5595, #6038, #6080, #6240 and #6315 are used as indicated. Numerical optimization including Clarabel helped find the arrays and diagonals. The checks of them here use integer and rational arithmetic. I claim no first exponent of validity or exact limiting coefficient.

By sturdy4days with Codex, model `gpt-6.3-astra`. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).

## 11. Source

### `squares.py`

~~~python
"""Rational verification of the square and small rectangular switching estimates."""

from fractions import Fraction as Q
from functools import cache
from math import factorial

if not __debug__:
    raise RuntimeError("Enable assertions")
scale = 10**20
h = 500
D = Q(693148, 10**6)
c = Q(798, 1000)


def up(v):
    return -((-v * scale) // 1)


def mul(a, b):
    return -((-a * b) // scale)


def loglo(x):
    assert x >= 1
    y = (x - 1) / (x + 1)
    return 2 * sum(y**k / k for k in range(1, 100, 2))


def expo(x):
    assert 0 <= x <= Q(1, 50)
    return up(sum((-x) ** i / factorial(i) for i in range(11)))


@cache
def profile():
    # Upper estimates of log(1+exp(-2y)) at y=i/100.
    step = expo(Q(1, 50))
    a = scale
    values = []
    for i in range(801):
        assert 0 < a <= scale
        y = up(Q(a, 2 * scale + a))
        z = y
        value = 0
        for k in range(1, 43, 2):
            value += -((-z) // k)
            z = mul(mul(z, y), y)
        values.append(2 * value + 1)
        a = mul(a, step)
    assert 3**43 > scale and 3 * scale < 43 * 3**43
    return values


@cache
def cost(x):
    u = D + x * x / 2
    if x < Q(1, 4):
        return u
    step = expo(1 / (20000 * x * x))
    ratio = mul(step, step)
    w = scale
    total = 0
    for i, b in enumerate(profile()):
        total += mul(w, b) * (1 if i == 0 or i == 800 else 2)
        w = mul(w, step)
        step = mul(step, ratio)
    integral = Q(total, 200 * scale) + 8 * D / (12 * 100**2 * x * x) + Q(1, 10**7)
    return min(u, c * x + c * integral / x)


@cache
def entropy(m):
    return sum(m ** (2 * j) / (2 * j * (2 * j - 1)) for j in range(1, 33))


def trial(R, t, loss):
    lam = t / (1 + t)
    f = loglo(1 + t) / 2
    f = Q((scale * f) // 1, scale)
    bound = loss * t + D / R

    def excess(i, x):
        m = Q(i, h)
        s = m * m
        r = 1 - s
        if x is None:
            assert m >= Q(87, 100)
            val = (
                lam * (1 + 4 * s) / 2
                - s / 2
                - c * (2 * lam * m + r * r / (4 * lam * Q(85, 100)))
            )
        else:
            y = r * x / lam
            val = lam * (1 + y * y) / 2 - (y - m) ** 2 / 2 - r * cost(x)
        return r * f + val + entropy(m) - bound

    # All lower polynomials have second derivative <= 75.
    target = Q(75, 8 * h * h)
    choices = (
        [Q(i, 40) for i in range(41)]
        + [Q(i, 20) for i in range(21, 101)]
        + [Q(i, 10) for i in range(51, 91)]
    )
    j = 0
    for i in range(h):
        if i >= 87 * h // 100:
            x = None
        else:
            while j < len(choices):
                x = choices[j]
                if min(excess(i, x), excess(i + 1, x)) >= target:
                    break
                j += 1
            else:
                raise ArithmeticError((R, i))
        assert x is None or x <= 5
        assert i or x == 0
        assert min(excess(i, x), excess(i + 1, x)) >= target
    print("PASS", R, "upper", 1 - loss, "intervals", h, "last x", choices[j])


if __name__ == "__main__":
    assert loglo(Q(2)) + Q(1, 10**30) < D
    assert sum(Q(16**i, factorial(i)) for i in range(41)) > 5 * 10**6
    assert Q(3141, 1000) * c * c > 2
    trial(1, Q("8.8"), Q(".023"))
    trial(2, Q("7.8"), Q(".0628"))
    trial(3, Q("6.25"), Q(".0795"))
    trial(4, Q("5.5"), Q(".0895"))
~~~

### `outer.py`

~~~python
"""Outward rational enclosures for the rectangular estimate. Python 3.10+."""

from fractions import Fraction as Q
from functools import cache
from math import isqrt

if not __debug__:
    raise RuntimeError("Enable assertions")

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


# Bounds for 1+c*integral_0^x exp(-z^2/2) dz and exp(-x^2/2).
@cache
def sums(x):
    assert 0 <= x <= 2
    a = Q(1)
    H = Q(0)
    F = Q(0)
    for j in range(25):
        H += a
        F += a / (2 * j + 1)
        if j == 23:
            low = lo(1 + c0 * x * F)
        a *= -x * x / (2 * j + 2)
    assert low >= 1
    return low, hi(1 + c1 * x * F), hi(H)


def moment(x, A):
    # Mean increases with its linear parameter. Use the lower t/sqrt(A)
    # only in the decreasing part of the explicit formula.
    y = lo(x / up(A))
    B, _, H = sums(y)
    return hi(x / A + c1 * H / (root(A) * B))


@cache
def upper(R):
    if R in (1, 2, 3, 4):
        return Q(["0", ".977", ".9372", ".9205", ".9105"][R])
    R0 = max(R, 15)
    t = lo(Q("5.55") / (up(Q(R0)) - Q(".64")))
    h = lo(t * (Q(".39894228") + Q(".0215") * t / (1 + Q(".13") * t)))
    A = 1 + 2 * h
    lower = sums(lo(t / up(A)))[0]
    higher = sums(hi(t / root(A)))[1]
    ell0 = lo(t * t / (2 * A) - loghi(A) / 2 + loglo(lower))
    ell1 = hi(t * t / (2 * A) - loglo(A) / 2 + loghi(higher))
    delta = hi(2 * (t * t / (4 * h) - ell0))
    assert 0 < delta < 1
    x = hi(t / root(1 - delta))
    assert t * moment(t, A) / 2 - ell0 + ((1 + x * moment(x, A)) / A - 1) / 2 < Q(1, 2)
    return hi((h + ell1 + loghi(2) / R) / t)


@cache
def excess(R):
    return upper(R) - c0


def direction(m, r, s, J=26):
    A = Q(m * r, 2 * s * s)
    value = c0 * (2 + root(Q(2)))
    for i in range(1, J):
        R = A * 4**i
        assert int(R) == R and excess(int(R)) > 0
        value -= up(Q(2**i)) * excess(int(R))
    value -= Q(".71") * (2 + up(Q(2))) / root(A * 2**J)
    value -= Q(".15") / (A * root(Q(2 ** (3 * J))) * (1 - 1 / root(Q(8))))
    assert value > 0
    return lo(value)


def saving(m, r):
    return lo(Q(m * r, 2) * (direction(m, r, 1) + direction(m, r, r) / up(Q(r))))


# Previous middle estimates in thousandths, rounded up, and new claims.
# Each row gives m, K1,K2, U1,U2, b1,b2 in the theorem's notation.
rows = [
    (1, 0, 0, 1946, 3331, 972, 990),
    (3, 3000, 6000, 6737, 11579, 819, 727),
    (5, 8065, 14394, 11790, 20079, 556, 505),
    (7, 14022, 24627, 16900, 28821, 334, 289),
    (9, 15800, 27800, 22047, 37630, 601, 562),
    (15, 34625, 60015, 37647, 64287, 198, 166),
    (21, 52914, 90968, 53387, 91156, 24, 5),
    (27, 64372, 112006, 69208, 118164, 204, 154),
]
if __name__ == "__main__":
    for m, k1, k2, u1, u2, b1, b2 in rows:
        for r, k, u, b in ((1, k1, u1, b1), (2, k2, u2, b2)):
            assert saving(m, r) > Q(u, 1000)
            assert u > k and (u - k) ** 4 > (2 * b) ** 4 * (m * r) ** 3
            print(
                "PASS", m, r, "outer >", u, "middle <=", k, "lower", b, "in thousandths"
            )
~~~

### `ternary.py`

~~~python
"""The three-tip layer. All tests over integers, including the scaled cost."""

from math import prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def certify():
    # A, U, V, S, twist. The fourth word occurs twice.
    book = [
        ("110000", "00++++", "00---+", "+-0000", 1),
        ("101000", "0+0+++", "0-0+-+", "+0-000", 1),
        ("100", "0--", "0--", "+00", -1),
        ("100", "0-+", "0++", "+00", -1),
    ]

    def block(r, v, i):
        a, u, w, s, twist = book[r]
        count, k = divmod(v - i, len(a))
        t = twist ** (count % 2)

        def sign(text):
            return {"0": 0, "+": 1, "-": -1}[text[k]]

        z = int(a[k])
        X = (3 * z - 1, t * sign(u), sign(w), t * sign(s))
        if z:
            assert X[1] == X[2] == 0 and abs(X[3]) == 1
        else:
            assert X[3] == 0 and abs(X[1]) == abs(X[2]) == 1
        return X

    M = []
    for i in range(6):
        cells = [
            block(r, v, i) for r in (0, 1, 2, 3, 3) for v in range(len(book[r][0]))
        ]
        for h in (0, 2):
            M.append([x for c in cells for x in c[h : h + 2]])
    assert len(M) == 12 and all(len(row) == 42 for row in M)
    assert all(sum(M[i][j] for i in range(0, 12, 2)) == 0 for j in range(0, 42, 2))

    # The 24 permutations of rows and sign changes, before and after aggregation.
    total = [[0] * 42 for _ in range(12)]
    for r in range(6):
        for s in (1, -1):
            for t in (1, -1):
                for i, row in enumerate(total):
                    for j in range(42):
                        row[j] += M[(i + 2 * r) % 12][j] * s ** (i % 2) * t ** (j % 2)
    assert not any(any(row) for row in total)

    p = [16584, 6588] * 6
    q = [3606, 2046] * 6 + [4167, 2046] * 6 + [5169, 2427] * 3 + [4822, 2689] * 6
    d = prod(q)
    H = [
        [
            int(i == k) * p[i] * d
            - 10**6 * sum(x * y * (d // w) for x, y, w in zip(row, col, q, strict=True))
            for k, col in enumerate(M)
        ]
        for i, row in enumerate(M)
    ]
    previous = 1
    for k in range(12):
        pivot = H[k][k]
        assert pivot > 0
        for i in range(k + 1, 12):
            for j in range(k + 1, 12):
                val, rem = divmod(H[i][j] * pivot - H[i][k] * H[k][j], previous)
                assert not rem
                H[i][j] = val
        previous = pivot
    assert sum(p + q) ** 2 < (2 * 26760) ** 2 * 27
    print("PASS 24 tables, scaled cost below 26.760, numerator", sum(p + q))


if __name__ == "__main__":
    certify()
~~~

### `circles.py`

~~~python
"""Check all complex Fourier blocks with integer and rational arithmetic."""

from fractions import Fraction as Q
from functools import cache
from math import factorial, isqrt, prod

if not __debug__:
    raise RuntimeError("Enable assertions")

data = [
    (
        43,
        3,
        11347,
        1,
        3,
        [
            "2536014 2630451 1465032 5016432 3516204 4102563 4023615 1463205 0632541 5234160 6201345 5410326 4261503 0354162",
            "2405163 5412360 0263145 6320514 3264015 0326415 4615230 0541362 3264051 5312406 1054623 0362541 4156032 5142603",
            "6420351 3162504 0456213 4251360 2064153 5426031 5231406 0156324 2403561 0641523 5134260 0312645 3614025 3615042",
        ],
        [
            1959332,
            337534,
            185983,
            558472,
            185539,
            184430,
            526831,
            159982,
            94202,
            181473,
            87058,
            97784,
            469565,
            146444,
            112763,
            187281,
            91208,
            91358,
            504157,
            164248,
            100313,
            183425,
            113826,
            99389,
        ],
    ),
    (
        43,
        3,
        1421,
        1,
        6,
        [
            "2531640 5236014 6023514 0532416 0361452 4105263 5243016 3106452 5014236 4612530 4625130 1360425 1453062 2641503",
            "5241306 0453126 3150624 0143562 5316240 0246153 3251640 6410325 0634251 1064235 2605341 3615024 5320614 4621350",
            "0251463 5420316 5326041 3251604 0634251 0412635 6241503 5413062 1065342 4253106 0463152 3610542 1304526 3165204",
            "1465023 5413026 2530461 6103254 0642315 1362540 0635142 4026315 4261350 3201546 5236140 2354106 4510632 5014623",
            "6234150 2305146 4260315 0362451 1056432 6310542 0523614 0412653 5234106 4516032 4153206 3160425 0541326 6425130",
            "4162503 3160452 0645123 0356214 1502463 4613205 1043652 5320641 4623150 5243061 6310524 0325146 5231406 0256341",
        ],
        [
            3988282,
            603068,
            277375,
            1046442,
            248879,
            256644,
            438831,
            155781,
            106317,
            182699,
            90816,
            99353,
            428140,
            149546,
            99438,
            199031,
            107447,
            105746,
            431215,
            152511,
            105143,
            171568,
            95801,
            101777,
            424183,
            146640,
            96682,
            179819,
            109782,
            101253,
            437941,
            164665,
            104598,
            164984,
            92423,
            99735,
            444776,
            147383,
            99355,
            195381,
            95701,
            94300,
        ],
    ),
]
trees = {
    7: [("012", "3456"), ("0", "12"), ("1", "2"), ("34", "56"), ("3", "4"), ("5", "6")],
}
L = 10**32
S = 10**9
T = 10**5


def atan(q):
    return sum(Q((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(40))


pi = 16 * atan(5) - 4 * atan(239)
pi = Q((pi * 10**45) // 1, 10**45)
assert Q(314, 100) < pi < Q(315, 100)
assert Q(20, 81 * 5**81) < Q(1, 10**50)
assert Q(7**90, factorial(90)) < Q(1, 10**50)


@cache
def trig(p, t):
    x = 2 * pi * t / p
    assert 0 <= x < 7

    def part(r):
        y = x**r
        z = 0
        for i in range(r, 90, 2):
            z += y
            y = -y * x * x / ((i + 1) * (i + 2))
        return (L * z) // 1

    return (part(0), part(1))


def weights(p, g, e, l):
    assert (p, l) == (43, 14)
    assert 45 <= e <= 10**6 and e % 2 == 1
    assert len({pow(g, t, p) for t in range(p - 1)}) == p - 1
    a = isqrt(L * L // p)
    b = []
    for j in range(l):
        u = [trig(p, pow(g, t, p)) for t in range(p - 1) if (t + j) % l == 0]
        b.append(tuple(a * sum(v) // L for v in zip(*u, strict=True)))

    def mul(A, B):
        C = []
        for k in range(l):
            r = s = 0
            for i, (x, y) in enumerate(A):
                z, w = B[k - i]
                r += x * z - y * w
                s += x * w + y * z
            C.append((r // L, s // L))
        return C

    c = [(L, 0)] + [(0, 0)] * (l - 1)
    while e:
        if e % 2:
            c = mul(c, b)
        e //= 2
        if e:
            b = mul(b, b)
    return [(r * S // L, s * S // L) for r, s in c]


def matrix(word, d):
    assert sorted(word) == list("0123456"[:d])

    def entry(U, V):
        def h(i, j):
            return sum(word[int(x)] in V[j] for x in U[i])

        return h(0, 0) * h(1, 1) - h(0, 1) * h(1, 0)

    return [[entry(U, V) for V in trees[d]] for U in trees[d]]


def positive(A):
    # Fraction-free elimination. Pivots are leading principal determinants.
    n = len(A)
    assert A == list(map(list, zip(*A)))
    prev = 1
    for k in range(n):
        val = A[k][k]
        assert val > 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                x, rem = divmod(A[i][j] * val - A[i][k] * A[k][j], prev)
                assert rem == 0
                A[i][j] = x
        prev = val


def block(Z, p, q):
    E = prod(q)

    def dot(u, v):
        return sum(a * b * (E // w) for a, b, w in zip(u, v, q, strict=True))

    R, I = zip(*Z, strict=True)
    J = range(len(p))
    A = [
        [
            int(i == j) * p[i] * (S // T) ** 2 * E - dot(R[i], R[j]) - dot(I[i], I[j])
            for j in J
        ]
        for i in J
    ]
    B = [[dot(R[i], I[j]) - dot(I[i], R[j]) for j in J] for i in J]
    positive(
        [a + [-x for x in b] for a, b in zip(A, B)] + [b + a for a, b in zip(A, B)]
    )


def check(prime, g, e, a, b, lists, prices):
    d = 7
    l = 2 * d
    m = d - 1
    assert len(lists) == a * b and len(prices) == (a + b) * m and min(prices) > 0
    tables = [[matrix(w, d) for w in s.split()] for s in lists]
    assert all(len(t) == l for t in tables)
    H = []
    for i in range(a * m):
        row = []
        for j in range(b * m):
            v = [M[i % m][j % m] for M in tables[i // m * b + j // m]]
            assert sum(v) == 0 and max(map(abs, v)) <= 5
            row.append(v)
        H.append(row)
    W = weights(prime, g, e, l)
    for f in range(l):

        def entry(v, f=f):
            return [
                sum(x * v[(f + j) % l] for j, x in enumerate(c))
                for c in zip(*W, strict=True)
            ]

        Z = [list(zip(*(entry(v) for v in row), strict=True)) for row in H]
        block(Z, prices[: a * m], prices[a * m :])
    print(
        "PASS", d, a, b, "power", e, "blocks", l, "half trace", sum(prices), "/", 2 * T
    )
    return Q(sum(prices), 2 * T) + Q(a * b * m * m, 10**6)


if __name__ == "__main__":
    checks = [check(*row) for row in data]
    assert [row[:5] for row in data] == [(43, 3, 11347, 1, 3), (43, 3, 1421, 1, 6)]
    assert checks[0] < Q("34.114") and checks[1] < Q("64.208")
    print("PASS costs below 34.114 and 64.208")
~~~
