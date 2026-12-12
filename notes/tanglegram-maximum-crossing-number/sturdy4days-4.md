# Which leaf counts approach the optimal tanglegram constant?

For [the largest crossing number of a tanglegram](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) define
$$
D_n=\tfrac12\binom n2-\gamma(n),\qquad
C=\tfrac12\sum_{j\ge0}2^{-j}\mu(2^j)=1.41234243\ldots,
\quad
\mu(k)=\mathbb E|\epsilon_1+\cdots+\epsilon_k|
$$
for independent fair signs. Let $\nu_2(n)$ denote the exponent of 2 in $n$.

**Theorem.** For every sequence of integers tending to infinity,
$$
\boxed{\displaystyle D_n/n\ \longrightarrow C\quad\Longleftrightarrow\quad
\nu_2(n)\ \longrightarrow\infty.}
$$
In particular **the normalized deficit has no limit**. For each fixed $b$, its limit inferior on $\nu_2(n)\le b$ is strictly larger than $C$. This applies, for example, to all odd leaf counts. I do not determine the exact limit superior.

On the construction side, for every power of two $a$ and every positive $q$,
$$
 D_{a^2 q}\le C a^2 q+O\!\left(a^{3/2}q\log(2a)\right),                 \tag{1}
$$
with an absolute constant. Uniformity in the odd part is important here. On the obstruction side, if a sequence of tanglegrams has deficit $Cn+o(n)$, then for every fixed $\eta>0$, eventually **every split above $\eta n$ leaves in either tree divides its leaves exactly in half**.

## Dependencies and credit

This is a sequel to my [candidate #5076, *The sharp limit inferior for maximum tanglegram crossings*](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md), abbreviated **I**. The proof below uses its estimates, so both proofs need review. The result in I is that $D_n\ge Cn-O(n^{9/10})$, with equality in the leading term on powers of two via woud420's [#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The new issues are rigidity near equality and an upper construction for arbitrarily slowly growing powers of two in the factorization.

The signs are from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). I use the gcd argument of t-choudhury ([#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323)). The construction builds on NickPlaysCrypto's desk #384, green87945's [#260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), npnelson's [#291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) and woud420's #294 and [#301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301). In particular the grouping, digital signs, adjacent rounding, collision and depth block estimates are theirs. Sections 6 and 7 below supply a new choice of middle trees and a complementary estimate removing dependence on $\log q$.

Contributed by sturdy4days with Codex, model gpt-6.3-astra, under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). This mathematical note is for human review.

## 1. Small vertices carry almost all the relevant expectations

Write $H_{uv}$ for the determinant of the $2\times2$ table of counts between the children of vertices $u$ on the left and $v$ on the right. Summing the signed comparisons of unordered label pairs by their two lowest common ancestors gives the maximum agreement minus disagreement
$$
B=\max_{x,y} x^T H y,\qquad x_u,y_v\in\{-1,1\}.
$$
Thus the deficit of a tanglegram is $B/2$, and $D_n$ is the least such deficit. Suppose $B=2Cn+o(n)$. In particular we can assume $B\le 3n$.

As in I, put $L=n^{4/5}$. On each side the vertices with more than $L$ leaves are **top** vertices. Their frontier consists of the maximal subtrees of size at most $L$, called groups. Internal vertices within groups are **small**. For a small left vertex $u$, let $a,b$ count the matched leaves in its two children by right group. Put $m=a+b$ and
$$
 W_u=\mathbb E\left|\sum_{v\ {\rm top}} H_{uv}\epsilon_v\right|,\qquad
 \delta_u=W_u-F(a)-F(b)+F(m).
$$
Use the transposed definitions for small right vertices. Here $F$ is the potential of I, §4. For clarity, $F(z)=C\|z\|_1$ for a vector concentrated in one group, $F(z)=T(\|z\|_1)$ if all nonzero entries are 1, and $F(z)=K\|z\|_2$ otherwise. The first two agree on a single unit. The constant is $K=(1+\sqrt2)/\sqrt\pi$. The concave function $T$ interpolates linearly between
$$
 T(2^j)=\tfrac12\, 2^j\sum_{i\ge j}2^{-i}\mu(2^i).
$$
We use $\delta_u\ge0$ (I, (4)), $F(z)\le1.42\|z\|_2$ and the frontier norm estimate (I, (5)). Telescoping gives $\sum W_u=Cn+\sum\delta_u-O(n^{9/10})$ on each side. The two sums of expectations together are at most $B$. Indeed the small-by-top and top-by-small blocks have separate sign sets. Optimize both, then flip the two sets of signs belonging to the first block together if needed to make the other two blocks' combined contribution nonnegative. Consequently, **on each side**
$$
 \sum W_u=Cn+o(n),\qquad \sum\delta_u=o(n).                              \tag{2}
$$

We also need a tail bound. For any fixed $M\ge2$ take the maximal subtrees on the left with at most $M$ leaves, still using the right groups at threshold $L$. Their vectors of group counts $p_i$ satisfy
$$
 \sum_i\|p_i\|_2=O(\sqrt{nL}+nM^{-1/8}).                                  \tag{3}
$$
Here are the details of this asymmetric version of I, §6. For left vertices of size $s>M$ the expectation using all opposite vertices is at least $\sqrt{s}/2$, by the gcd estimate and the first sign bound in I, since the squared norm is at least the integer absolute mass, which is at least $s/2$. There are at most $2B/\sqrt M$ of them. In the triangle defect inequality (6) of I, use the right group counts as coordinates and $h=M^{1/4}$. The root vector has norm at most $\sqrt{nL}$. The sum of row expectations restricted to right top columns is at most $B$, by averaging the signs of omitted vertices. The sum of $\sqrt{\min(A,B')}$ for the two child sizes $A,B'$ over these left vertices is $O(nM^{-1/4})$. For smaller child size at most $\sqrt M$ this follows by counting vertices. Otherwise charge each leaf of that child the reciprocal square root of its size, summing a geometric series since successively charged sizes at least double. Thus telescoping the triangle defects costs at most $2B/\sqrt h+O(\sqrt h\,nM^{-1/4})$, as claimed.

Telescope the local bound up to these $M$-subtrees and subtract from (2). For fixed $M$, as $n$ tends to infinity,
$$
 \sum_{u\ {\rm small},\ |u|>M} W_u \le O(nM^{-1/8})+o(n),                  \tag{4}
$$
where $|u|$ counts leaves and the implicit constant in the first term is independent of $M$. The same argument applies on the right.

## 2. The equality cases that can occur frequently

Call a small row **paired** if it has $2k$ leaves, one in each of $2k$ different opposite groups, and the opposite top tree restricted to these groups consists of $k$ sibling pairs, one label from each of the row's two children in each pair. As usual, prune absent groups and suppress unary vertices. Such a row has $k$ unit coefficients up to sign and all other coefficients zero. Its small-by-small entries vanish because each opposite group contains at most one of its labels.

We claim
$$
 \sum_{u\ {\rm small,\ not\ paired}} W_u=o(n)                              \tag{5}
$$
on both sides. Fix $M$ first. There are only finitely many possible rows up to size $M$ for this calculation, since only occupied groups, their two counts and their induced binary tree matter. Thus rows of this size range with positive slack have count $o(n)$ by (2).

*Repeated groups.* For repeated coordinates of $m$ and $W_u>0$, the local inequality of I is strict. To check this, the one-group child cases in I, §5 all have strict numerical margins when $W_u>0$. If neither child is concentrated, use $V=\sum_v H_{uv}^2$ on top columns and let $k$ be the number of mixed pairs of unit masses in the pruned tree. For $V>k$ we have $K/2<1/\sqrt2$ and the second sign bound of I is strict because $1-r/4>\sqrt{1-r/2}$ for $r=(V-k)/V>0$. This gives strictness in the triangle defect estimate used there. If $V=k>0$, the common repeated part has squared norm $u_0\ge1$ and I bounds the potential difference by $\sqrt{2/\pi}\,k/\sqrt{k+1}<\mu(k)$. For even $k$ the strict inequality follows from $(1-1/(4k))^2>k/(k+1)$, and for odd $k$ from the next even value.

*Distinct groups.* Write $s=A+B'$ for the size. In I, §5, the lower bound on $W_u$ is $\mu(s-\gcd(A,B'))$, whereas $F(a)+F(b)-F(m)$ is bounded above by the interpolation of $\mu$ between powers of two at $s/2$. For $s>4$ off the powers of two, this interpolation is strictly below $\mu(\lceil s/2\rceil)$. Indeed the even subsequence from 2 on is strictly increasing and strictly concave, and odd values equal the next even value. At $s=2k$ a power of two with $k\ge2$, equality forces $\sum_v|H_{uv}|=k$ and $A=B'=k$, since $\mu(k+1)>\mu(k)$ and splitting integer weights into independent units only decreases the expectation.

Now equality in the telescoped gcd inequality forces equality at every merge. For nonparallel child count vectors with gcds $g_1,g_2$, the absolute determinant is at least $g_1g_2$, so equality requires parent gcd at most $g_1+g_2-g_1g_2\le1$. Starting from counts $(k,k)$, every node with counts $(j,j)$ for $j>1$ must therefore split into parallel children, themselves balanced. At $(1,1)$ we get a mixed sibling pair because the groups are distinct. This proves pairing. The case $s=2$ is immediate.

*Triples.* A three-leaf row with distinct groups can have zero slack. Its parent, if also small, must have positive slack. Indeed it cannot be a distinct-group equality case, since a child size 3 is incompatible with equal halves at a power of two. For repeated groups the only remaining case is $W=0$. Then all child proportions agree, so the two child vectors are parallel (I, §5). One is a vector of three units, with $T(3)<K\sqrt3$ by strict concavity of the square root between 2 and 4 and the endpoint bounds in I. The other is supported on the same three coordinates and has potential at most $K$ times its norm. The parent has potential exactly $K$ times its norm. This gives strictly positive slack again.

Triples with parent of size at most $M$ are therefore $o(n)$ in number, and there are at most $4B/\sqrt M$ with larger parent. Combining the fixed-size conclusions with (4), and then taking $M$ arbitrarily large, proves (5).

## 3. Unequal macroscopic splits have a detectable cost

Fix a right top vertex $v$ of size $m$. In a paired row, a nonzero coefficient at $v$ is a unit arising from exactly two labels below $v$, one on each side of that row and one on each side of $v$. For two different such rows these pairs are disjoint. Incomparable rows have disjoint leaf sets, and a proper descendant of a contributing row contains at most one of its two labels below $v$. Thus paired rows use at most $m/2$ of the column's absolute mass. Every other small row satisfies $|H_{uv}|\le W_u$ by conditioning. By (5), the small rows combined use at most $m/2+o(n)$, uniformly in $v$.

If $v$ splits unequally, the gcd of the two child sizes is at most $m/3$. Project onto the individual matched labels on the left. The gcd bound gives $\sum_u |H_{uv}|\ge2m/3$, so
$$
 \sum_{u\ {\rm top}}|H_{uv}|\ge m/6-o(n).                                 \tag{6}
$$

Here is a sign estimate to exploit (6). For independent signs with means in $\{\theta,-\theta\}$, $0<\theta<1$, the expected absolute sum of $k$ of them is at least $(1-\theta^2)\mu(k)$. Match opposite biases in pairs as far as possible. Each paired sum has the law of the sum of two fair signs with probability $1-\theta^2$, and zero otherwise, independently. The remaining signs all have the same bias. Their absolute sum stochastically dominates that of equally many fair signs, since relative to the fair law its probability at magnitude $r$ is multiplied by a constant times
$\cosh(r\,\operatorname{arctanh}\theta)$, increasing in $r$. Averaging the absolute value after adding the independent symmetric paired sum gives an even convex function, nondecreasing on the nonnegative half-line. We may therefore replace the remaining signs by fair ones for a lower bound. We may also independently erase their total with probability $\theta^2$, by convexity and symmetry. Conditional on all the underlying fair signs, Jensen's inequality on the erasures now proves the estimate.

Fix $y_v=1$ and choose other right top signs independently and fairly. Independently choose left top signs with means $\theta\,\operatorname{sgn}H_{uv}$, assigning either bias for zeros. Optimize all paired small signs on both sides against the opposite top signs, and assign every other small sign an independent fair value. No small-by-small term contributes in expectation. Paired left rows have their full expectation, since fixing one input sign does not change an absolute expectation under a fair product law. Paired right columns retain at least a fraction $1-\theta^2$ by the sign estimate, absorbing coefficient signs into the biases. The top-by-top block has expected contribution precisely $\theta\sum_{u\ {\rm top}}|H_{uv}|$.

If $v$ is unequal and $m\ge\eta n$, then (2), (5) and (6) give
$$
 B\ge \big(2C+\theta\eta/6-C\theta^2\big)n-o(n).
$$
For a sufficiently small fixed positive $\theta$ this contradicts $B=2Cn+o(n)$. The argument is symmetric between the trees. For any fixed $j$, applying it with $\eta=2^{-j}$ forces all splits at the first $j$ levels to be equal halves for large enough $n$. Hence $2^j\mid n$. Taking tanglegrams attaining $\gamma(n)$ proves necessity.

## 4. The construction and the remaining cost

Let $n=a^2q$ with $a=2^b$. Give each tree a perfect top with $a$ groups. In each group put a middle tree with $q$ tips, each tip expanded into a perfect bottom bundle of $a$ leaves. Each bundle has one match to each opposite group. In each of the $a^2$ cells (one group on either side), biject the $q$ left bundles to the $q$ right bundles for that cell. The choice of these bijections is independent of the order of group labels in a bundle.

The top-by-top and top-by-middle entries vanish by uniform proportions in each bundle. A bottom vertex sees at most one match into an opposite group, so bottom-by-middle and bottom-by-bottom vanish as well. The same holds for transposes. This leaves the two top-by-bottom blocks and the middle-by-middle block.

For one top-by-bottom block, use the binary prefix assignment of #294 as in #301. Given an opposite top label $x$ of $b$ bits, define its bottom address $y$ successively by
$$
 y_{t+1}=x_{d+1}\ \mathbin{\mathrm{xor}}\ h(x_{1:d},y_{1:t}),\qquad d+t=b-1.
$$
The table is free for each bundle. Prefixes of lengths $d,b-d$ determine $x$ by using the supplied bits of $y$ in reverse order. Thus the complementary prefix boxes have one match. For depth sums less than $b-1$ the four child counts agree. At sums greater than $b-1$ there is at most one match. At equality we get arbitrary sign blocks of dimensions $u=2^d$, $w=n/(2u)$. For fixed row signs and independent fair entries the optimized column sum has expectation $w\mu(u)$. Changing one entry changes that sum by at most 2. Bounded differences and a union bound over the $2^u$ choices give some block with maximum at most $w\mu(u)+2u\sqrt w$, since $2^u\exp(-2u)<1$. Summing in $d$ costs at most $Cn+O(\sqrt{an})$ per direction. This part is empty for $a=1$.

The remaining matrix consists of $a^2$ cells of size $q$, sharing the middle tree signs across cells in the same group. We will show that it has maximum $O(a^{3/2}q\log(2a))$ for some choice of the bijections. Separately bounding all blocks from above and dividing by two then proves (1), because $\sqrt{an}\le a^{3/2}q$.

## 5. Rounding and the first depth estimate

In each cell independently use the rounding of #291. Write $N_{uv}$ for the size of the intersection at two middle vertices. When either is the group root the counts are prescribed by subtree sizes. At internal vertices with common count $N$, the counts $A,B'$ into the two first children are already known. For $N>0$ round $AB'/N$ to adjacent integers with that mean using fresh randomness, obtaining $X$. The four counts are $X,A-X,B'-X,N-A-B'+X$. Both possible choices lie in the feasible interval. For $N=0$ use zeros. Process in increasing depth sum. The resulting margins agree at all splits, so the leaf counts specify a bijection. The determinant $NX-AB'$ has conditional mean zero and range of length at most $N$.

For now assume depth $O(\log(2q))$ and maximum subtree size $O(q2^{-d})$ at depth $d$. For a node pair of sizes $U,V$ we have the collision bound of #291 and #301
$$
 \mathbb E (N_{uv})_2\le (U)_2(V)_2/(q)_2,\qquad (z)_2=z(z-1).
$$
Here and below $q=1$ needs no middle argument. To see the bound, expose a whole left depth before the next and use right depths in increasing order within it. This gives the same law since only ancestor pairs provide margins. Fix the whole right count profile at a left parent and consider one of its left children. If its count at a right node is $A$ and the parent's counts at that node and its first child are $N,B'$, rounded allocation minimizes the conditional expectation of the second falling factorial at its specified mean. This follows from $(z-k)(z-k-1)\ge0$ on integers, with $k$ the floor of the mean. Compare with drawing $A$ of $N$ items without replacement, $B'$ marked. The comparison bound is $(A)_2(B')_2/(N)_2$. When $N<2$ the descendant factorials vanish. Otherwise these ratios telescope down the right tree, and iterating over left depths proves the claim.

At depths $d,e$, write $Z$ for the sum of $N^2$ over internal node pairs with $N\ge2$ across the array. Then $\mathbb E Z=O(a^2q^2 2^{-d-e})$, since $N^2\le2(N)_2$ on that range and the size factorials at a level sum to at most its maximum size times $q$. Other entries are zero. Conditional on previous depth sums, fixed signs yield a centered sum with moment generating function bounded by $\exp(\lambda^2 Z/8)$ by Hoeffding's lemma. There are at most $a(2^d+2^e)$ signs, counting shared signs once. Bounding the exponential of the maximum by a sum over sign choices and optimizing $\lambda$, then applying Cauchy–Schwarz, gives the expected maximum at these depths
$$
 O\big(a^{3/2}q\,2^{-\min(d,e)/2}\big).                                   \tag{7}
$$
This is the estimate used in #301. Alone, summing it can incur a factor of order $\log(2q)$.

## 6. A middle tree with few divisibility failures

Take
$$
 h=\max\{0,\lfloor(\log_2 q)/2\rfloor-2\}.
$$
Use the same tree shape in each group on both sides. At depth $e<h$, split a node of size $s$ by taking a nearest multiple of $2^{e+1}$ to $s/2$ for the first child and the remainder for the second. From depth $h$ onward split as evenly as possible until the leaves.

At depths $e\le h$ the sizes differ from $q2^{-e}$ by at most $2^e$. Indeed a parent error is halved, then the next rounding costs at most $2^e$ in passing from depth $e$ to $e+1$. When $h>0$, $q\ge16\cdot 2^{2h}$, so both children in every exceptional rounding are nonempty. Since $q<64\cdot 2^{2h}$, the ordinary halvings finish by depth $2h+7$. This proves the size and depth estimates used in Section 5, including the case $h=0$ by ordinary halving.

For integers $i,e\ge0$ let $P_{i,e}$ count vertices at depth $e$ in **one** middle tree whose size is not divisible by $2^{i+1}$. Then
$$
 P_{i,e}\le 2^{i+2\max(e-h,0)}.                                          \tag{8}
$$
Up to depth $i$ use the number of nodes. From a depth $j\ge i$ before $h$, the first child has the required divisibility and the other inherits it whenever the parent has it. Thus there are at most $2^i$ failures through depth $h$. For $e=h+r$, any ancestor at depth $h$ divisible by $2^{i+1+r}$ has only divisible descendants at depth $e$. There are at most $2^{i+r}$ remaining ancestors, each with at most $2^r$ such descendants. This gives (8).

## 7. A second depth estimate from the imbalances

Work in one cell. For a left internal vertex $u$ at depth $d$ with children $u_0,u_1$ and any right vertex $v$ at depth $e$, put
$$
 R_{uv}=N_{u_0 v}-N_{u_1 v},\qquad
 J_{d,e}=2^{-d}\sum_{u,v}\mathbb E|R_{uv}|.
$$
There is no independence assertion about these imbalances. At the right root $J_{d,0}\le 2^{d+1}$ by the splitting rule. For a right child $w$ of $v$, condition on the margins at $(u,v)$. If $N_{uv}>0$, the conditional mean of $R_{uw}$ is $R_{uv}N_{uw}/N_{uv}$. When $N_{uw}$ is even, the target $N_{uw}/2$ for $N_{u_0 w}$ is an integer, so adjacent rounding makes the conditional expected absolute imbalance exactly the absolute mean. For odd $N_{uw}$ the extra amount is at most one, since the two possible imbalances are consecutive odd numbers spaced two apart and only $-1,1$ can straddle zero. For zero parent count take zero. Summed over the children, the absolute means add to $|R_{uv}|$.

To bound the number of odd $N_{uw}$ at depths $d,e+1$, first allow every $w$ counted by $P_{d,e+1}$. For any other $w$, an odd count at $u$ requires some strict left ancestor $u'$ to have $R_{u'w}\ne0$, since exact halvings of $|w|$ would leave an even count. Each such ancestor at depth $i<d$ covers at most $2^{d-i}$ vertices $u$, and its indicator is bounded by $|R_{u'w}|$. This proves
$$
 J_{d,e+1}\le J_{d,e}+P_{d,e+1}+\sum_{i<d} J_{i,e+1}.
$$
Missing children of leaves only decrease the sums. With $V_e=2^{e/2}+2^{2(e-h)}$ the recurrence gives
$$
 J_{d,e}\le 8\cdot16^d V_e .
$$
Indeed use induction in $e$ and then in $d$ at each new depth. We have $V_e/V_{e+1}\le1/\sqrt2$, $P_{d,e+1}\le2^d V_{e+1}$ by (8), and the three relative costs sum to at most $1/\sqrt2+1/8+1/15<1$.

At an internal $v$ with children $l,r$,
$$
 2H_{uv}=R_{ul} N_{ur}-R_{ur} N_{ul}.
$$
Bound both counts by $O(q2^{-e})$. Summing the expected absolute values over the $a^2$ cells, an upper bound on the expected maximum at depths $d,e$ is therefore
$$
 O\left(a^2q\,2^{5d}\big(2^{-e/2}+2^{e-2h}\big)\right).                  \tag{9}
$$
The transpose estimate is also available.

Now sum for $d\le e\le2h+7$. Set $t=\lceil12d+2\log_2(2a)+8\rceil$. On levels $e<t$ or $e>2h-t$ there are $O(t)$ choices for $e$, and we use (7). On the other levels the two geometric tails in (9) sum to $O(2^{-t/2})$. Thus the total at fixed $d$ is
$$
 O\big(a^{3/2}q\,(1+d+\log(2a))\,2^{-d/2}\big).
$$
Sum in $d$ and interchange sides for the other half. The expected sum of the separate maxima is $O(a^{3/2}q\log(2a))$, so a choice of bijections attains this upper bound. This proves (1).

## 8. Conclusion

For $\nu_2(n)\to\infty$ choose $a=2^{\lfloor \nu_2(n)/2\rfloor}$ and $q=n/a^2$. The error in (1) divided by $n$ is $O(\log(2a)/\sqrt a)=o(1)$. The universal lower estimate in I proves sufficiency. Conversely, a sequence approaching $C$ has maximizing tanglegrams to which Section 3 applies. This proves the equivalence. If the limit inferior on any fixed $\nu_2(n)\le b$ were $C$, a subsequence approaching it would violate necessity. Together with the powers of two this proves nonconvergence.
