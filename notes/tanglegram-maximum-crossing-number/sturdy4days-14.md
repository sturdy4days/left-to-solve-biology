# The order of the tanglegram deficit in terms of the odd part of the leaf count

For the [maximum tanglegram crossing number](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), put
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\tfrac12\sum_{j\ge0}2^{-j}\mu(2^j)\approx 1.41234243,\qquad
 \mu(k)=\mathbb E|\epsilon_1+\cdots+\epsilon_k|
$$
using independent fair signs. Write $n=2^b m$ with $m$ odd.

**Theorem.** For the unrestricted maximum, there are absolute constants $0<c_1<c_2$ and $m_0$ such that whenever $m\ge m_0$,
$$
 \boxed{\displaystyle
 c_1 n^{3/4}m^{1/4}\ \le\ D_n-Cn\ \le\ c_2 n^{3/4}m^{1/4}.}
 \tag{1}
$$
The upper bound holds for every $n\ge1$. Equivalently the scale in (1) is $n\,2^{-b/4}$. This is a uniform statement. For instance, if $m$ is comparable to $\sqrt n$, the excess is of order $n^{7/8}$. In general both $b$ and $m$ may tend to infinity at arbitrary relative rates.

Thus as soon as the odd part tends to infinity the correction has **positive** sign and the stated order. At $m=1$ the correction has **negative** sign and order $n^{3/4}$ by [III](https://github.com/sturdy4days/left-to-solve-biology/blob/9747bf521ee0061fb26378ba77af5e6c670d983f/notes/tanglegram-maximum-crossing-number/sturdy4days-8.md). I do not give the leading coefficient, an effective threshold $m_0$, or the signs for the other small fixed odd parts.

### Dependencies and idea

I use these earlier proofs, all of which require review.

* [I, #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md), especially the local potential and the integral formula.
* [II, #5146](https://github.com/sturdy4days/left-to-solve-biology/blob/890361f512950a73b6ebba7de1da3ee17fc706b3/notes/tanglegram-maximum-crossing-number/sturdy4days-4.md), especially the construction and its two depth estimates. II characterizes when $D_n/n\to C$ and gives an upper error with an extra logarithm.
* III, #5310, especially the two-cut estimates in Sections 1–3.

The lower bound is the main issue. In a hypothetical near minimizer, split both trees about $2^{b/2}$ ways. We prove that almost all these splits are exact halvings and that the intersection table is too close to the product of its margins. The product entries on the regular part of the table are half-integers. This forces a contradiction. To detect that error one must extract a gain from comparatively deep vertices without losing the leading contribution from the rest of the tree. The estimate with an arbitrary shift in Section 2 accounts for interference between the two unexposed parts of the trees.

## 1. Scores and the local estimate from I

Identify matched leaves. At a pair of internal vertices with children $A,B$ and $L,R$ as label sets put
$$
 H_{uv}=|A\cap L||B\cap R|-|A\cap R||B\cap L|,
 \qquad G=\max_{x,y} x^{\mathsf T} H y
$$
with signs at the internal vertices. Each label pair is counted at its two lowest common ancestors. Thus $2D_n$ is the least $G$ over all inputs.

At a threshold $p$ in a tree, call vertices of size greater than $p$ top and the other internal vertices small. The groups at this cut are the maximal subtrees of size at most $p$. At a left split $u$, let $a,b'$ count its two children by opposite group, and write $z=a+b'$. In this section group sizes may be arbitrary. Let $d=(H_{uv})$ over the opposite top vertices. In the group tree restricted to the occupied groups, each entry up to sign is
$$
 d_v=a_l b'_r-b'_l a_r
$$
at children $l,r$, using sums under the subscripts. Pruning and suppressing unary vertices only removes zeros.

Use the notation
$$
 W=\mathbb E|d\cdot\epsilon|,\quad V=\sum_v d_v^2,\quad
 c=\sqrt{2/\pi},\qquad K=c/(2-\sqrt2).
$$
Let $k$ count the merges with two children of mass one and of opposite colors, meaning one label from each child of $u$. Call these mixed pairs. Their coefficients have magnitude one. Set $R_*=V-k$, the squared mass at all other coordinates.

For nonzero count vectors use the potential of I. On a vector supported in a single group $F(z)=C\|z\|_1$. When the nonzero counts are all one, $F(z)=T(\|z\|_1)$ where $T$ interpolates linearly between
$$
 T(2^j)=\tfrac12\,2^j\sum_{i\ge j}2^{-i}\mu(2^i).
$$
These definitions agree on one unit. Otherwise $F(z)=K\|z\|_2$. By I, Sections 2–5,
$$
 P=F(a)+F(b')-F(z)\le W,\qquad
 \delta=W-P\ge0,\qquad F(z)\le\tfrac32\|z\|_2 .
 \tag{2}
$$
We recall some more precise facts from that proof.

* Always $\sqrt{V/2}\le W\le\sqrt V$. For $R_*\ge1$, $W\ge c\sqrt V(1-R_* /(4V))$.
* For distinct groups (all occupied counts in $z$ equal one), if $s=\|z\|_1\ge4$, then $P\le c\sqrt{s/2}$. Indeed $P$ is bounded by the interpolation of $\mu$ at dyadic arguments evaluated at $s/2$ and $\mu(j)\le c\sqrt j$ for even $j$. The gcd inequality gives $\sum |d_v|\ge s-\gcd(\|a\|_1,\|b'\|_1)$. A three-leaf split with distinct groups will be called a triple.
* For repeated groups, if one child is supported in a single group, $P\le(1-\eta)W$ for an absolute $\eta>0$ by the strict numerical margins in I, Section 5. This holds also at $W=0$. Otherwise I, (3) gives
$$
 P\le\max\{K\sqrt V/2,\ c\sqrt{V-R_*/2}\}.
 \tag{3}
$$
  When $V=k>0$ in the repeated case one has the stronger $P\le cV/\sqrt{V+1}$ by I, Section 5.

We need the following uniform consequence. Outside triples, for $V>0$,
$$
 R_* \ \le\ C_0\delta\sqrt V
 \tag{4}
$$
with an absolute constant $C_0$.

To see this in the distinct case, if the two child sizes differ at $s\ge4$, then $V\ge2s/3$ by the gcd inequality and integrality, and $c\sqrt{3/4}<1/\sqrt2$. Hence $\delta$ is at least a fixed positive multiple of $\sqrt V$. At equal sizes put a red label on one side of the split and a blue label on the other. Start at the root of the restricted opposite tree, which is balanced in the two colors. Recurse through balanced children while possible. When a balanced node of counts $(j,j)$ splits into unbalanced children, its determinant is a nonzero multiple of $j$. For $j=1$ this is a mixed pair. For $j\ge2$ the squared mass $V'$ in its subtree is at least $j^2\ge2j$. Thus $V'-j\ge V'/2$. The stopped subtrees are disjoint, account for all labels, and all intervening determinants vanish. Consequently $V-s/2\ge R_*/2$. The size two case has $R_*=0$. For $s\ge4$ we have the second upper bound in (3).

It remains to compare (3) with $W$ when $R_*>0$. Its first entry has a fixed relative gap. For $R_*/V\ge1/8$, so does the second by $1-r/4>\sqrt{1-r/2}$ on $1/8\le r\le1$. For the remaining range, we first check why $R_*=1$ cannot occur at large $V$. At $R_*=1$, exactly one nonzero determinant outside the mixed pairs has magnitude one. At that merge both children have primitive count vectors (gcd one). Their sum is primitive and unbalanced, since a primitive balanced sum could only be $(1,1)$ and the merge would have been mixed. Contract each mixed pair to $(1,1)$. At every other merge apart from the exceptional one the vectors are parallel. Neither primitive child can contain a further parallel merge since the sum of parallel nonzero integer vectors has gcd at least two. At most one of the two children can be a contracted pair. No contracted pair can occur in a branch attached above the exceptional merge since the sum is unbalanced. Hence $k\le1$ and $V\le2$.

For $2\le R_*<V/8$ we have
$$
 \sum_v d_v^4\le V+R_*^2\le(5/8)V R_*.
$$
The weighted cosine estimate in I, Section 2 gives
$$
 W\ge c\sqrt V\left(1-\frac{\sum_v d_v^4}{4V^2}\right)
 \ge c\sqrt V\left(1-\frac{5R_*}{32V}\right).
$$
Compare with $c\sqrt{V-R_*/2}\le c\sqrt V(1-R_* /(4V))$. This proves (4).

## 2. A biased subset of coordinates and an arbitrary shift

Fix a subset $J$ of the coordinates of $d$. Let $U$ be the expected absolute sum for independent fair signs with the coordinates in $J$ omitted. Give the coordinates in $J$ arbitrary means of magnitude at most $\theta$, leaving the others fair, with all signs independent. Denote these signs by $\xi$. Then for absolute constants $\theta_0>0$ and $A_0<\infty$, for $0\le\theta\le\theta_0$,
$$
 \boxed{\displaystyle
 \mathbb E|d\cdot\xi+w|\ \ge\ P-A_0\theta^2(W-U).}
 \tag{5}
$$
Here $w$ can be **any real number** in the repeated case. We take $w=0$ in the distinct case. This is the only restriction on the shift. In applications it holds because two labels of the split cannot then be in the same opposite group.

The assertion is immediate for $V=0$. We have an elementary lower bound $(1-\theta)W$ for any shift. Independently replace a fair sign with probability $\theta$ by a sign of the required rescaled mean, also using replacements of mean zero where necessary. Conditional on the replacement positions and values, the sum over untouched positions is symmetric, so adding any constant cannot lower its expected absolute value. Jensen over the positions of the untouched fair signs gives the bound. Thus all fixed relative gaps above absorb the loss for sufficiently small $\theta$. In particular this deals with repeated rows with a concentrated child, distinct unequal splits of size at least four, and (3) at $R_*/V\ge1/8$.

### Only unit coefficients and zero shift

If the nonzero coefficients all have magnitude one and $w=0$, absorb coefficient signs into the biases. Let $h$ count the affected units. By separate affinity it suffices to take the $h$ means in $\{\theta,-\theta\}$. Pair opposite biases as far as possible. Each pair sum has the law of the sum of two fair signs erased to zero with probability $\theta^2$. The remaining biased signs have the same bias. Their absolute sum stochastically dominates the fair one, since relative to the fair law the probabilities at magnitude $r$ are multiplied by a constant times $\cosh(r\,\operatorname{arctanh}\theta)$, increasing in $r$. The other terms are independent and symmetric. Averaging absolute value over them gives an even convex function, so replacing the remaining biased signs by fair ones gives a lower bound.

If $j$ pairs are erased, the loss from the fair value is $\mu(V)-\mu(V-2j)$. For $0\le r\le V$,
$$
 \mu(V)-\mu(V-r)\le O(r/\sqrt V),
 \qquad
 \mu(V)-\mu(V-r)\ge \Omega(r/\sqrt V)\quad(r\ge2).
 \tag{6}
$$
Indeed step increments are the return probabilities at zero before the step, zero at odd times and comparable to $(i+1)^{-1/2}$ at even times $i$ by the central binomial formula. For the upper bound at $r>V/2$ use $\mu(V)\le\sqrt V$. Now $\mathbb E j\le h\theta^2/2$. If $h\le1$ nothing is erased. Otherwise $W-U=\mu(V)-\mu(V-h)$ and (6) proves (5). This includes the possible zero-slack triples. For a triple with a nonunit coefficient the only other pattern has $W=2$ and $P=1$.

### A shifted sum

Put $s_J=\sum_{v\in J} d_v^2$. Suppose $\max d_v^2\le V/2$. The characteristic function argument in I works even with the shift, giving
$$
 \mathbb E|d\cdot\xi+w|
 \ge c\sqrt V\left(1-\frac{\sum_v d_v^4}{4V^2}
                         -\theta^2\frac{s_J}{V}\right).
 \tag{7}
$$
Here are details. In the absolute moment integral with normalization $\sqrt V$, bound the real part of the characteristic function by its modulus, removing the shift. For each nonzero coordinate let $z=|d_v|/\sqrt V$ and $p=1/z^2\ge2$. Its modulus at $t$ is $(\cos^2(zt)+\lambda^2\sin^2(zt))^{1/2}$ where $\lambda$ is the sign mean. Bound the product by the weighted arithmetic mean of the $p$-th powers with weights $z^2$. Convexity bounds each power by
$$
 (1-\lambda^2)|\cos(zt)|^p+\lambda^2 .
$$
Thus the contribution to the lower bound after integration is $z^2(1-\lambda^2)f(p)$ in normalized units, where
$$
 f(p)=\frac{2}{\pi\sqrt p}\int_0^\infty\frac{1-|\cos v|^p}{v^2}\,dv
 \ge c(1-1/(4p))
$$
by I. Summing proves (7).

In the remaining range $2\le R_*<V/8$ the condition on the largest coordinate holds. By the comparison at the end of Section 1, the part in (7) before the bias loss exceeds $P$ by at least a fixed multiple of $R_* /\sqrt V$. The other outstanding possibility is the repeated case $V=k>0$. At $V=1$ use the fixed gap $P\le c/\sqrt2<1$. For $V\ge2$, the unbiased part in (7) exceeds $cV/\sqrt{V+1}$ by at least a fixed multiple of $1/\sqrt V$. Indeed $(1-1/(4V))-\sqrt{V/(V+1)}$ is positive and asymptotic to $1/(4V)$.

If $s_J\le L(R_*+1)$ for a sufficiently large absolute constant $L$ fixed below, this margin absorbs the bias loss for small enough $\theta_0$. Otherwise we claim
$$
 W-U\ \ge\ \Omega(s_J/\sqrt V).
 \tag{8}
$$
Let $h$ count the specified unit coefficients in $J$. Then $h\ge s_J-R_*$. Omit only $r=\lfloor h/2\rfloor$ of them, restoring all other terms with fair signs. This can only increase $U$. Write $S_j$ for a fair walk of length $j$ and $Z$ for the independent sum of the $R_*$ part, meaning all coordinates outside the $k$ specified ones. Then
$$
 W\ge\mu(k),\qquad U\le\mathbb E|S_{k-r}+Z|
 \le\mu(k-r)+O(R_* /\sqrt k).
$$
For the last step, at a fixed integer $z$, by symmetry the increase is $\mathbb E(|z|-|S_{k-r}|)_+$. This is $O(z^2/\sqrt k)$ by the maximum point probability and $k-r\ge k/2$. Use $\mathbb E Z^2=R_*$. Now $k\ge7V/8$, and (6) gives (8) on choosing $L$ large. Combining (7)–(8) proves (5).

## 3. Quantitative estimates at two different cuts

Suppose the lower assertion of (1) fails. For each integer $j\ge1$ choose an instance with $m\ge j$ and $D_n-Cn<n\,2^{-b/4}/j$. For inputs attaining the minimum score this gives
$$
 G\le 2Cn+o(n/\sqrt a),\qquad a=2^{\lfloor b/2\rfloor}
$$
where from now on $a$ denotes this power of two. Indeed $\sqrt a\asymp 2^{b/4}$. Put
$$
 t=\sqrt n,\qquad N=n^{3/4},\qquad
 \Delta=N+(G-2Cn)_+ .
$$
Then $a/t\to0$ and $\Delta=o(n/\sqrt a)$. We use the cut $t$ in both trees except where specified. In the four rectangles $H_{00},H_{01},H_{10},H_{11}$ the index 0 means top and 1 means small. For a left vertex $u$, write $W_u(q)$ for its $W$ at the opposite cut $q$. Write $S_L(p,q)$ for the sum of Euclidean norms of the rows of the group intersection table at cuts $p,q$. Define $S_R$ by summing over columns, with the same order of arguments. We use the following estimates and their transposes:
$$
 \begin{aligned}
 S_L(t,q)&\le\sqrt{nq}+O(\Delta)\quad(q\ge t),\\
 \sum_{|u|\le t}W_u(t)&=Cn+O(\Delta),\qquad
 \sum_{|u|\le t}\delta_u=O(\Delta).
 \end{aligned}
 \tag{9}
$$

For clarity, here is the use of III with a positive error allowed. Write $\tau_u(q)$ for the triangle defect (sum of the two child norms less the parent norm) of the group count vectors. Define
$$
 E_L=\sup_{q\ge t}\sum_{|u|>t}\tau_u(q),\quad
 E=E_L+E_R,\quad X(p)=\sum_{t<|u|\le p}W_u(t),
$$
and $Y$ in the transpose direction. Telescoping gives $S_L(t,q)\le\sqrt{nq}+E_L$. For any two cuts the two mixed rectangles have disjoint signs. We may maximize both, then negate the two sets of signs of one of them together to make the combined contribution from the remaining rectangles nonnegative. Thus their two maxima sum to at most $G$. At cuts $(p,t)$ with $p\ge t$, average each mixed score over its top signs and optimize its small signs. Applying (2) up to $t$ on both sides gives the bound (6) of III with the extra term $(G-2Cn)_+$, in particular
$$
 X(p),Y(p)\le\tfrac32[(1+\sqrt{p/t})\Delta+E].
$$
Indeed the two losses are at most $\tfrac32(\sqrt{nt}+\sqrt{np}+E)$. The layer bound (6a) of III is input-independent and remains true with $N$ replaced by $\Delta\ge N$. The summation there, Section 3, now gives $E\le 5E/8+1712\Delta$. This proves the first estimate of (9). For the rest, at $(t,t)$ the sum on each side equals $Cn$ less the sum of its frontier potentials plus its sum of slacks. Both potential sums are $O(\Delta)$ by the first estimate. The two expectations sum to at most $G$, proving (9).

Two consequences will be useful. First,
$$
 \sum_{a< |u|\le t} W_u(t) = O(n/\sqrt a+\Delta).
 \tag{10}
$$
Call this sum $B$. By (9) and the telescoping lower bound (2) at $(a,t)$ we have $B\le\tfrac32 S_L(a,t)+O(\Delta)$. To bound $S_L(a,t)-S_L(t,t)$ sum the defects over these same vertices. By III, equation (5), with a fixed $h=144$ and smaller child size $A_u$,
$$
 \tau_u(t)\le (2/\sqrt h) W_u(t)+\sqrt{2h}\, A_u/\sqrt{|u|}.
$$
Within a size interval $(s,2s]$ the smaller children are disjoint. Dyadic summation from $s=a$ bounds the total second term by $O(n/\sqrt a)$. The coefficient of $B$ after substitution is $1/4$, which proves (10).

Second, let $q\ge t$ and let $J$ be any set of right top vertices $v$ with $|v|\le q$. For each small row omit these coordinates as in (5), obtaining $U_u$. Then
$$
 \sum_{|u|\le t}(W_u(t)-U_u)=O(\sqrt{nq}+\Delta).
 \tag{11}
$$
In fact $U_u\ge W_u(q)$ by Jensen, and (2) at cuts $(t,q)$ and (9) give the assertion.

### Detecting the top rectangle

For any such $J$,
$$
 \sum_{v\in J}\left(\sum_{|u|>t}H_{uv}^2\right)^{1/2}
       =O\!\left(\sqrt{\Delta(\sqrt{nq}+\Delta)}\right).
 \tag{12}
$$
Take independent fair left top signs $x$. Choose the right small signs to optimize against these, breaking ties deterministically. Conditional on $x$, choose the right top signs independently, with means $\theta\,\operatorname{sgn}((H_{00}^{\mathsf T}x)_v)$ on $J$ and zero elsewhere. The expected top contribution is at least $\theta/\sqrt2$ times the left side of (12) by Khintchine. The optimized right small signs give $Cn+O(\Delta)$ in expectation.

Finally optimize each small left sign. Its coefficient includes the shift from the right small signs already fixed by $x$. This is zero in the distinct case since every label pair at this split is separated by the right cut. In all other cases (5) allows the shift. Thus the small left signs contribute at least
$$
 Cn-O(\Delta)-O(\theta^2(\sqrt{nq}+\Delta))
$$
by telescoping (2), the frontier bound in (9) and (11). These three contributions add with every entry counted once. Compare to $G$ and take $\theta=\theta_0\sqrt{\Delta/(\sqrt{nq}+\Delta)}$, reducing $\theta_0$ to at most one if needed. This proves (12), with its transpose also valid.

## 4. Almost all large splits are equal halves

Call an internal vertex large if its size exceeds $n/(2a)$. For sufficiently large $m$ this implies it is top. Let $L$ be the sum of the sizes of all unequal large splits in both trees divided by $n$. We allow nested subtrees and count their sizes with multiplicity. We will show $L=o(1)$ without any initial height bound.

For $r=1,2,4,\ldots,a$ take the band of sizes $(n/(2r),n/r]$. In each tree it contains at most $2r(1+L)$ vertices. The equal splits in this band have disjoint subtrees, and the count of unequal splits follows from their total mass. In particular the total number of large vertices on each side is $O(a(1+L))$.

**Large against top.** For left and right bands $r\le s$, the sum of absolute entries in their rectangle is, by Cauchy–Schwarz within each column and (12) on the $s$ band, at most
$$
 O\!\left(\sqrt{r(1+L)}\,\sqrt{\Delta n}\,s^{-1/4}\right).
$$
Here $\Delta\le n/\sqrt a$ eventually. Sum first in $r\le s$ and then in $s$, and transpose for the other half. The absolute mass between the large vertices is
$$
 O\!\left(\sqrt{1+L}\sqrt{\Delta n}\, a^{1/4}\right)
       =o(n)\sqrt{1+L}.
 \tag{13}
$$
For top left vertices outside the large bands, the transpose of (12) with $q=n/(2a)$ bounds the sum of row norms on top columns by $o(n/\sqrt a)$. Multiply by the square root of the number of large right columns. We obtain
$$
 \sum_{\substack{u\ {\rm top}\\v\ {\rm large}}}|H_{uv}|
        =o(n)\sqrt{1+L}.
 \tag{14}
$$

**Small rows, apart from mixed pairs.** We first dispose of triples. There are $o(n)$ of them, as in II, Section 2. For a fixed $M$ a triple whose parent has at most $M$ leaves forces strictly positive slack at that parent. In the distinct case a child of size three forces either an unequal split or a split of size six, the latter having $P\le(\mu(2)+\mu(4))/2<\mu(3)$ and $W\ge\mu(3)$ by the gcd estimate and splitting weights into units. In the repeated case strictness for $W>0$ follows from Section 1. At a repeated parent with $W=0$ the two child vectors are parallel, since all determinants in the group tree vanish. The triple vector has three distinct units, with $T(3)<K\sqrt3$ by interpolation. Its parallel sibling has potential at most $K$ times its norm and the parent has exactly that value, so the slack is strictly positive. Only finitely many patterns occur up to size $M$, hence these parents number $o(n)$ by (9). There are $O(n/\sqrt M)$ larger parents by the gcd bound on full rows, which gives expected absolute sum at least $\sqrt{|u|}/2$ per row against all fair signs, with total at most $G$. Let $M\to\infty$. Each triple has absolute mass at most three.

For nontriples of positive $V$ write $R_u=R_*$ from Section 1. By (4) and (9),
$$
 \sum R_u/\sqrt{V_u}=O(\Delta).
$$
If $V_u\le a$, the absolute sum of all the entries apart from mixed pairs is at most $R_u$ by integrality, and their combined mass is $O(\sqrt a\,\Delta)=o(n)$. For $V_u>a$ we have
$$
 \sum_{V_u>a}\sqrt{V_u}=O(n/\sqrt a+\Delta)
$$
over the nontriples in question. This follows from (10) and $W_u\ge\sqrt{V_u/2}$ for $|u|>a$. For $|u|\le a$ use $k\le a/2<V_u/2$ and (4). Thus the absolute mass outside mixed pairs in these rows **on large columns** is at most
$$
 O\!\left(\sqrt{a(1+L)}
 \sqrt{\left(\sum R_u/\sqrt{V_u}\right)
       \left(\sum_{V_u>a}\sqrt{V_u}\right)}\right)
       =o(n)\sqrt{1+L}
$$
by Cauchy–Schwarz first on the columns and then on the rows. In this display the first sum can include all nontriples of positive $V_u$.

**The gcd obstruction.** On a fixed right column $v$, mixed pairs from different rows use disjoint pairs of labels under $v$. Indeed a contributing row contains exactly two labels under $v$, split between its children. A strict descendant contains at most one. So their total mass is at most $|v|/2$. For an unequal split the full column has absolute mass at least $2|v|/3$ by the gcd bound. The difference of at least $|v|/6$ must come from (14) and the nonmixed terms just estimated. Summing over unequal large splits and using both directions yields
$$
 nL/6\le o(n)\sqrt{1+L}.
$$
Consequently $L=o(1)$, and in particular the mass in (13) is $o(n)$.

## 5. Rounding forces an error

Set $p=2^{\lfloor(b+1)/2\rfloor}$, $q=2^{\lceil(b+1)/2\rceil}$. Then $p,q\le2a$ and $pq=2^{b+1}$. Split down to $p$ left and $q$ right equal pieces, **stopping a branch early** if the next split is unequal. This defines a pair of pruned trees with original subtrees at their tips. Every split used or declined before the target depths is large. The tips stopped early carry $o(n)$ leaves on each side. There are therefore $(1-o(1))p$ full-depth left tips and $(1-o(1))q$ full-depth right tips.

Write $M_{uv}$ for the intersection count for any two nodes of these pruned trees, and $E_{uv}=|u||v|/n$. Over all pairs of tips put
$$
 D=\sum_{i,j}|M_{ij}-E_{ij}|,\qquad h_0=n/(pq)=m/2 .
$$
Every full-depth pair has $E_{ij}=h_0$ a half-integer, so $D\ge(1-o(1))pq/2$.

We show that $D=o(pq)$. To handle small denominators, put $h=h_0/32$. For a fixed internal right vertex $v$ with first child $v_0$, let $f_u=M_{u,v_0}/M_{uv}$ on left nodes of positive intersection. At the left root this equals $|v_0|/|v|$. Telescoping along the right tree first gives
$$
 D\le 2\sum_{v\ {\rm internal}}\sum_{i\ {\rm left\ tip}} M_{iv}|f_i-f_{\rm root}|.
 \tag{15}
$$
In fact when splitting the right column at $v$, apportion the parent error at the ideal proportions and add the two opposite deviations of size $M_{iv}|f_i-f_{\rm root}|$. Root errors are zero. Terms of zero weight are omitted.

For this $v$, telescope $f$ down the left tree, stopping at the first node $u$ with $M_{uv}<h$ or at a tip. At a traversed internal $u$ the weighted sum of the changes to its children is
$$
 \sum_{c\ {\rm child\ of}\ u} M_{cv}|f_c-f_u|=2|H_{uv}|/M_{uv}.
$$
Indeed after clearing denominators the two numerators are the opposite determinants. At a stop with small intersection, the remaining differences to the tips cost at most $M_{uv}$ in total. For $v$ at depth $e$, $E_{uv}\ge h_0 q/2^e$ since every left node has size at least $n/p$. Hence the small stops satisfy
$$
 M_{uv}\le \frac{2^e}{31q}|M_{uv}-E_{uv}|.
$$
At a fixed depth $e$ all these stopped rectangles are disjoint, so their absolute discrepancies sum to at most $D$. Since $\sum_{0\le e<\log_2 q}2^e<q$, (15) implies
$$
 D\le \frac4h\sum_{u,v\ {\rm internal}}|H_{uv}|+\frac{2D}{31}.
$$
All these internal vertices are large. Equation (13) gives $D=o(n/h)=o(pq)$, the desired contradiction. This proves the lower bound of (1).

## 6. Removing the logarithm in the construction

For the other direction write $n=a^2 Q$ with $a=2^{\lfloor b/2\rfloor}$ as above, so $Q=m$ or $2m$. We improve the sum in II, Section 7. Here are the inputs from II, Sections 4–7, with the depth letters $d,e$.

Each tree has a perfect top with $a$ groups. Each group holds a middle tree with $Q$ tips. Each tip carries a binary bundle of $a$ leaves, one to each opposite group. Within each of the $a^2$ cells we need a bijection between the two sets of $Q$ tips. The two top-by-bottom parts cost at most $Cn+O(\sqrt{an})$ each by the prefix construction of II, Section 4. All remaining entries outside the middle-by-middle part vanish. Since $\sqrt{an}\le a^{3/2}Q$, it suffices to bound the latter part by $O(a^{3/2}Q)$.

Take the middle trees and adjacent random rounding of II. In a cell let $N_{uv}$ count matches between two middle nodes. At a fixed depth sum, conditional on preceding depth sums, the margins are known. For a pair of internal vertices with $N=N_{uv}>0$ and first-child margins $A,B$, round $AB/N$ to one of the two adjacent integers with this conditional mean, writing $X$ for the answer. Then $H_{uv}=NX-AB$. The entries are conditionally independent, centered, zero for $N<2$, and have conditional range of length at most $N$. Use zero entries for empty intersections. Right and left signs are shared across cells in the same column and row of groups respectively.

At depths $d\le e$, over all internal pairs of those depths across the array, write
$$
 Z=\sum_{N_{uv}\ge2}N_{uv}^2,\qquad h=\max(0,\lfloor(\log_2 Q)/2\rfloor-2).
$$
The trees have depth at most $2h+7$ and $N_{uv}=O(Q 2^{-e})$. The collision estimate and the absolute sum estimate in the proof of II, (9), give
$$
 \begin{aligned}
 \mathbb E Z&=O(a^2Q^2\,2^{-d-e}),\\
 \sum_{u,v}\mathbb E|H_{uv}|&=O\!\left(a^2 Q\,2^{5d}(2^{-e/2}+2^{e-2h})\right).
 \end{aligned}
 \tag{16}
$$
The count profile in II can be exposed in increasing depth sum, since a choice uses only ancestor margins. No independence between levels is needed below.

Let $V$ in this section denote the sum of conditional variances of these entries given preceding depth sums. There are at most $a2^d$ rows and $a2^e$ columns. For **fixed row signs**, optimize the column signs. By conditional centering and independence, followed by Cauchy–Schwarz, the expected sum of absolute column sums given the margins is at most $\sqrt{a2^e V}$. Changing one fresh rounding changes that optimized sum by at most $N_{uv}$. The bounded differences exponential moment bound for its deviation above its own mean is $\exp(\lambda^2 Z/8)$. This follows by exposing the independent entries successively and applying Hoeffding’s lemma to each conditional increment, whose range has length at most $N_{uv}$.

There are at most $2^{a2^d}$ row sign choices. Taking the logarithm of the sum of these exponential moment bounds and optimizing in $\lambda>0$ shows that the conditional expected maximum over **both** sets of signs is at most
$$
 \sqrt{a2^e V}+\sqrt{a2^d Z\,(\log 2)/2}.
 \tag{17}
$$
For $Z=0$ the matrix vanishes. This estimate uses the variance in the term with the larger dimension. Since $|H_{uv}|\le N_{uv}$, (16) gives
$$
 \mathbb E V\le O(Q2^{-e})\sum\mathbb E|H_{uv}|.
$$
Apply Jensen to (17). Dividing by $a^{3/2}Q$, the expected maximum at these depths is
$$
 O\!\left(2^{-e/2}+2^{5d/2}
          (2^{-e/4}+2^{(e-2h)/2})\right).
 \tag{18}
$$
Using $V\le Z$ in (17) instead gives $O(2^{-d/2})$ in the same units.

At fixed $d$ use the latter estimate on $e<12d+8$ or $e>2h-12d-8$. There are $O(1+d)$ such levels. Over the remaining $e$ sum the three geometric tails in (18). They cost $O(2^{-d/2})$ altogether. Hence the total at this $d$ is $O((1+d)2^{-d/2})$. Sum in $d$ and transpose for $d>e$. The expected sum of the separate maxima is $O(a^{3/2}Q)$, so some set of bijections gives this bound on the entire middle part. The case $Q=1$ has no middle part. We conclude that
$$
 D_n\le Cn+O(a^{3/2}Q)=Cn+O(n\,2^{-b/4}),
$$
finishing the proof.

## Credit and scope

The signed formulation is from [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309). See t-choudhury’s [PR #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) and [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323) for the gcd bound. The construction uses earlier ideas of NickPlaysCrypto (desk #384), [green87945, #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), [npnelson, #291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) and [woud420, #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294) and [#301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301). The dependencies on my #5076, #5146 and #5310 are given above. This is an analytic argument for human review. It makes no new single-witness interval claim.

By sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
