# The sharp limit inferior for maximum tanglegram crossings

For the [largest tanglegram crossing number problem](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number), let $\gamma(n)$ be the maximum of the minimum crossing count over all rooted binary tanglegrams with $n$ leaves. Put $D_n=\frac12\binom n2-\gamma(n)$. I obtain

$$
\boxed{\displaystyle
D_n\ge Cn-O(n^{9/10}),\qquad
\liminf_{n\to\infty}D_n/n=\lim_{d\to\infty}D_{2^d}/2^d=C
}
$$

where, for independent fair signs $\epsilon_i$,

$$
\mu(s)=\mathbb E|\epsilon_1+\cdots+\epsilon_s|,
\qquad C=\frac12\sum_{j\ge0}\frac{\mu(2^j)}{2^j}\approx1.41234243.
$$

The new result is the lower bound for **all** matchings and tree shapes. In particular it proves that even unrestricted choices cannot improve the leading constant of the binary prefix examples along powers of two. The limit superior over all leaf counts and the exact finite maxima in general remain open.

Credit goes to [Czabarka, Liu and Székely](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v31i1p57) for the signed formulation, to NickPlaysCrypto (desk #384), green87945 ([#260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260)) and woud420 ([#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294)) for the digital and prefix work, and to npnelson ([#291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291)) and woud420 ([#301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301)) for the uniform linear order and estimates. The constant and upper construction on powers of two are from #294. I include the needed existence argument below. I also use the gcd estimate from the finite bound work of t-choudhury ([#130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130), [#323](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/323)). The sign-moment argument uses the classical integral method of [Haagerup](https://doi.org/10.4064/sm-70-3-231-283) for the Khintchine inequality.

A separate [note on this account](https://github.com/sturdy4days/left-to-solve-biology/blob/9986f1887dde66e1d0ae72b0a985020833e7c5cd/research/tanglegram-deficit/README.md) reports a liminf lower bound of 0.8935 by counting disjoint sibling pairs. Its finite estimates and programs are independent of the proof here.

Contributed by sturdy4days with Codex, model gpt-6.3-astra, under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). This mathematical note is for human review.

## 1. The two contributions

Fix initial child orders. For a pair of internal vertices let $p,q,r,s$ be the four numbers of matching edges between their children, in row order. Put $H_{uv}=ps-qr$. Each pair of matched labels has exactly one pair of lowest common ancestors. Its order agreement contributes $+1$ and disagreement $-1$ to that entry. Child switches multiply rows and columns independently by signs. Thus
$$
B(H)=\max_{x,y} x^THy,\quad x_u,y_v\in\{-1,1\},\qquad
\operatorname{crt}=\frac{\binom n2-B(H)}2.
$$
In particular $D_n$ is half the least possible $B(H)$.

Cut both trees into maximal clusters of at most $n^{4/5}$ leaves. In the block of rows **within** left clusters and columns **above** right clusters I will obtain a maximum at least $Cn-O(n^{9/10})$. The transpose argument gives as much again on the other block. To make this work, a row must still pay enough when many of its leaves fall in the very same opposite cluster. Sections 2–5 prove the needed local estimate. Section 6 bounds the cumulative loss at the cluster roots and combines the blocks.

## 2. A sign estimate with a specified set of unit coefficients

Write $W=\mathbb E|\sum_i d_i\epsilon_i|$ and $V=\sum_i d_i^2$, with integer $d_i$. We need
$$
W\ge\sqrt{V/2},\qquad
W\ge\sqrt{(V+k)/\pi}\quad\text{if }k\text{ specified coefficients have magnitude 1 and }V>k.
\tag{1}
$$

Here is a derivation, including the constants. Ignore zeros and take $V>0$. Let $z_i=|d_i|/\sqrt V$, $p_i=z_i^{-2}$. Integrating the characteristic function and applying weighted AM–GM to the absolute cosines gives
$$
\frac W{\sqrt V}=\frac2\pi\int_0^\infty\frac{1-\prod_i\cos(z_i u)}{u^2}\,du
\ \ge\sum_i z_i^2 f(p_i),\qquad
f(p)=\frac2{\pi\sqrt p}\int_0^\infty\frac{1-|\cos v|^p}{v^2}\,dv.
$$
Indeed the AM–GM inputs are $|\cos(z_i u)|^{p_i}$ with weights $z_i^2$. The integral identity is the elementary $\int_0^\infty(1-\cos(ut))u^{-2}du=\pi |t|/2$ averaged over the signs.

Periodizing the even integral by $\sum_{\ell\in\mathbb Z}(v+\ell\pi)^{-2}=\csc^2 v$ and integrating by parts yields
$$
 f(p)=\frac{2\sqrt p}{\pi}\int_0^{\pi/2}\cos^p v\,dv
 =\frac{2}{\sqrt{\pi p}}\frac{\Gamma((p+1)/2)}{\Gamma(p/2)} .
$$
Put $c=\sqrt{2/\pi}$. The function $f$ increases to $c$ and $f(p)\ge c(1-1/(4p))$. In fact with $x=p/2$ the log of $f(p)/c$ tends to zero by Stirling's formula and has derivative in $x$
$$
\psi(x+1/2)-\psi(x)-1/(2x)
=\frac12\int_0^\infty e^{-xt}\tanh(t/4)\,dt\in[0,1/(8x^2)].
$$
The identity follows by integrating the geometric series for the digamma difference. Integration up to infinity gives the lower bound $\exp(-1/(8x))\ge 1-1/(8x)$ for the ratio.

For the first estimate in (1), either a coefficient by itself suffices by conditioning, or every $p_i\ge2$ and $f(p_i)\ge f(2)=1/\sqrt2$. For the second, let $R=V-k\ge1$. Every $d_i^2\le R$, including those in the specified set. Consequently
$$
 W\ge c\sqrt V\,(1-R/(4V))\ge c\sqrt{V-R/2}=\sqrt{(V+k)/\pi}.
$$

## 3. Geometry of a split with repeated colors

Let the opposite groups $j$ be the leaves of any rooted full binary tree. For the split on the first side let $a_j,b_j$ count the leaves of its two children falling in each group. Write $m=a+b$, $S=\sum m_j$, $\alpha=\sum a_j/S$, $e=a-\alpha m$. Subscripts at tree nodes denote sums below them. Here $A=\sum a_j>0$ and $B=\sum b_j>0$. Prune groups of mass zero and suppress unary vertices, which removes only zeros. For each internal node $v$ with children $l,r$ put
$$
 d_v=a_l b_r-b_l a_r=m_r e_l-m_l e_r .
$$
Use $W,V$ from (1) for this row. Let $k$ count nodes with two unit-mass children of opposite colors. These are disjoint pairs of groups, contributing $k$ unit coefficients.

Set $z=\|m\|_2$, $t=\langle a,m\rangle/z^2$, $p=\|a-tm\|_2$, $r_0=2\sqrt{t(1-t)}$. We claim
$$
 4p^2\le V+k r_0^2. \tag{2}
$$
When $m_l m_r\ge2$, the expression $d_v^2+8e_l e_r$ is nonnegative. For a negative product this follows from $(m_r |e_l|+m_l |e_r|)^2\ge4m_lm_r|e_l e_r|$. At a same-color unit pair the product is nonnegative too. At a mixed unit pair the expression equals $1-8\alpha(1-\alpha)=-1+8(\alpha-1/2)^2$. Since $2\sum_v e_l e_r=-\|e\|_2^2$ by telescoping,
$$
 V\ge 4\|e\|_2^2-k+8k(\alpha-1/2)^2
 =4p^2+4z^2(t-\alpha)^2-k+8k(\alpha-1/2)^2 .
$$
Use $z^2\ge2k$ and $(t-\alpha)^2+(\alpha-1/2)^2\ge(t-1/2)^2/2$ to get (2).

For the triangle defect $\tau=\|a\|_2+\|b\|_2-z$,
$$
 \tau\le\frac{2p}{1+\sqrt{1+r_0}}
 \le\max\left\{\frac{\sqrt V}2,\;(\sqrt2-1)\sqrt{V+k}\right\}. \tag{3}
$$
For the first inequality one may assume $p>0$. Put $q=p/z$. Since $\langle a,b\rangle\ge0$ we have $q\le\sqrt{t(1-t)}$. Then
$$
 \tau/p=\frac{\sqrt{t^2+q^2}-t}q+\frac{\sqrt{(1-t)^2+q^2}-(1-t)}q .
$$
Rationalizing shows each summand increases with $q$. At its upper endpoint the sum is $2/(1+\sqrt{1+r_0})$. For the second inequality use (2) and bound $\sqrt{V+k r^2}/(1+\sqrt{1+r})$ on $0\le r\le1$ by the larger endpoint ratio. The numerator is convex and the positive denominator concave.

Let
$$
K=\frac{\sqrt{2/\pi}}{2-\sqrt2}=\frac{1+\sqrt2}{\sqrt\pi} .
$$
When $V>k$, (1) and (3) imply $W\ge K\tau$, as $K/2<1/\sqrt2$ and $K(\sqrt2-1)=1/\sqrt\pi$.

## 4. The potential

Let $T$ be linear between successive powers of two, with values
$$
 T(2^j)=\frac{2^j}{2}\sum_{i\ge j}\frac{\mu(2^i)}{2^i}.
$$
Thus $T(1)=C$ and $2T(u)-T(2u)=\mu(u)$ at dyadic $u$. The slopes are nonincreasing, since the slope on $[u,2u]$ minus that on $[2u,4u]$ is $(\mu(2u)-\mu(u))/(2u)$. For even $s$, $\mu(s)=s\binom{s}{s/2}2^{-s}=\sqrt s f(s)$ by the displayed integral for $f$. Also $\mu(2i-1)=\mu(2i)$ by the sign walk. In particular $\mu(s)\le c\sqrt s$ for even $s$ and hence $T(s)\le K\sqrt s$ for all real $s\ge2$ by summing a geometric series and interpolating. We use $1.36<K<1.363$ and $C<1.42$, the last from the first three summands $1/2,1/4,3/16$ and the tail bound $K/\sqrt8$.

For nonzero nonnegative integer vectors define
$$
 F(a)=
 \begin{cases}
 C\|a\|_1 & \text{if only one coordinate is positive},\\
 T(\|a\|_1) & \text{if all positive coordinates are one},\\
 K\|a\|_2 & \text{otherwise}.
 \end{cases}
$$
The first two formulas agree on a single unit. In all cases $F(a)\le 1.42\|a\|_2$.

## 5. The local inequality

For every split as in Section 3,
$$
W\ \ge\ F(a)+F(b)-F(m). \tag{4}
$$

**Distinct labels.** Suppose $m$ consists of units. If $A=\sum a_j$, $B=\sum b_j$, then $\sum |d_v|\ge A+B-\gcd(A,B)$. At a merge of two nonzero count vectors, the gcd of their sum plus the determinant magnitude is at least the sum of the child gcds. For parallel vectors their gcds add. Otherwise the determinant magnitude is at least the product of the gcds. Telescope from the unit leaves. Splitting each integer coefficient into independent units cannot increase the expected absolute sum, by the convex chord bound conditional on the remaining terms. Hence $W\ge\mu(A+B-\gcd(A,B))$.

By concavity the right side of (4) is at most $2T(S/2)-T(S)$. This is the interpolation of $\mu$ at dyadic arguments evaluated at $S/2$. It is at most $\mu(\lceil S/2\rceil)$, since the even subsequence of $\mu$ is increasing and concave and each odd value equals its next even value. For clarity, $\mu(2j+2)-\mu(2j)=\binom{2j}j4^{-j}$ decreases in $j$, and the interpolation from 1 to 2 is constant. As $S-\gcd(A,B)\ge\lceil S/2\rceil$, (4) follows.

**Repeated labels with neither child concentrated on a single group.** Here at least one coordinate of $m$ exceeds one. Then $F(m)=Kz$ and the desired loss is at most $K\tau$. Section 3 handles $V>k$. If $V=k=0$, all group proportions agree because at each node the two child proportions coincide. Thus $\tau=0$. If $V=k>0$, contract the $k$ mixed unit pairs. Every remaining determinant vanishes, so the red fraction is constant, necessarily $1/2$ because each contracted pair is balanced. Thus aside from those pairs the counts in the two children are identical. Let $u$ be the sum of squares of these common counts, which is at least one because there is a repeated label. We get
$$
 K\tau=K(2\sqrt{k+u}-\sqrt{2k+4u})
 \le c\,k/\sqrt{k+1}\le\mu(k)=W .
$$
For the first bound rationalize and use $2\sqrt{k+u}+\sqrt{2k+4u}\ge(2+\sqrt2)\sqrt{k+1}$. The second follows for even $k$ from $f(k)\ge c(1-1/(4k))$ and $(1-1/(4k))^2\ge k/(k+1)$ for $k\ge1$. For odd $k$ use $\mu(k)=\mu(k+1)$ and monotonicity of $k/\sqrt{k+1}$.

**A child in one group.** If both are in the same single group the loss is zero. In different single groups with counts $r,s$ we have $W=rs$. For repeated labels, dividing the claimed loss by $rs$ gives $C(u+v)-K\sqrt{u^2+v^2}$ at $u=1/r,\ v=1/s$. This is at most $2(1.42-1.36/\sqrt2)<1$.

Finally let $a$ consist of $r$ units in group $j$ and let $b$ have at least two positive coordinates. We are still in the repeated-label case. Only ancestors of $j$ can contribute, with magnitudes equal to $r$ times the counts of $b$ in the sibling branches. Put $M=\sum_{i\ne j} b_i$. Then $W\ge r\mu(M)$ by splitting weights. For $M\ge3$ this gives $3r/2$ or more, and the loss is at most $Cr$. If $M=2$ concentrated on a single other group, $W=2r$. In all remaining cases $W\ge r$, and the norm of $b$ outside $j$ is at most $\sqrt2$. The quantity $(\|b+a\|_2-\|b\|_2)/r$ increases with $b_j$ and at $b_j=0$ is at least $\sqrt3-\sqrt2$ since $r\ge1$. The loss divided by $r$ is therefore at most $C-K(\sqrt3-\sqrt2)<1$. This proves (4).

## 6. Controlling overlaps and combining the blocks

We may assume $B(H)\le 3n$ since $2C<3$. For an original split with $s$ descendant leaves, use individual opposite leaves as groups. The gcd argument gives $\sum |d_v|\ge s/2$, so integrality and (1) give $W\ge\sqrt s/2$. The sum of all row expectations is at most $B(H)$ by first sampling all column signs and then optimizing all row signs. This also holds after transposition.

Write $L=n^{4/5}$ and call a vertex large when it has more than $L$ leaves below it. The large vertices are the internal vertices of a top tree whose leaves are the maximal clusters of at most $L$ leaves. Each tree has at most $2B(H)/\sqrt L$ large vertices. For each left cluster $i$ let $p_i$ be its vector of counts in the right clusters. I claim
$$
\sum_i\|p_i\|_2=O(n^{9/10}). \tag{5}
$$

For this purpose, return to the setting of Section 3. For any threshold $h>0$ we have
$$
\tau\le\|e\|_2\le 2W/\sqrt h+\sqrt{2h\min(A,B)} .
\tag{6}
$$
The first follows from the first step of (3) and $p\le\|e\|_2$. For the other, track the fraction $a_v/m_v$ down to each nonempty group $j$. Its change on the edge from $v$ to a child $c'$ is $\pm d_v/(m_v m_{c'})$. Hence $e=Rd$, where column $v$ has entries $\pm m_j/(m_v m_{c'})$ below that child and zeros outside $v$. Its absolute column sum is $2/m_v$. Each absolute row sum is at most one since the sibling mass is at least one and
$$
 \frac{m_j}{m_v m_{c'}}\le m_j\left(\frac1{m_{c'}}-\frac1{m_v}\right)
$$
telescopes. On coordinates with $m_j\ge h$ all contributing columns have $m_v\ge h$. Cauchy–Schwarz gives
$$
 \sum_{j:m_j\ge h}e_j^2\le \sum_{j:m_j\ge h}\sum_v |R_{jv}|d_v^2\le 2V/h\le 4W^2/h .
$$
For the other coordinates use $|e_j|\le h$ and $\|e\|_1\le 2AB/(A+B)\le2\min(A,B)$. This proves (6).

Telescope $\tau$ on the left top tree with the right clusters as groups. The root count vector has norm at most $\sqrt{nL}$. The row expectations use the large-large submatrix of $H$ and sum to at most $B(H)$, since any submatrix signing can be extended with independent random signs on omitted vertices. Thus (6) gives
$$
 \sum_i\|p_i\|_2
 \le \sqrt{nL}+2B(H)/\sqrt h
 +\sqrt{2h}\sum_{u\ {\rm large}}\sqrt{\min(A_u,B_u)}.
$$
Here $A_u,B_u$ are actual child sizes. Before the factor $\sqrt{2h}$, terms with smaller child size at most $\sqrt L$ sum to at most $2B(H)/L^{1/4}$ by the bound on the number of large vertices. For each other term with smaller child size $b$, charge its $b$ leaves $1/\sqrt b$ each, breaking ties arbitrarily. At successive charges up a leaf's path the charged child sizes at least double. Each leaf receives $O(L^{-1/4})$, so the last sum before its prefactor is $O(n/L^{1/4})$. Set $h=L^{1/4}$ to prove (5), and apply the same argument to the other side.

Now use the **small left, large right** block. Within each left cluster telescope (4), starting with $F=C$ at every individual leaf. The row expectations sum to at least
$$
Cn-\sum_i F(p_i)\ge Cn-1.42\sum_i\|p_i\|_2=Cn-O(n^{9/10}).
$$
This lower bounds the block maximum. The **large left, small right** block has the same bound by transposition. Optimize both since their signs are disjoint. If necessary flip every small left and every large right sign together. This keeps both target sums and negates the remaining contribution, so it can be made nonnegative. Hence $B(H)\ge2Cn-O(n^{9/10})$, proving the universal claim.

## 7. Why the constant is sharp

Here is the matching direction on the subsequence from #294. Use perfect trees of depth $d$ on $n=2^d$ leaves, with binary addresses $x,y$. For each $k+t=d-1$, freely choose a bit $h(p,q)$ for every pair of prefixes of lengths $k,t$. Form $y$ from left to right by
$$
 y_{t+1}=x_{k+1}\mathbin{\mathrm{xor}} h(x_{1:k},y_{1:t}).
$$
Fixing a prefix of $x$ of length $k$ and a prefix of $y$ of length $d-k$ determines all of $x$ by solving from the last given bit of $y$ backward. Thus there is a bijection and every such box contains one match. At depth sums below $d-1$, child counts are equal. Above $d-1$, a box has at most one match. At depth sum $d-1$ the two matches give the chosen sign $(-1)^{h(p,q)}$. The full signed matrix therefore consists of freely chosen rectangular sign blocks with disjoint signs.

For one block orient its smaller dimension as the row count $a$, the other as $b$, so $ab=n/2$. Choose its entries independently and uniformly from $\{-1,1\}$. For fixed row signs the optimized sum has expectation $b\mu(a)$. Changing one entry changes it by at most two, so the bounded differences inequality gives upper tail at excess $u$ at most $\exp(-u^2/(2ab))$. At $u=2a\sqrt b$ the union bound over $2^a$ row signs is below one. Thus the block can be chosen with maximum at most $b\mu(a)+2a\sqrt b$. Each smaller dimension $2^j\le\sqrt{n/2}$ occurs at most twice. The main terms sum to at most $2Cn$ and the errors sum to $O(n^{3/4})$ by the geometric series in $\sqrt a$. This proves $D_{2^d}\le C2^d+O(2^{3d/4})$, completing the limit claims.

For the numerical value one can sum the first 18 terms, stopping before $j=18$. The remaining sum lies between $(1-1/(4\cdot2^{18}))K/512$ and $K/512$ by Section 2. Using $1.362074144<K<1.362074146$ gives $1.4123424280<C<1.4123424307$ with rational arithmetic. The proof itself uses the series value.
