# The sharp second-order scale for maximal tanglegram crossings

Write $\gamma(n)$ for the [largest possible minimum crossing count](https://lefttosolve.com/biology/p/tanglegram-maximum-crossing-number) among binary tanglegrams on $n$ matched leaves. Let
$$
 D_n=\tfrac12\binom n2-\gamma(n),\qquad
 C=\tfrac12\sum_{k\ge0}2^{-k}\mu(2^k)\approx1.41234243,
 \qquad \mu(m)=\mathbb E|\epsilon_1+\cdots+\epsilon_m|
$$
where the signs are independent and fair. A positive $Cn-D_n$ measures how far the best crossing count exceeds the prediction $\frac12\binom n2-Cn$.

**Theorem.** For every positive integer $n$ we have
$$
  Cn-D_n \le 3500\, n^{3/4}.
  \tag{1}
$$
For every power of two,
$$
  Cn-D_n\ge \tfrac13 n^{3/4}.
  \tag{2}
$$
In particular $Cn-D_n=\Theta(n^{3/4})$ along powers of two, even when optimizing over arbitrary trees and matchings. Formula (1) is one-sided for general $n$. In [#5146](https://github.com/sturdy4days/left-to-solve-biology/blob/890361f512950a73b6ebba7de1da3ee17fc706b3/notes/tanglegram-maximum-crossing-number/sturdy4days-4.md) I showed that $D_n/n$ stays separated above $C$ on odd integers. I do not optimize the constant in (1) or determine a limiting coefficient along powers of two.

For (1) I use the local inequality from [my note #5076](https://github.com/sturdy4days/left-to-solve-biology/blob/40b16205463ad351636451d1b59292bb7a339f99/notes/tanglegram-maximum-crossing-number/sturdy4days-3.md), henceforth I. The previous error in I was $O(n^{9/10})$. The new argument cuts each tree at $\sqrt n$, bounds each larger scale by cutting the two trees at *different* heights in leaf count, and absorbs the resulting errors simultaneously. To keep the sum over scales finite I estimate one part of the error along rows and another down columns, using disjointness of the smaller children within each layer.

For (2) I use the free sign blocks of woud420 [#294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). The earlier estimate within this family is $D_n^{\rm prefix}=Cn+O(n^{3/4})$. A loss of order $n^{3/4}$ in either direction was possible from that estimate. I show that the finite prefix optimum is strictly below $Cn$ by order $n^{3/4}$. I use mutually orthogonal rows for the largest two scales and a sharper tail estimate for the others.

## 1. Two cuts and their prices

Identify matched leaves. For two internal vertices $u,v$ with child sets $A,B$ and $L,R$ put
$$
 H_{uv}=|A\cap L||B\cap R|-|A\cap R||B\cap L|,\qquad
 G=\max_{x,y}x^{\mathsf T}Hy
$$
over independent signs. Each leaf pair contributes at its two lowest common ancestors. Swaps of children independently flip rows and columns. Thus the minimum crossing count for this input is $(\binom n2-G)/2$ and $2D_n$ is the least possible $G$.

For a threshold $p\ge1$ the left frontier consists of maximal subtrees of size at most $p$. Use a possibly different threshold $q$ on the right. Write $M$ for the table of intersection sizes, and put
$$
 S_L(p,q)=\sum_i\|M_{i,*}\|_2,\qquad S_R(p,q)=\sum_j\|M_{*,j}\|_2.
$$
For a left vertex $u$ with $|u|$ leaves set
$$
 W_u(q)=\mathbb E\left|\sum_{|v|>q} H_{uv}\epsilon_v\right|.
$$
Write $W'_v(p)$ for the transpose quantity. Both are nonincreasing as more signs are omitted, by conditional Jensen.

Sections 2–5 of I imply the following bound with $c_0=3/2$.
$$
 \sum_{|u|\le p} W_u(q)\ \ge\ Cn-c_0S_L(p,q).
 \tag{3}
$$
Indeed at each left split let $a,b$ be the vectors of counts by right frontier block. The local inequality I (4) gives $W_u(q)\ge F(a)+F(b)-F(a+b)$, with $F$ equal to $C$ on unit vectors and $F(z)\le c_0\|z\|_2$. It holds for **any** choice of the opposite groups, since its tree is just the tree above the groups. Telescope separately up to each left frontier root. This also explains why the two thresholds in (3) are independent.

For any cuts, the two off-diagonal submatrices (small rows against large columns, and large rows against small columns) can be optimized independently. Each maximum is at least the sum of the respective expectations. Negating the two sign vectors of one block if necessary preserves both maxima and makes the remaining contribution nonnegative. Hence
$$
 G\ \ge\ \sum_{|u|\le p}W_u(q)+\sum_{|v|\le q}W'_v(p).
 \tag{4}
$$

## 2. What a split costs after grouping

Fix a left split $u$ of size $s$. As above use the right frontier at $q$ as the groups, and let $a,b$ count the leaves of the two children by group, with $a$ corresponding to a smaller child. Write
$$
 A=\|a\|_1,\quad B=\|b\|_1,\quad s=A+B,\quad m=a+b,\quad
 \alpha=A/s,\quad e=a-\alpha m,\quad
 \tau_u(q)=\|a\|_2+\|b\|_2-\|m\|_2 .
$$
The two bounds we need are
$$
 \tau_u(q)\le\|e\|_2,\qquad
 \tau_u(q)\le\langle w,e\rangle,\qquad
 w=\frac a{\|a\|_2}-\frac b{\|b\|_2}.
$$
For the first, write $x=\|a\|_2,y=\|b\|_2,z=\|m\|_2$ and let $\theta\in[0,\pi/2]$ be the angle. Then $x+y-z=2xy(1-\cos\theta)/(x+y+z)\le xy\sin\theta/z$, the distance from $a$ to the line through $m$. For the second, substitute $a=\alpha m+e$ and $b=(1-\alpha)m-e$ into the inner products with their respective unit vectors. Notice $\|w\|_2\le\sqrt2$.

**Stopping rule and path matrix.** Prune empty groups in the right tree and suppress unary vertices. Remaining internal vertices $v$ are original vertices of size $|v|>q$. Subscripts now denote sums below a vertex, so $m_v$ is the mass from $u$ at $v$ and can be much smaller than $|v|$. The determinant $d_v=a_l m_r-m_l a_r$ for its two children $l,r$ is $H_{uv}$ up to the row sign. Omitted coefficients above the groups are zero.

Choose any intermediate frontier in this pruned tree. Bars denote totals at its nodes $j$. Along the edge from $v$ to child $c$ the change of the fraction $a_v/m_v$ is $\pm d_v/(m_vm_c)$. Thus $\bar e=Rd$ using the vertices strictly above the intermediate frontier. A column of $R$ at $v$ has entries $\pm\bar m_j/(m_vm_c)$ on descendants $j$ of $c$. Its absolute column sum is $2/m_v$. Each absolute row sum is at most one by summing
$$
 \frac{\bar m_j}{m_vm_c}\le
 \bar m_j\left(\frac1{m_c}-\frac1{m_v}\right)
$$
along the path, since the sibling has positive integer mass. This is the path estimate of I, Section 6. For any subset $U$ of these columns with $m_v>h$ it gives
$$
 \|R_U d_U\|_2^2 \le (2/h)\sum_{v\in U}d_v^2\le(4/h)W_u(q)^2.
$$
Indeed apply Cauchy–Schwarz in each row with weights $|R_{jv}|$, then the column bound and the $L^1$ Khintchine inequality.

**Restoring the original groups.** Let $e[j]$ denote the subvector below a stop $j$. For a single group $\|e[j]\|_2=|\bar e_j|$. In general, by nonnegativity,
$$
 \|e[j]\|_2\le\sqrt{\bar a_j^2+\alpha^2\bar m_j^2}
 \le|\bar e_j|+\sqrt2\alpha\bar m_j.
$$
In particular, stopping as soon as $m_v\le h$ or a leaf is reached, we get for any $h\ge1$
$$
 \tau_u(q)\le 2W_u(q)/\sqrt h+\sqrt2 A\sqrt{h/s}.
 \tag{5}
$$
This follows from $\sum_{\bar m_j\le h}\bar m_j^2\le hs$ and the triangle inequality. If $\alpha h\le1/2$, there is an improvement. At a light stop with $\bar a_j>0$ we have $\bar a_j\ge1$, so $\bar a_j\le2|\bar e_j|$ and $\alpha\bar m_j\le|\bar e_j|$. If $\bar a_j=0$, then $\|e[j]\|_2\le|\bar e_j|$. Thus in this case $\tau_u(q)\le\sqrt5\|\bar e\|_2\le5W_u(q)/\sqrt h$.

## 3. Bounding all scales without a logarithmic loss

Suppose $G\le2Cn$, as otherwise (1) already holds for this input. Set $t=\sqrt n$, $N=n^{3/4}=n/\sqrt t$. Write
$$
 E_L=\sup_{q\ge t}\sum_{|u|>t}\tau_u(q),\qquad
 X(p)=\sum_{t<|u|\le p}W_u(t).
$$
Use $E_R,Y$ for the transpose quantities and $E=E_L+E_R$. All are finite. Telescoping down the left tree to its frontier at $t$ gives $S_L(t,q)\le\sqrt{nq}+E_L$ since each coordinate at the root is at most $q$. Likewise $S_R(p,t)\le\sqrt{np}+E_R$. In (4) use cuts $(p,t)$ with $p\ge t$. The first sum contains all the terms up to $t$ plus $X(p)$. Use (3) at $(t,t)$ on the former, and its transpose at $(p,t)$ on the second sum. With $G\le2Cn$ this proves
$$
 X(p)\le c_0\big[(1+\sqrt{p/t})N+E\big],\qquad
 Y(p)\le c_0\big[(1+\sqrt{p/t})N+E\big].
 \tag{6}
$$
The point is that either orientation can be used, with the same error $E$.

**A single layer.** For $D=2^i$, $i\ge0$, take the left vertices $Dt<|u|\le2Dt$. Their smaller children are disjoint, because a selected child has at most $Dt$ leaves and cannot contain another parent in this layer. Thus $\sum A\le n$. Put
$$
 h=D^{9/10},\qquad k=D^{11/10},\qquad r=tD^{3/10},\qquad A_0=t/(2D^{1/10}).
$$
For any $q\ge t$ we have the uniform bound
$$
 \boxed{\displaystyle
 \sum_{u\ {\rm in\ layer}}\tau_u(q)
 \le 5D^{-11/20} X(2Dt)+5D^{-1/4}Y(r)+4D^{-1/20} N .}
 \tag{6a}
$$
The middle term is important. The estimate (5) alone with $h=D$ would allow a cost of order $N$ at every scale.

When $A\le A_0$ we have $\alpha k\le1/2$. Use the improvement after (5) with threshold $k$ and $W_u(q)\le W_u(t)$. This is covered by the first term. For each remaining $u$ stop at the first node satisfying any of
$$
 \text{leaf},\qquad m_v\le h,\qquad m_v\le k\ \text{ and }\ |v|>r.
$$
There are at most $n/r$ stops of the last kind since their original subtrees are disjoint. Write $w[j]$ for the subvector below $j$, and put $z_j=\|w[j]\|_2\,\operatorname{sgn}(\bar e_j)$, so $\|z\|_2\le\sqrt2$. The restoration bound and Cauchy–Schwarz give
$$
 \begin{aligned}
 \tau_u(q)&\le\sum_j\|w[j]\|_2\|e[j]\|_2\\
 &\le z^{\mathsf T}Rd+2\alpha\left(\sqrt{hs}+k\sqrt{n/r}\right)\\
 &\le z^{\mathsf T}Rd+4(A/\sqrt t)D^{-1/20}.
 \end{aligned}
$$
For instance the squared masses at nonleaf stops sum to at most $hs+k^2n/r$. The last terms sum to at most the last term of (6a). Columns with $m_v>k$ contribute at most $2\sqrt2 W_u(t)/\sqrt k$ by Section 2, covered by the first term.

**Summing the remaining columns.** These have $h<m_v\le k$ and $t<|v|\le r$. Set $b_{uv}=(R^{\mathsf T}z)_v$ for these columns on the current row and zero for all other pairs. Each stop below $v$ satisfies
$$
 |z_j|\le \bar a_j/\sqrt A+\bar b_j/\sqrt B
$$
by integrality of the counts in $a,b$. In the formula for $(R^{\mathsf T}z)_v$, the contribution for each child is a weighted average of the $z_j$ in that child, divided by $m_v$, up to sign. Bounding each average by the sum of the absolute values gives
$$
 |b_{uv}|\le\frac{a_v}{m_v\sqrt A}+\frac1{\sqrt B}.
$$
For fixed $v$, disjointness of the smaller children gives $\sum_u a_v\le |v|$ where $a_v$ is taken on row $u$. At most $n/A_0$ rows are involved, $B\ge Dt/2$, and $(a_v/m_v)^2\le a_v/h$. Consequently
$$
 \sum_u b_{uv}^2 \le
 \frac{2r}{h A_0}+\frac{4n}{A_0 Dt}
 =4D^{-1/2}+8D^{-9/10}\le12D^{-1/2}.
$$
Cauchy–Schwarz down each column now bounds the total by
$$
 \sqrt{12}\,D^{-1/4}\sum_{t<|v|\le r}\left(\sum_{|u|>t}H_{uv}^2\right)^{1/2}
 \le\sqrt{24}\,D^{-1/4}Y(r).
$$
This proves (6a). In (6) the growth of $Y(r)$ is only $D^{3/20}$ times $N$ plus the common error, giving summable powers.

**Closing the inequalities.** For completeness here are explicit constants. For $i<40$ use (5) with threshold $144D$. Write $X_i=X(2Dt)-X(Dt)$. The early layers cost at most
$$
 \tfrac16\sum_{i=0}^{39}2^{-i/2}X_i + 40\cdot18N
 \le \tfrac14(E+22N)+720N .
$$
Indeed in summation by parts the weights on the cumulative bounds (6) sum to one. The coefficient from their $1+\sqrt{p/t}$ terms is $1+\sqrt2+39(\sqrt2-1)<22$. Here $c_0=3/2$.

For $i\ge40$ put $S_a=\sum_{i\ge40}2^{-ia}=2^{-40a}/(1-2^{-a})$. The geometric bounds
$$
 S_{1/20}<8,\quad S_{1/10}<1,\quad S_{1/4}<1/160,\quad S_{11/20}<1/480
$$
follow by raising to integer powers. By (6a) and (6) the remaining cost is at most
$$
 5c_0\left[(S_{11/20}+S_{1/4})(N+E)
 +(\sqrt2 S_{1/20}+S_{1/10})N\right]+4 S_{1/20}N
 \le (N+E)/16+130N .
$$
We may sum over empty layers as well. Taking the supremum over $q$ gives $E_L\le5E/16+856N$. The identical bound holds for $E_R$, so $E\le 5E/8+1712N$ and $E<4600N$.

Finally (3) in both directions and (4) at $(t,t)$ give $G\ge2Cn-c_0(2N+E)$. Minimizing $G$ proves (1).

## 4. An estimate for every sufficiently long rectangular block

Write $c=\sqrt{2/\pi}$ and $c_a=\mu(a)/\sqrt a$. For even $a$ we have
$$
 c_a=\sqrt a\,2^{-a}\binom a{a/2},\qquad
 c\sqrt{a/(a+1)}\le c_a\le c .
$$
The formula follows by binomial summation. For the inequalities compare the integrals of $\sin^k x$ on $[0,\pi/2]$ for $k=a+1,a,a-1$. With $b_a=2^{-a}\binom a{a/2}$ the three values by integration by parts are $1/((a+1)b_a),\pi b_a/2,1/(ab_a)$ in increasing order. Also $c_{a+2}/c_a=(a+1)/\sqrt{a(a+2)}>1$. In particular for even $a\ge16$,
$$
 0.785<c_{16}\le c_a\le c<0.8 .
$$

For an $a\times b$ sign matrix use $G(M)=\max_{x,y}x^{\mathsf T}My$. Take $a\le b$, both powers of two. For any matrix, fair row signs followed by optimizing the column signs give mean $b\mu(a)$. Two constructions suffice here.

First, take $a$ rows of the order $b$ Walsh matrix, with entries $(-1)^{u\cdot v}$ on binary addresses. Orthogonality gives $\|M^{\mathsf T}x\|_2^2=ab$, so Cauchy–Schwarz yields
$$
 G(M)\le b\sqrt a .
 \tag{7}
$$

Second, when $b\ge16a$ there exists a matrix with
$$
 G(M)\le b\mu(a)+\tfrac45 a\sqrt b.
 \tag{8}
$$
For $a\le8$ one can omit the entire second term. Here $2^{a-1}$ divides $b$. Use every column up to global negation equally often. Against every row signing the sum of the absolute column sums is exactly $b\mu(a)$.

To prove (8) for $a\ge16$, let $Z=a^{-1/2}\sum_{i=1}^a\epsilon_i$. I first show the finite estimate
$$
 \log\mathbb E e^{t(|Z|-c_a)}\le 0.223 t^2 \qquad(0\le t\le1/2).
 \tag{9}
$$
We have $\mathbb E Z^{2k}\le(2k-1)!!$ since $\cosh(t/\sqrt a)^a$ is bounded coefficient by coefficient by $\exp(t^2/2)$. Indeed $(2k)!\ge2^k k!$ suffices before taking the $a$th power. By Cauchy–Schwarz,
$$
 \frac{\mathbb E |Z|^{2k+1}}{(2k+1)!}
 \le\frac{1}{2^k k!\sqrt{2k+1}} .
$$
Use the exact first moment and bound $1/\sqrt{2k+1}$ by $1/\sqrt3$ for $k\ge1$. Summing the series gives
$$
 \mathbb E e^{t|Z|}\le e^{t^2/2}+c_a t+\tfrac{t}{\sqrt3}(e^{t^2/2}-1).
$$
Factor out $e^{t^2/2}$ and use the tangent to log at $1+c_a t$. For $t>0$ this gives
$$
 \frac{\log\mathbb E e^{t(|Z|-c_a)}}{t^2}
 \le \frac12-\frac{c_a t-\log(1+c_a t)}{t^2}
    -\frac{(c_a-1/\sqrt3)(1-e^{-t^2/2})}{t(1+c_a t)}.
$$
For $z\ge0$, integrating $z^2u/(1+zu)$ over $0\le u\le1$ and applying Jensen with density $2u$ gives $z-\log(1+z)\ge z^2/[2(1+2z/3)]$. Also $1-e^{-t^2/2}\ge15t^2/32$ in this range. Since $1/\sqrt3<0.578$ and $1+c_a t\le1.4$, the last display is at most
$$
 \frac12-\frac{(0.785)^2}{2(1+8t/15)}-0.069 t .
$$
This function is increasing up to $1/2$ (its derivative is still positive there) and its endpoint value is below $0.223$. This proves (9).

Now choose the entries independently and fairly. For fixed row signs the optimized sum divided by $\sqrt a$ is a sum of $b$ independent copies of $|Z|$. Take $t=2\sqrt{a/b}\le1/2$ in (9). Exponential Markov and a union bound over the row signs give failure probability at most
$$
 2^a \exp\!\left(-\tfrac45 t\sqrt{ab}+0.223 b t^2\right)
 =\exp\!\left(a(\log2-1.6+0.892)\right)<1.
$$
This proves (8).

## 5. Summing from the central block outwards

Here is the prefix construction used in #294 and I, Section 7. For $n=2^d$ use perfect trees with addresses $x,y$ of length $d$. For each $k+\ell=d-1$, independently prescribe a bit $h(p,q)$ for every pair of prefixes of lengths $k,\ell$. Compute the right address successively by
$$
 y_{\ell+1}=x_{k+1}\operatorname{xor} h(x_{1:k},y_{1:\ell}).
$$
Fixing a left prefix of length $k$ and a right prefix of length $d-k$ determines $x$ uniquely by solving backwards. In particular this gives a bijection. Each prefix box with depth sum $d$ contains one match. When the depths of internal vertices sum to less than $d-1$, the four child counts are equal. At depth sum greater than $d-1$ there is at most one match, so again the determinant vanishes. At depth sum $d-1$ the two matches give the prescribed sign $(-1)^{h(p,q)}$. Thus the nonzero blocks have disjoint sign sets. Their maxima add and their entries can be chosen freely.

Set
$$
 A=2^{\lfloor(d-1)/2\rfloor},\qquad n=2r A^2,\qquad
 r=\begin{cases}1&d\text{ odd},\\2&d\text{ even}.\end{cases}
$$
Up to transposition the dimensions are $a_j=A2^{-j}$ and $b_j=rA2^j$, $0\le j\le\log_2 A$. Their multiplicities are $l_0=r$ and $l_j=2$ for $j\ge1$.

In what follows take $d\ge3$, so $A\ge2$. Write $B_d$ for the least signed maximum within the prefix family. The sum of the mean lower bounds $l_j b_j\mu(a_j)$ is $M_d\le B_d$. The part of $2Cn$ omitted by $M_d$ consists of the missing central copy when $r=1$ and the tail at all larger powers of two. Thus
$$
 \frac{2Cn-M_d}{rA^{3/2}}=(2-r)c_A+
       2\sum_{k\ge1}2^{-k/2}c_{2^k A}.
 \tag{10}
$$

Use (7) at $j=0,1$. After division by $rA^{3/2}$ the excess above the mean from these blocks is at most $r(1-c_A)+2\sqrt2(1-c_{A/2})$. For $j\ge2$ the ratio $b_j/a_j=r4^j$ is at least 16. Apply (8), with zero excess when $a_j\le8$. Since
$$
 \frac{a_j\sqrt{b_j}}{rA^{3/2}}=2^{-j/2}/\sqrt r,
$$
the total normalized excess for $j\ge2$ is at most
$$
 \frac8{5\sqrt r}\sum_{\substack{j\ge2\\2^j\le A/16}}2^{-j/2}
 =P_r(1-\beta_A),\qquad
 P_r=\frac{4(2+\sqrt2)}{5\sqrt r},\qquad
 \beta_A=\min(1,\sqrt{32/A}).
$$
The formula includes the empty sum for $A\le32$.

Subtract the two excess bounds from (10). With $c_*=\min_{k\ge-1}c_{2^kA}$ and $2\sum_{k\ge1}2^{-k/2}=2(1+\sqrt2)$ the result is
$$
 \frac{2Cn-B_d}{rA^{3/2}}
 \ge (4+4\sqrt2)c_*-(r+2\sqrt2)-P_r(1-\beta_A).
$$
The saved tail $P_r\beta_A$ covers replacing $c_*$ by $c$. Indeed $P_r>1.9$. If $A\le32$, then $c_*\ge1/\sqrt2$ by $c_1=1$, $c_2=1/\sqrt2$ and monotonicity on even indices, so $(4+4\sqrt2)(c-c_*)<1$. For $A>32$ the integral bounds give $c_*\ge c(1-1/A)$, hence $(4+4\sqrt2)(c-c_*)<8/A<1.9\sqrt{32/A}$.

Since $2D_n\le B_d$, this proves the finite estimate
$$
 \frac{Cn-D_n}{n^{3/4}}\ \ge\ \frac{2Cn-B_d}{2n^{3/4}}
 \ \ge\ \frac{r}{2(2r)^{3/4}}
 \left[(4+4\sqrt2)c-(r+2\sqrt2)-P_r\right].
 \tag{11}
$$
The right side exceeds $0.340$ for $r=1$ and $0.334$ for $r=2$. For instance these strict bounds follow by using $3.14159<\pi<3.14160$ and bounding the radicals to six places outwards by squaring. Both exceed $1/3$. For $n=1,2,4$ the claim follows immediately from $C>1.4$ (sum through $k=14$) and $D_n\le\binom n2/2$, completing (2).

In particular the prefix optimum alone has
$$
 Cn-B_d/2=\Theta(n^{3/4}) .
$$
The lower estimate is (11) and the upper estimate follows from $B_d\ge M_d$ and (10), since $c_m\le1$.

## Credit and scope

This is a mathematical proof for independent review. There is no new single-witness interval assertion. The lower estimate on the deficit uses I's local inequality, whose review is needed as well. The two-sided cut in Section 3 extends the unequal-cut argument in [#5146](https://github.com/sturdy4days/left-to-solve-biology/blob/890361f512950a73b6ebba7de1da3ee17fc706b3/notes/tanglegram-maximum-crossing-number/sturdy4days-4.md). The finite construction estimate uses the binary prefix family of [woud420, #294](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/294). Credit also to [Czabarka, Liu and Székely](https://arxiv.org/abs/2307.04309) for the sign formulation, NickPlaysCrypto (desk #384), [green87945, #260](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/260), [npnelson, #291](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/291) and [woud420, #301](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/301) for the earlier constructions and estimates, and [t-choudhury, #130](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/130) for the gcd argument used in I.

By sturdy4days with Codex, model gpt-6.3-astra. [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/).
