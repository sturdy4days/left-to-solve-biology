# Two comparisons for independent sums on a ring

@sturdy4days with OpenAI Codex (gpt-6.3-astra), 19 December 2026.

Each old window competes against its own fresh sample. Part I compares sums against maxima in a single finite example. Part II compares different window lengths as the ring grows. The arguments are independent. Equation and section numbers are local to each part. Both questions arise from work of Limic and Pemantle and the two mathematical supplements by Darby Bailey cited below. These results concern the cyclic probability model. They leave the catalogue's fixed-width target open.

## I. Comparing sums with maxima on a ring of 32,995,192 entries

Mathematical supplement for independent review. Builds on Darby Bailey’s [candidate 13167, especially Part III](https://github.com/darbybailey/left-to-solve-biology/blob/9a7d384fabe6ebf377133efb65bbafd5d76f4b4c/notes/nk-model-uniform-local-maxima-growth-constant/darbybailey-5.md). Our review 15043 checked Bailey’s four parts. Bailey already gives finite counterexamples and a fixed-law subsequence. This note uses two covering positions, relative rotations and a short-arc count to obtain a smaller finite example. No minimality or priority is claimed.

### Statement

The comparison is that of Limic and Pemantle, [Annals of Probability 32 (2004), 2149–2178](https://doi.org/10.1214/009117904000000081), [equations (2.2), (2.5) and Conjecture 2](https://arxiv.org/pdf/math/0308282v2#page=4). There are $N$ independent old entries on a ring. Compare each cyclic window of $k$ successive old entries with a private group of $k$ fresh entries. All $N(k+1)$ entries are independent with a common continuous law. Let $p$ be the probability that every old sum wins and let $p_*$ be the probability when the two maxima are compared instead. The latter depends only on ranks.

Take
$$
k=2^{24}=16\,777\,216,\quad K=k-1,\quad
d=\lfloor k/30\rfloor=559\,240,\quad N=2k-d=32\,995\,192.
$$
Set $x=1/20\,000$, $y=1/45$. Each entry is
$$
k^4 A+k^2 B+Z,\qquad
A\sim\operatorname{Bernoulli}(x/k),\quad
B\sim\operatorname{Bernoulli}(y/k),\quad Z\sim\operatorname{Unif}[0,1],
$$
with independent components. Then
$$
\boxed{p<0.99\,p_*}.
$$
The distribution is atomless. Sums are ordered by the count of A flags, then the count of B flags and then the sum of the noises. The condition $N\ge2k$ from Theorem 2.2 of the cited paper is separate from Conjecture 2, which asks for every pair in the model $N>K$. This note concerns the latter comparison only.

### 1. A lower bound from two covering positions

The greatest of all entries is old with probability $1/(k+1)$. Conditional on its location, the remaining order is uniform. Delete that position and the fresh entries of the $k$ windows it wins. The next maximum among the $N-1+k(N-k)$ retained entries is uniform in location. For each first position, exactly $d+1$ old second positions win all remaining windows. Their clockwise distances from the first are $k-d$ through $k$. Therefore
$$
p_*\ge L=\frac{d+1}{(k+1)(N-1+k(N-k))}.
\tag{1}
$$

### 2. Conditional comparison costs

Put
$$
w=x(1-x),\quad r=w y(1-y),\quad
a=\frac{\log18}{k},\quad
\alpha=w-2r,\quad\beta=r-\frac6k,\quad\gamma=r-\frac3k.
$$
The scalar certificate below verifies $\alpha,\beta,\gamma>0$, $0<a<3/k$, $(k+1)r\ge18$ and
$$
w(k-d)>800,\qquad r(k-2d)>17,\qquad
\gamma(k-3d)/2>6.
\tag{2}
$$
By counting exactly one flag and using Bernoulli’s inequality, a fresh group has exactly one A with probability at least $w$ and exactly one of each with probability at least $r$.

Condition on all old flags. Let $U,V$ be the numbers of old windows missing A and B respectively. Let $\mathcal T$ be the set of windows with exactly one A and $T=|\mathcal T|$. Among $\mathcal T$ write $E$ for the number missing B and $J$ for the number having exactly one B. The $U,E,J$ classes are disjoint.

On the $U$ class a fresh A defeats the old window. On the $E$ class one fresh flag of each type suffices. For each $J$ window with old noise sum $S$, its conditional chance to win is at most $1-r(1-F(S))$ where $F$ is the CDF of the $k$-noise sum. The fresh draws are private. Each factor has $k$th moment at most
$$
\int_0^1(1-r+ru)^k\,du\ \le\ \frac1{(k+1)r}\ \le\ \frac1{18},
$$
since $F(S)$ is uniform. Each old noise occurs in at most $k$ factors. Apply Hölder in each independent noise successively with exponent $k$, padding by ones at lower multiplicity. The cumulative effect replaces each factor by its $L^k$ norm. This is Bailey’s two-flag comparison, giving the conditional upper bound
$$
\exp(-wU-rE-aJ).
\tag{3}
$$

Write $j,l$ for the total old A and B counts. For $j<2$ there are at least $k-d$ windows missing A. Their total contribution is at most $2^{-800}$. For $j\ge4$ use the probability of having at least four A flags. It remains to treat $j=2,3$.

### 3. Two old A flags

Exactly $d+U$ windows have two A flags, by summing their incidences. Thus
$$
h=N-T=d+2U.
$$
Write $z$ for the number of windows missing B outside $\mathcal T$, so $E=V-z$ and $0\le z\le h$. If $l\le1$, then $V\ge k-d$ and (3) is at most
$$
e^{-\alpha U}\epsilon,\qquad
\epsilon=\frac1{7\cdot20^5},
\tag{4}
$$
since $E\ge k-2d-2U$ and $e^2>7$, $e^3>20$.

For $l=2,3$ at most $(l-2)k+d+V$ windows contain two or more B flags. This is the number of spare incidences after giving one to each nonempty window. At least $(4-l)k-2d-2V$ have exactly one B. Among the $h$ windows outside $\mathcal T$, $z$ miss B and so at most $h-z$ can have one B. Hence
$$
J\ge (4-l)k-3d-2U-2V+z.
$$
Substitution in (3) gives
$$
18^{-(4-l)}\exp\big(3ad-(w-2a)U-(r-2a)V+(r-a)z\big).
\tag{5}
$$
This upper bound holds even if the lower estimate for $J$ is negative.

**Relative rotations.** Hold both flag patterns fixed up to rotating B. The probability law is invariant under such a rotation, including when B overlaps an A position. The mean of $z$ over all $N$ rotations is $hV/N$. On $[0,h]$ the exponential lies below the chord through its endpoints. Consequently
$$
\operatorname{avg}e^{(r-a)z}
\le 1+\frac VN\big(e^{(r-a)h}-1\big)
\le e^{2(r-a)U}\left(1+\frac VN\right).
$$
The last step uses $h=d+2U$ and $e^{rd}\le2$. As $3ad<9d/k$ and $e^{9d/k}\le27/20$, the rotational average of (3) is at most
$$
\frac{27}{20}\,\frac{e^{-\alpha U}}{18^{4-l}}\,
 e^{-\beta V}\left(1+\frac VN\right).
\tag{6}
$$
For $l\ge4$ retain only $e^{-\alpha U}$ and use the count probability.

### 4. Three old A flags

At most $3k-(N-U)$ windows have multiple A flags by the same incidence argument. Thus
$$
T\ge 2(N-U)-3k=k-2d-2U.
\tag{7}
$$
For $l=0$, $E=T$ and (4) applies.

#### A single B position

Conditional on $l=1$, its position is uniform on the ring. It covers a block of $k$ successive windows. Write $E(b)$ for the number of $\mathcal T$ windows missed by the block at placement $b$. Here $J=T-E(b)$, so (3) is at most
$$
e^{-wU-aT} e^{-\gamma E(b)} .
$$

We first bound how many placements miss at most $s$ members of $\mathcal T$, for each integer $s\ge0$. Suppose $T-2s>d$. Any two qualifying blocks overlap in at least $T-2s$ windows. For starting points at circular distance $z$ their intersection has size $\max(k-z,d)$, by adding the overlaps from the two directions. Hence their starting points have pairwise distance at most $b_0=k-T+2s<k-d\le N/2$. A negative $b_0$ allows no qualifying block.

For $b_0\ge0$, a nonempty set $S$ of such points has size at most $b_0+1$. Indeed $S$ and the cyclic sumset $S+\{b_0+1,\ldots,N-b_0-1\}$ are disjoint. The latter contains at least $\min(N,|S|+N-2b_0-2)$ labels, since adjoining a translate by one step adds at least one label until the circle is full. The claimed size bound follows.

With $M_s=\#\{b:E(b)\le s\}$, this cap, (7) and the trivial cap $N$ when $T-2s\le d$ give
$$
M_s\le2d+2U+1+2s+
 N\mathbf1_{\{s\ge (k-3d)/2-U\}} .
\tag{8}
$$
Average (8) over a nonnegative integer $G$ with $\Pr(G\ge i)=e^{-\gamma i}$ for integers $i\ge0$. Its mean is $1/(e^\gamma-1)\le1/\gamma$. Thus $\operatorname{avg}_b e^{-\gamma E(b)}=\mathbb E M_G/N$ is at most
$$
\frac{2d+2U+1+2/\gamma}{N}
+e^{-\gamma(k-3d)/2+\gamma U}
\le e^{\gamma U}M,\qquad
 M=\frac{2d+1+2/\gamma}{N}+\frac1{400}.
$$
We used $1+\gamma U\le e^{\gamma U}$ and (2). Since $2a+\gamma\le2r$ and $e^{2ad}\le5/4$, (7) now bounds the averaged contribution at $l=1$ by
$$
e^{-\alpha U}\frac5{4\cdot18}M .
\tag{9}
$$

#### Two B positions

For $T>0$ the last two costs in (3) are the product over $\mathcal T$ of factors $e^{-r},e^{-a},1$ according as zero, one or two B flags occur. By the arithmetic–geometric mean inequality this product is at most the average of the $T$th powers of these factors. For each fixed window the counts of unordered B pairs giving zero, one and two hits are $\binom{N-k}2,k(N-k),\binom k2$ respectively. Thus the average of (3) given $l=2$ is bounded by
$$
e^{-wU}\frac{\binom{N-k}2 e^{-rT}
 + k(N-k)e^{-aT}+\binom k2}{\binom N2}
\le e^{-\alpha U}R,
\tag{10}
$$
where
$$
R=\frac{\binom{N-k}2\epsilon+k(N-k)\cdot5/(4\cdot18)+\binom k2}{\binom N2}.
$$
The first expression is valid also for $T=0$, with every power equal to one. For the final inequality apply (2), (7) and $a<r$. For $l\ge3$ retain only $e^{-\alpha U}$.

### 5. Counting placements and summing

For flags of probability $z/k$, put $C(z,j)=\binom Nj(z/k)^j$, bounding the chance of at least $j$ flags. For exactly $j=2,3$ flags, give every placement with $u$ uncovered windows a weight $e^{-bu}(1+s u/N)$ where $b>0$ and $s=0$ or $1$. An upper bound for the total weighted probability is
$$
\begin{aligned}
G(z,j,b,s)=\frac Nj(z/k)^j\bigg[
&\binom{N-1}{j-1}-j\binom{k-d-1}{j-1}\\
&+j\binom{k-d-2}{j-2}\left(\frac1b+\frac{s(1+b)}{Nb^2}\right)\bigg].
\end{aligned}
\tag{11}
$$
To see this, order positions clockwise with one distinguished start. Their positive gaps sum to $N$. A gap of length $g$ accounts for $(g-k)_+$ uncovered windows. At most one gap exceeds $k$ since $N<2k$. The zero-miss count of gap vectors is therefore $\binom{N-1}{j-1}-j\binom{k-d-1}{j-1}$. At positive $u$ it is $j\binom{k-d-u-1}{j-2}$ when the remaining gaps fit, and zero otherwise. Use the first positive count for the tail and sum $(1+b)^{-u}(1+s u/N)$ over $u\ge1$, since $e^{-b}\le1/(1+b)$. Each start has $N$ choices and each placement was counted $j$ times. Dropping all absence probabilities gives (11).

Write $A_j=G(x,j,\alpha,0)$ and $B_j=G(y,j,\beta,1)$. The old flag arrays are independent. In (6) the rotational averaging leaves both miss counts unchanged, so the resulting weights sum separately. Equations (3)–(11) give
$$
\begin{aligned}
p\le {}&2^{-800}+C(x,4)+(A_2+A_3)\epsilon\\
&+A_2\left[\frac{27}{20}\left(\frac{B_2}{18^2}+\frac{B_3}{18}\right)+C(y,4)\right]\\
&+A_3\left[C(y,1)\frac{5 M}{4\cdot18}+C(y,2)R+C(y,3)\right].
\end{aligned}
\tag{12}
$$
Dividing this upper bound by (1) and taking the floor in units of $10^{-12}$ gives **989408856529**. Hence $p/p_*<0.99$.

### 6. Arithmetic and independent controls

All final inequalities are rational after using $e^3>20$, $e^2>7$ and
$$
 e^v\le1+v+\frac{v^2}{2(1-v/3)}\qquad(0<v<3).
$$
The last inequality sums the Taylor tail from degree two by bounding the ratios of successive terms. A separate integer calculation, counting noncovering placements directly by the unique long gap and clearing denominators, reproduced all eight term floors and the final floor. Small exhaustive controls checked 495,982 two-A rotations, 219,993 three-A two-B placements and 527,107 placement sublevel counts. The latter include 18,097 tight diameter caps and 929 cases in which dropping the last term in (8) would invalidate that bound. These checks support the combinatorics. The proof above uses the displayed general inequalities.

Save the listing as `turn24.py` and run `python3 -IB turn24.py` with assertions enabled.

```python
"""Two independent flags at k = 2**24. Exact rational certificate."""
from fractions import Fraction as F
from math import comb, factorial

def verify():
    if not __debug__:
        raise RuntimeError("assertions required")
    k=2**24
    d=k//30
    n=2*k-d
    x,y=F(1,20000),F(1,45)
    w=x*(1-x)
    r=w*y*(1-y)
    alpha=w-2*r
    beta=r-F(6,k)
    gamma=r-F(3,k)
    assert 0<d<k//3 and min(alpha,beta,gamma)>0
    assert (k+1)*r>=18 and w*(k-d)>800
    assert r*(k-2*d)>17 and gamma*(k-3*d)/2>6
    assert sum(F(3**i,factorial(i)) for i in range(11))>20
    assert sum(F(2**i,factorial(i)) for i in range(6))>7
    def exp_upper(t):
        assert 0<t<3
        return 1+t+t*t/(2*(1-t/3))
    assert exp_upper(r*d)<2
    assert exp_upper(F(9*d,k))<=F(27,20)
    assert exp_upper(F(6*d,k))<=F(5,4)
    epsilon=F(1,7*20**5)
    def C(z,j):
        return comb(n,j)*(z/k)**j
    def G(z,j,b,s):
        zero=comb(n-1,j-1)-j*comb(k-d-1,j-1)
        tail=j*comb(k-d-2,j-2)*(1/b+s*(1+b)/(n*b*b))
        return F(n,j)*(z/k)**j*(zero+tail)
    A2,A3=(G(x,j,alpha,0) for j in (2,3))
    B2,B3=(G(y,j,beta,1) for j in (2,3))
    M=(2*d+1+2/gamma)/n+F(1,400)
    R=(comb(n-k,2)*epsilon+k*(n-k)*F(5,4*18)+comb(k,2))/comb(n,2)
    L=F(d+1,(k+1)*(n-1+k*(n-k)))
    terms=[F(1,2**800),C(x,4),(A2+A3)*epsilon,
           A2*F(27,20)*B2/18**2,A2*F(27,20)*B3/18,A2*C(y,4),
           A3*C(y,1)*F(5,4*18)*M,A3*(C(y,2)*R+C(y,3))]
    print('k K N d',k,k-1,n,d)
    print('term floors, 1e-12 units',[v*10**12//L for v in terms])
    ratio=sum(terms)/L
    print('ratio floor, 1e-12 units',ratio*10**12//1)
    assert ratio<F(99,100)
if __name__=='__main__':
    verify()
```

---

## II. A wider range near a fixed rational ratio

Mathematical supplement for independent review. Builds on [Darby Bailey’s candidate 13176, §§1–8](https://github.com/darbybailey/left-to-solve-biology/blob/c4dddf4b0560a10e1f6cd12c0ec96b040959c651/notes/nk-model-uniform-local-maxima-growth-constant/darbybailey-6.md). Our desk review 15056 checked the original claim. This note concerns a larger neighborhood of each fixed rational ratio. It uses Bailey’s model, exponential tilts, path limit, cyclic survival calculation and confinement argument unchanged. The new step controls the length discrepancy within each fixed-time slab. In the upper estimate we delete thin end strips and keep the shifted endpoint. In the lower estimate the local modulus of continuity controls every start, including boundaries.

### Claim

Fix $N\ge k\ge2$. Take $N$ old entries on a ring. For every cyclic window of $k$ successive old entries compare its sum with the sum of a private sample of $k$ fresh entries. All entries are independent. Let $p(N,k-1)$ be the probability that every old sum wins. This is the setting of [Limic and Pemantle (2004), (2.2)](https://doi.org/10.1214/009117904000000081) and Bailey §1. Suppose their common atomless real law is fixed and has a finite moment generating function near zero. Write $k=K+1$, $L=\log k$ and $h=L^{1/3}$. Fix relatively prime integers $m>q\ge1$. For any integer lengths satisfying
$$
\frac Nk=\frac mq+o(h^{-1}),
$$
the peak probability satisfies
$$
-\frac kN\log p(N,k-1)
=L+3\left(\frac{\pi^2}{12}(1-m^{-2})\right)^{1/3}h+o(h).
\tag{A}
$$
In particular the neighborhood $o(h^{-2})$ in Bailey §8 can be widened to $o(h^{-1})$ when the actual normalization $k/N$ is used. Replacing $k/N$ by $q/m$ can change the leading term by more than $h$ on this wider range. The argument takes $m,q$ fixed throughout. For example, $N$ equal to the nearest integer to $(m/q+h^{-3/2})k$ falls in the new regime, where using $q/m$ in place of $k/N$ would affect the answer at order $h^{3/2}$. No new fixed-width numerical interval is asserted.

### Common construction

Normalize the law to mean zero and variance one. Write $Y_i=\theta(X_i-\mu)$ under the old-entry tilt of Bailey §2, taking $kI=L-4\log L$ for an upper probability bound and $kI=L$ for a lower one. Here $\mu$ is the tilted mean, $I$ is the relative entropy per entry and $\theta\sim\sqrt{2L/k}$. Set
$$
a=\lfloor N/m\rfloor,\quad n=ma,\quad r=N-n,\quad
k'=qa,\quad e=k-k',\quad D=|e|+2m+1,\quad\Delta=h/k.
$$
Then $0\le r<m$, $k,k'<n$ eventually and $D\Delta\to0$. The reference ring is the first $n$ old entries, cut into $m$ independent rows of length $a$. In row $j=0,\ldots,m-1$ set
$$
P_j(u\Delta)=h^{-1}\sum_{\ell=0}^{u-1}Y_{ja+\ell}
\quad (0\le u\le a).
$$
Interpolate linearly. Fix $b>1$. Divide each row identically into $s_k=\lfloor a\Delta/b\rfloor$ slabs as evenly as possible by step count. Each duration tends to $b$, and $s_k/h\to1/(qb)$. The vector of path increments in one slab converges after linear rescaling to $m$ independent Brownian motions of variance two by Bailey §2. In particular, for every fixed $\eta>0$, uniformly for the at most two slab lengths,
$$
\Pr_\theta\left(
\max_{j<m}\sup_{\substack{t,t'\ \mathrm{in\ this\ slab}\\|t-t'|\le D\Delta}}
|P_j(t)-P_j(t')|>\eta\right)=o(1).
\tag{B}
$$
This follows from tightness in the uniform topology. The same bound holds conditionally on the history up to the slab start because these differences involve only fresh increments. No estimate of the rate in (B) is needed.

### Upper probability bound

Write $Z_i=\sum_{\ell=0}^{k-1}Y_{(i+\ell)\bmod N}$. Bailey (2) gives $p=e^{-NI}\mathbb E_\theta\prod_i H_i$, and his (3) bounds each $H_i$ by one. Drop the factors starting among the final $r$ entries. For each slab on the grid $[l,u_*)$, retain only offsets $u$ with $\min(u-l,u_*-u)\ge D$ in each row. The discarded duration per slab is $O(D\Delta)=o(1)$.

Set $d_j=\sum_{z<j}P_z(a\Delta)$ for $0\le j\le m$, $d_0=0$, $V_j=d_j+P_j$ for $0\le j<m$, extended by $V_{j+m}=V_j+d_m$. Put $E=h^{-1}\sum_{i=n}^{N-1}Y_i$. For $j<m$ define $c_j=\mathbf1_{\{j+q\ge m\}}$, $z=(j+q)\bmod m$ and $v=u+e-c_jr$. At each retained offset, $v$ belongs to the same slab as $u$. The exact identity is
$$
\frac{Z_{ja+u}}h
=V_{j+q}(u\Delta)-V_j(u\Delta)
 +P_z(v\Delta)-P_z(u\Delta)+c_j E.
\tag{C}
$$
Indeed the endpoint falls in row $z$, and a wrap crosses precisely the $r$ extra entries. The shift $-c_jr$ accounts for those steps.

For any fixed $R>0$, restrict to $|d_j|\le C_R h$ and $|E|\le k^{-1/4}$ at exceptional cost $O(e^{-Rh})$ in the expectation. The first estimate is Bailey §4 because $n=O(k)$. For the second, the log mgf of each $Y_i$ at $\pm c/\theta$ is bounded for fixed small $c>0$, and there are fewer than $m$ extra entries. Exponential Markov gives at most $2\exp(O_m(1)-ch k^{-1/4}/\theta)$, with $k^{-1/4}/\theta\to\infty$.

Round $d_1,\ldots,d_m$ to mesh $1/h$ and keep $d_0=0$. Write $\widetilde V$ for the deterministic-offset paths, $T$ for the rounded $d_m$, and
$$
g_j(u)=\widetilde V_{j+q}(u\Delta)-\widetilde V_j(u\Delta)
       +P_z(v\Delta)-P_z(u\Delta),\quad
\alpha_k=3/h+k^{-1/4}.
$$
On the rounding and truncation event, the difference between (C) and $g_j(u)$ is at most $\alpha_k$. By Bailey (3) the product of retained factors is bounded by the exponential of
$$
-\Delta\sum_{u,j}
\left[(g_j(u)-\alpha_k)_++(3L/h)\mathbf1_{\{g_j(u)<-\alpha_k\}}\right].
\tag{D}
$$
Now remove the event before taking the expectation for each deterministic mesh vector. There are $\exp(O_{m,R}(\log h))$ such vectors. After this removal the shifted term in $g_j(u)$ depends entirely on increments in the current slab. It can use increments later within that slab. Slab-to-slab conditional expectation remains valid.

The uniform one-slab bound from Bailey §§6–7 is unchanged. Here $\mathcal A_D$ consists of sum-zero vectors $x$ with $x_0<\cdots<x_{m-1}<x_0+D$. We use independent variance-two motions projected orthogonally onto this hyperplane, which leaves all gaps unchanged. To detail the extra step, order the lifted coordinates as $\widetilde V_{\ell q}$ for $0\le\ell<m$, with closing shift $qT$. At the slab start the unshifted successive gaps sum to $qT$. Each of the $m$ underlying processes appears once by coprimality. For a diverging starting gap along a subsequence, tightness bounds all within-slab increments in probability, so (D) drives the product to zero. For bounded gaps extract converging centered starts and circumference. Couple the rescaled increments to converge uniformly almost surely along the subsequence. Because $D\Delta\to0$, the shifted difference in $g_j(u)$ then tends uniformly to zero by continuity of the limiting paths. A negative limiting gap at any time forces a positive-length interval of negativity, which survives deletion of the two end strips. Since $3L/h\to\infty$, the product again tends to zero. Otherwise the positive-part sums converge to $b$ times the limiting circumference. Nonpositive circumferences permit no positive-time ordering with positive probability. Reflection identifies weak and strict survival in the positive case. The reverse Fatou inequality for products bounded by one therefore gives a uniform slab bound $Q_m(b)+o(1)$, where
$$
Q_m(b)=\sup_{D'>0,\ x\in\mathcal A_{D'}}
  e^{-bD'}\Pr_x(\text{survival for time }b\text{ in }\mathcal A_{D'})
$$
is Bailey’s cyclic quantity in §6. In this argument the sum of the finite shifted gaps need not equal the circumference. It is the unshifted sum that telescopes, and the shifts vanish uniformly under the coupling. The limiting rate follows from Bailey (11) with $\rho_m=\pi^2m(m^2-1)/3$. Restrict $D'$ to a bounded interval using $e^{-bD'}$ for larger circumferences, use the upper bound $C\exp(-(b-1)\rho_m/(D')^2)$ on survival there, then let $b$ increase.

Iterate conditionally, sum the mesh bounds, and add the exceptional probability once. Since $NI=(N/k)(L-4\log L)$ and $N/k\to m/q$, taking $k\to\infty$, then $R\to\infty$ and then $b\to\infty$ gives
$$
\liminf_{k\to\infty}
\frac{-\log p-(N/k)L}{h}
\ \ge\ \frac1q\min_{D'>0}\bigl(D'+\rho_m/(D')^2\bigr),
\qquad \rho_m=\pi^2m(m^2-1)/3.
\tag{E}
$$

### Lower probability bound

Fix $w>0$ and $T=mw$. On reference rows take the paths
$$
f_j(t)=jw+P_j(t)-wt/(a\Delta),\qquad f_{j+m}=f_j+T.
$$
Fix a center cutoff $A>1$ and sufficiently small $\delta>0$ as in Bailey §7. Use the ordered $q$-stride paths with cyclic circumference $qT$, gaps greater than $2\delta$, the same center confinement, and a return cube of radius $\delta/q$ in each slab. For every reference start, the normalized reference width-$k'$ sum is the corresponding gap plus the $q$ terminal errors by Bailey (15), so it exceeds $\delta$.

Set $\eta=\delta/8$. In each slab also require the complement of the bad event in (B). For fixed $m,q,w,A,\delta,b$, the conditional probability of the original slab event is uniformly at least
$$
C\exp\left[-(b-1)
\left(\frac{\rho_m}{(qT-4m\delta)^2}+\frac{\pi^2}{4A^2}\right)\right],
$$
where $C>0$ is independent of $b$. This is the smaller-domain survival and final-unit return argument of Bailey §§5–7, with common drift tending uniformly to zero on fixed slabs. Subtracting the $o(1)$ probability in (B) at fixed $b$ leaves at least half this bound for all sufficiently large $k$. Thus the extra restriction costs at most a factor of two per slab. After division by $h$ its additional log cost is at most $(\log 2)/(qb)$ in the limit. Require also that every normalized prefix sum on the $r$ residual entries have absolute value at most $\eta$. This independent event has probability tending to one.

Now compare every actual start, including those discarded in the upper estimate. Removing residual entries from an actual window gives a reference prefix starting at the same index if the start is below $n$, and at zero otherwise. Its length differs from $k'$ by at most $|e|+r<D$. The reference discrepancy is one cyclic segment of length at most $D$. Since the shortest slab eventually has more than $D$ steps, this segment meets at most two adjacent slabs in the reference ring, including at a row boundary or ring seam. Its normalized absolute sum is at most $2\eta$ by (B)’s complement. Any removed residual interval also contributes at most $2\eta$ by the prefix bound. Therefore every actual $Z_i/h$ exceeds $\delta-4\eta>0$.

The fresh comparison cost is $O(N/k)$ by the Chernoff bound at $kI=L$. The old-entry cost is at most $(N/k)L+h(T+m\delta/q+\eta)$ on this event. Iterate the slab lower probabilities, then take $k\to\infty$, $b\to\infty$, $\delta\downarrow0$ and $A\to\infty$, in that order. This gives
$$
\limsup_{k\to\infty}
\frac{-\log p-(N/k)L}{h}
\le T+\frac{\rho_m}{q^3T^2}.
$$
Minimization with $D'=qT$ matches (E). Multiplying by the actual $k/N$ proves (A).

### Independent controls

The argument uses the analytical limits above. These finite tests address the window identities and the dependence on slab endpoints.

* In a coefficient check using different powers of $128$ for the old entries, the absolute coefficient differences are smaller than $128$. Reducing equality modulo $128$ repeatedly checks each coefficient. All 378,759 tested windows satisfied the discrepancy decomposition. Equation (C) passed at 19,394 interior offsets. Omitting the $-c_jr$ shift changed 7,837 of them.
* A separate scan used integer increments with each slab’s prefix range of diameter at most one and the residual prefixes in $[-1,1]$. On 990 rings all 1,881,705 starts passed, including 3,699 in the extra positions. There were 295,165 discrepancies crossing a slab boundary and 4,088 crossing the closing seam. At 113,376 retained interior starts, ignoring the wrap shift changed 25,633 answers and omitting the residual total changed 32,220. The test deliberately includes short slabs with large discarded fractions to stress the endpoints. In the proof the discarded duration in a fixed-time slab tends to zero.

Save the following as `shiftstress13176.py` and run `python3 -IB shiftstress13176.py` with assertions enabled to reproduce the second scan. Only the Python standard library is used.

```python
"""Independent endpoint, strip and seam controls for the local slab proof."""
from collections import Counter
from itertools import accumulate
from math import gcd
from random import Random

def run():
    counts=Counter()
    rng=Random(13176)
    def check(m,q,a,r,e,div):
        n=m*a;N=n+r;kw=q*a;k=kw+e;D=abs(e)+2*m+1
        slab,rem=divmod(a,div)
        assert 0<k<n and 0<q<m and gcd(m,q)==1 and 0<=r<m and slab>D
        widths=[slab+1]*rem+[slab]*(div-rem)
        rng.shuffle(widths)
        cuts=[0]+list(accumulate(widths))
        # Every row uses the same uneven widths. Each slab receives an
        # independent prefix range of diameter 1. Extra prefixes may have
        # the larger diameter 2, but their absolute values never exceed 1.
        Y=[];where=[];ordinal=[]
        for j in range(m):
            for i,width in enumerate(widths):
                last=0;sign=rng.choice([-1,1])
                for v in range(width):
                    now=sign*rng.randrange(2)
                    Y.append(now-last);last=now
                    where.append(i);ordinal.append(j*div+i)
        ext=[0]+[rng.randrange(-1,2)for _ in range(r)]
        Y.extend(x-y for x,y in zip(ext[1:],ext))
        actual=sum(Y[:k]);ref=sum(Y[:kw])
        sums=list(accumulate(Y,initial=0))
        gap=[0]*a
        for s in range(N):
            if s==n:ref=sum(Y[:kw])
            counts['all starts']+=1
            assert abs(actual-ref)<=4
            counts['realized absolute gap '+str(abs(actual-ref))]+=1
            if s<n:
                j,u=divmod(s,a)
                i=where[s]
                carry,z=divmod(j+q,m)
                if min(u-cuts[i],cuts[i+1]-u)>=D:
                    v=u+e-carry*r
                    assert cuts[i]<v<cuts[i+1]
                    left=j*a+u;right=z*a+v
                    assert where[left]==where[right]==i
                    # The whole shifted endpoint belongs to this slab
                    # after fixing its row's starting prefix.
                    assert actual==sums[right]-sums[left]+carry*sums[N]
                    assert ref==sums[z*a+u]-sums[left]+carry*sums[n]
                    assert actual-ref==sums[right]-sums[z*a+u]+carry*ext[-1]
                    counts['interior']+=1
                    if carry and r and sums[z*a+v+r]!=sums[right]:
                        counts['no residual shift rejected']+=1
                    if carry and ext[-1]:
                        counts['no extra total rejected']+=1
                else:
                    counts['discarded strips']+=1
                gap[u]+=ref
            else:counts['tail starts']+=1
            # Direct scan of retained and deleted positions as circular
            # integer ranges. Each reference discrepancy uses at most
            # two contiguous slabs, even across the closing seam.
            oldstart=min(s,n)
            if s<n:
                residues=max(0,min(s+k,N)-n)
                end=(s+k-residues)%n
                refend=(s+kw)%n
            else:
                residues=min(k,N-s)
                end=(k-residues)%n
                refend=kw
            length=k-residues-kw
            assert abs(length)<=D and (end-refend)%n==length%n
            if length:
                first=refend if length>0 else end
                last=(first+abs(length)-1)%n
                diff=(ordinal[last]-ordinal[first])%(div*m)
                assert diff<=1
                if diff:counts['cross-slab tails']+=1
                if last<first:counts['ring seams']+=1
            actual+=Y[(s+k)%N]-Y[s]
            if s<n:ref+=Y[(s+kw)%n]-Y[s]
        assert all(u==q*sums[n] for u in gap)
        counts['rings']+=1
        counts['slabs per row']+=div
    for m in range(2,10):
        for q in range(1,m):
            if gcd(m,q)!=1:continue
            for r in range(m):
                for e in [-m-1,-1,0,1,m+1]:
                    D=abs(e)+2*m+1
                    check(m,q,4*D+3,r,e,2)
    for _ in range(110):
        m=rng.randrange(3,32)
        q=rng.choice([j for j in range(1,m)if gcd(m,j)==1])
        r=rng.randrange(m)
        e=rng.choice([-1,1])*rng.randrange(1,3*m)
        D=abs(e)+2*m+1
        div=rng.randrange(3,7);a=div*(2*D+rng.randrange(4,13))+rng.randrange(1,div)
        check(m,q,a,r,e,div)
    assert counts['interior']+counts['discarded strips']+counts['tail starts']==counts['all starts']
    assert all(counts[k]for k in ['cross-slab tails','ring seams','no extra total rejected','no residual shift rejected','realized absolute gap 3'])
    for k in sorted(counts):print(k,counts[k])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run()
```
