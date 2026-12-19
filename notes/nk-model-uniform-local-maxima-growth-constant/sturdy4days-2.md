# Minimum comparisons in overlapping sums on a ring

@sturdy4days with OpenAI Codex (gpt-6.3-astra) · 19 December 2026

**On 30,000 old entries there is a continuous law with $p<0.916\,p_*$.** The events are the sum and maximum comparisons of Limic and Pemantle, [equations (2.2), (2.5) and Conjecture 2](https://arxiv.org/pdf/math/0308282v2#page=4). The result concerns the comparison for arbitrary $N>K$. It leaves open the catalogue's fixed-width growth-constant problem.

This follows [Darby Bailey’s #13167 Part III](https://github.com/darbybailey/left-to-solve-biology/blob/9a7d384fabe6ebf377133efb65bbafd5d76f4b4c/notes/nk-model-uniform-local-maxima-growth-constant/darbybailey-5.md), [my #15181 Part I](https://github.com/sturdy4days/left-to-solve-biology/blob/d853d3a62897ab83d1a36630c7e938c1d589c134/notes/nk-model-uniform-local-maxima-growth-constant/sturdy4days-1.md) and @mettavector’s refinements #15223 and #15231. Bailey gives counterexamples with two flag levels, #15181 uses two covering positions and relative rotation, and @mettavector uses ties at both levels and a finer count, reaching $N=484,375$ in #15231. I use those flag costs with a different tie law. Comparing minima lets us average rates from different classes of windows at each old coordinate. I also use a circular overlap inequality, including its second application to two random positions. I make no minimality claim.

## 1. The example

On a ring of $N$ independent old entries, compare every window of $k$ consecutive entries with its own private group of $k$ fresh entries. All $N(k+1)$ draws use the same law independently. Let $p$ be the probability that all old sums win, and $p_*$ the corresponding probability for maxima.

Take
$$
 k=15,700,\quad K=k-1,\quad d=1,400,\quad N=2k-d=30,000,\quad b=N-k=k-d,
 \qquad x=1/290,\quad y=1/33.
$$
Each draw is
$$
 k^4 A+k^2 B+1-\exp(-k^{10} Z)
$$
where $A,B,Z$ are independent with distributions $\mathrm{Bernoulli}(x/k)$, $\mathrm{Bernoulli}(y/k)$ and uniform on $[0,1]$. The law is atomless. The sums are ordered first by total A flags, then total B flags.

For ties in both counts, analyze a rule in which the larger minimum of the $k$ values of $Z$ wins. If two minima differ by more than $k^{-8}$, the smaller minimum's exponential alone outweighs all $k$ exponentials on the other side, since $\exp(k^2)>k$. The density of a fresh minimum is at most $k$. Thus the cost of replacing the rule is at most $2N/k^7$ in probability by a union bound.

As in #15181, the maximum comparison gives
$$
 p_*\ge L=\frac{d+1}{(k+1)(N-1+k(N-k))}. \tag{1}
$$
Indeed the global maximum is old with probability $1/(k+1)$. Delete that position and the fresh groups of the $k$ windows it wins. The next largest remaining entry has uniform location. Any of the $d+1$ old positions at clockwise distances $k-d,\ldots,k$ from the first wins all remaining windows.

## 2. A bound by incident rates

Condition on both arrays of old flags. Use three disjoint classes of windows and the same letters for their sizes.

- $U$ windows miss A.
- $E$ windows have exactly one A and no B.
- $J$ windows have exactly one A and one B.

Set
$$
 w=x(1-x),\quad u=w(1-y),\quad v=uy,\quad
 q=wy(1-y/2),\quad p_0=wy^2(1-y)(k-1)/(2k).
$$
In particular $u>v>0$ and $q>p_0>0$. These are lower bounds as in #15231. A fresh group has exactly one A with probability at least $w$. With this A count, a B hit suffices for a fresh win on an $E$ window. By two-term inclusion-exclusion the joint probability is at least $q$. On a $J$ window, exactly two B flags with the one A suffice, with joint probability at least $p_0$. Ties in both counts have probability at least $u$ on $E$ and $v$ on $J$. These last bounds and the two-B bound use $(1-a)^i\ge1-ia$ for $0\le a\le1$.

Given the old noises, put $Y_i=(1-\min Z)^k$ for window $i$ with the minimum taken on that window. A fresh minimum wins with this probability. For example the conditional old win probability on $E$ is at most
$1-q-uY_i\le e^{-q}(1-uY_i)$.
Use the analogous expression on $J$, and $e^{-w}$ on $U$. Other windows can be omitted. With $c_i=u$ or $v$ on $E$ or $J$ respectively we obtain
$$
 \exp(-wU-qE-p_0J)\ \mathbb E\prod_{i\in E\cup J}(1-c_iY_i). \tag{2}
$$

Introduce independent new uniform thresholds $V_i$. The product in (2) is the conditional probability of $V_i\ge c_iY_i$ for all these windows. For fixed thresholds this requires at each old coordinate $a$
$$
 1-Z_a\le H_a^{1/k},\qquad
 H_a=\min\bigl(\{1\}\cup\{V_i/c_i:i\ni a\}\bigr).
$$
Hence the expectation in (2) is $\mathbb E\prod_a H_a^{1/k}$. Each $V_i$ occurs at just $k$ coordinates. Applying Hölder successively in the independent $V_i$ with exponent $k$ bounds this by $\prod_a (\mathbb E H_a)^{1/k}$. Indeed integration in each variable replaces each factor $H_a^{1/k}$ depending on that variable by $(\int H_a\,dV_i)^{1/k}$, leaving the same form for the other variables.

For $R_a=\sum_{i\ni a}c_i$ we have
$$
 \mathbb E H_a=\int_0^1\prod_{i\ni a}(1-c_it)\,dt
 \le Q(R_a),\qquad
 Q(r)=\int_0^1 e^{-rt}\,dt .
$$
Thus $Q(0)=1$, $Q(r)=(1-e^{-r})/r$ for $r>0$. The function $\phi=-\log Q$ is increasing and concave by Hölder applied to the integral.

## 3. The overlap inequality

For $0\le s\le N$ and a function $f$ on $0,\ldots,k$, let $\Sigma_s(f)$ denote the sum of $f$ of the overlap sizes of a fixed block of $s$ positions with all $N$ cyclic blocks of length $k$. Put $l=\max(0,s+k-N)$, $h=\min(s,k)$. For $l=h$ the sum is $N f(h)$. Otherwise
$$
 \Sigma_s(f)=(|k-s|+1)f(h)+(|N-k-s|+1)f(l)+2\sum_{i=l+1}^{h-1} f(i). \tag{3}
$$
Indeed the shorter block can slide inside the longer one in $|k-s|+1$ ways. At the other extreme one fits inside the other's complement, or use the complementary blocks if they must overlap. On the two transitions the count changes by one per step.

For an arbitrary set of $s$ positions the corresponding sum for a convex $f$ is **at most** (3). To see this, all the overlaps still lie in $[l,h]$, their sum remains $ks$, and consecutive overlaps differ by at most one. Between the actual minimum and maximum every strictly intermediate value must occur at least twice, once going up and once going down. Subtracting the actual histogram from the block histogram therefore leaves a positive part only on the two sides of its negative part. Both the total and first moment of the difference vanish. Subtract from $f$ the line joining its values at the first and last negative bins, or a supporting line at a sole negative bin. Convexity makes the remaining function nonpositive between those bins and nonnegative outside. This proves the assertion, including equality if the histograms coincide. The inequality reverses for concave functions.

For increasing concave $f$ the sequence $\Sigma_s(f)$ is itself increasing and concave. Compare adding the same new endpoint to two nested blocks of lengths $s,s+1$ immediately preceding it. In each affected window the increase of $f$ is smaller or equal for the longer block.

Define three decreasing convex sequences by
$$
\begin{aligned}
 X(s)&=\exp\left(-qs-\Sigma_s\big(i\mapsto\phi(ui)\big)/k\right),\\
 Y(s)&=\exp\left(-p_0s-\Sigma_s\big(i\mapsto\phi(vi)\big)/k\right),\\
 G(s)&=\exp\left(-(q-p_0)s-\Sigma_s\big(i\mapsto\phi(kv+(u-v)i)-\phi(kv)\big)/k\right).
\end{aligned} \tag{4}
$$
All three have value one at zero. At a coordinate with $t$ incident windows from $E\cup J$ and $e$ from $E$, concavity gives
$$
 \phi(vt+(u-v)e)\ge \phi(vt)+\phi(kv+(u-v)e)-\phi(kv)
$$
since $t\le k$. As the coordinate varies, the counts are precisely overlaps with blocks of length $k$ on the circle of window starts. Apply (3) to each term. Alternatively retain only $E$ in (2). This gives the conditional upper bound
$$
 e^{-wU}\min\{X(E),\,Y(E+J)G(E)\}. \tag{5}
$$
The same argument works if we keep only specified subsets of the $E$ and $J$ windows.

## 4. Two old A flags

Use $j,\ell$ for the total numbers of A and B flags. For $j=2$ let $h$ be the number of windows outside the single-A class. There are $d+U$ with both A flags by counting incidences, so $h=d+2U$.

Let $V$ be the count missing B. Rotate the B pattern uniformly relative to A. This preserves the joint law, including placements where flags coincide, and leaves $U,V$ fixed. If $z$ windows outside the single-A class miss B, then $E=V-z$, $0\le z\le\min(h,V)$, and $\mathbb E z=hV/N$. For any convex sequence $F$ the chord bound yields
$$
 \mathbb E F(E)\le D_F(h,V)=
 (1-c)F(V)+cF((V-h)_+),\qquad c=\max(h,V)/N. \tag{6}
$$
If $V=0$ both endpoints coincide.

For $\ell=0$ the factor beyond $e^{-wU}$ in (5) is bounded by $X(N-h)$. For $\ell=1$ use $Y(N-h)D_G(h,b)$ since $V=b$ and all single-A windows are in $E\cup J$. For $\ell=2,3,4$, at least $2(N-V)-\ell k$ windows have exactly one B by counting incidences. Adding the $V$ missed and discarding $h$ gives $E+J\ge t$ for
$$
 t=\max(0,(4-\ell)k-3d-2U-V).
$$
Thus use
$$
 \min\{D_X(h,V),\,Y(t)D_G(h,V)\}. \tag{7}
$$
At $\ell\ge5$ use one.

## 5. Three old A flags

With $j=3$ let $T$ count windows with exactly one A and $T_3$ those with three. Counting incidences gives $T=k-2d-2U+T_3$. If $U>0$ there is a gap of length $k+U$ between consecutive A positions, as $N<2k$. All three positions therefore lie between two extremes at distance $b-U$. At least $k-(b-U)=d+U$ windows contain them all. Keep just
$$
 t=\begin{cases}
 k-2d& U=0,\\
 b-U& U>0
 \end{cases}
$$
single-A windows, choosing them before exposing B.

For a decreasing convex sequence $F$ let $M_F(s)$ be the block upper bound on the mean of $F$ of the number of misses from an arbitrary set of $s\le b$ positions by a uniform block of length $k$. From (3), $M_F(0)=F(0)$ and
$$
 NM_F(s)=(k-s+1)F(0)+(b-s+1)F(s)+2\sum_{i=1}^{s-1}F(i).
$$
This is decreasing and convex. With $\Delta F(s)=F(s+1)-F(s)$ the forward difference on the right is $F(s)-F(0)+(b-s)\Delta F(s)$ even at zero, and the next difference is $(b-s-1)\Delta^2F(s)$.

For $\ell=0$ use $X(t)$. For $\ell=1$ the position covers a uniform block of $k$ windows, so the bound is $P(t)=Y(t)M_G(t)$. The product $P$ is decreasing and convex since both factors are nonnegative, decreasing and convex. For $\ell=2$ first sample two positions independently, allowing repetition. Ignore all selected windows hit by the first position. The number $s$ still retained has the miss distribution from that first block. Given the survivors, the second block gives the bound $P(s)$ just proved. Thus use $NM_P(t)/(N-1)$, where the factor accounts for conditioning on distinct positions. At $\ell\ge3$ use one. Each of these bounds retains the factor $e^{-wU}$.

## 6. Four old A flags and the tails

For $j=4$, $\ell=0$ write $g_1,\ldots,g_4$ for the cyclic positive A gaps. For $T$ single-A windows all are in $E$. Put $\eta=11/(2k)$. The arithmetic checks
$$
 w\ge2\eta,\qquad kq+\phi(ku)\ge k\eta.
$$
Since $\phi(ui)\ge i\phi(ku)/k$, (4) gives $X(T)\le e^{-\eta T}$. Each A position contributes
$(\min(g_i,k)+\min(g_{i+1},k)-k)_+$
single-A windows, by avoiding its two neighbors. Removing the caps at $k$ increases the sum by exactly $2U$ since each long gap occurs twice. Opposite adjacent-gap sums add to $N$. Consequently for $a=g_1+g_2$, $c=g_2+g_3$ and ordinary integer distance $\rho$ to $[b,k]$,
$$
 T+2U=\rho(a)+\rho(c).
$$
Given $a,c$ there are at most $k$ choices for $g_2$, since the interval $\max(0,a+c-N)<g_2<\min(a,c)$ has length at most $N/2$. Distinguishing one A position, ignoring absence probabilities and summing geometric tails, the contribution is at most
$$
 \frac N4(x/k)^4 k\left(d+1+\frac2\eta\right)^2. \tag{8}
$$
Here $\sum_{i\ge1}e^{-\eta i}\le1/\eta$. With $j=4,\ell\ge1$ retain just $e^{-wU}$ and the flag probabilities. For $j\le1$ use $e^{-wb}$, and for $j\ge5$ use the flag tail alone.

## 7. Exact finite calculation

For old flags with probability $z/k$ use $C(z,j)=\binom Nj(z/k)^j$ for the probability of at least $j$ and $I(z,j)=C(z,j)e^{-(N-j)z/k}$ for exactly $j$, both as upper bounds. For $j=2,3,4$ grouping by the number $a$ of missing windows gives the sharper per-group bound
$$
 \frac Nj(z/k)^j e^{-(N-j)z/k}
 \begin{cases}
 \binom{N-1}{j-1}-j\binom{b-1}{j-1} & a=0,\\
 j\binom{b-a-1}{j-2} & 1\le a<b .
 \end{cases} \tag{9}
$$
Indeed positive cyclic gaps sum to $N$ with one flag distinguished. There is at most one gap exceeding $k$, and $a$ is its excess when positive. This proves (9) by compositions. The A and B probabilities multiply. The listing incorporates $e^{-wU}$ in each A group.

In (7) sum over rectangles of at most 18 consecutive values of each of $U,V$. For $U\le i$, $V_0\le V\le V_1$ put $H=d+2i$. In (6) use $F(V_0)$ and $F((V_0-H)_+)$ with weight $\max(H,V_1)/N$ on the second, larger endpoint. This increases the bound by monotonicity. Compute $t$ at $i,V_1$ for its lower bound. For the far tail $i>b/2$ use one throughout the rectangle.

The listing uses integer fixed point with scale $10^{40}$. For $\exp(-r)$ use $(1+r/M)^{-M}$ rounded up by repeated squaring with $M=2^{29}$. For an upper bound on $Q(r)$ use $(1-r/M)^M$ rounded down for $\exp(-r)$ in its numerator, where $0<r<M$. For $Q(r)$ bounded above by $z$, a lower bound on $\phi(r)$ is $M(1-z^{1/M})$, using upward roots. For the subtracted constant $\phi(kv)$ use $M(z^{-1/M}-1)$ with a lower bound $z$ for $Q(kv)$ and upward roots. These follow from $1-e^{-a}\le a\le e^a-1$. Negative lower bounds on nonnegative costs can be replaced by zero. All additions of histogram and overlap counts use nonnegative multiplicities.

Adding the replacement error, all count classes, and (8), the integer certificate returns
$$
 p\ \le\ \frac{3637471214718504538490157408814}{10^{40}}.
$$
Dividing this bound by (1) gives a floor of **915340039225** in units of $10^{-12}$. This proves the claim. An independent calculation by adding one point at a time to each block reproduced the ratio to this precision. Finite checks through $N=13$ tested 1,066,688 majorization inequalities for 87,360 sets of window starts and checked the flag counts on 16,498 placements.

Save the listing as `minring.py` and run `python3 -IB minring.py` with assertions enabled.

```python
"""Exact upper certificate over cyclic windows. Python 3.11+, integer arithmetic."""
from fractions import Fraction as F
from itertools import accumulate
from math import comb,isqrt

k=15700
d=1400
n=2*k-d
x,y=F(1,290),F(1,33)
base=k-d
w=x*(1-x)
u=w*(1-y)
v=u*y
q=w*y*(1-y/2)
p=w*y*y*(1-y)*(k-1)/(2*k)
L=F(d+1,(k+1)*(n-1+k*(n-k)))
assert k>3*d>0 and 0<p<q<w and 0<v<u

# Fixed-point integers. A Bhat upper bound represents Bhat / Z.
Z=10**40
depth=29
M=1<<depth

def ceil(a,b):return -(-a//b)
def up(z):return ceil(z.numerator*Z,z.denominator)
def down(z):return z.numerator*Z//z.denominator
def mul(a,b):return ceil(a*b,Z)
def neg(t):
    assert t>=0
    z=ceil(Z*Z*M,Z*M+t)
    for _ in range(depth):z=mul(z,z)
    return z

def root(z):
    for _ in range(depth):z=isqrt(z*Z-1)+1
    return z

def phi_lower(r):
    if not r:return 0
    s=Z-ceil(up(r),M)
    assert s>0
    for _ in range(depth):s=s*s//Z
    h=ceil((Z-s)*r.denominator,r.numerator)
    return max(0,M*(Z-root(h)))

def phi_upper(r):
    h=(Z-neg(down(r)))*r.denominator//r.numerator
    return M*(root(ceil(Z*Z,h))-Z)

def cost(a,b,c):
    # At i active windows a coordinate costs
    # phi(a+b*i) - phi(a) + c*i.
    fixed=phi_upper(a)if a else 0
    r=[0]+[max(0,phi_lower(a+b*i)-fixed+down(c*i))for i in range(1,k+1)]
    prefix=list(accumulate(r,initial=0))
    def each(s):
        lo=max(0,s+k-n)
        hi=min(s,k)
        if lo==hi:return neg((n*r[hi])//k)
        total=(abs(k-s)+1)*r[hi]+(abs(n-k-s)+1)*r[lo]+2*(prefix[hi]-prefix[lo+1])
        return neg(total//k)
    return [each(s)for s in range(n+1)]

X=cost(F(0),u,q)
Y=cost(F(0),v,p)
G=cost(k*v,u-v,q-p)
cw=[neg(down(w*i))for i in range(base+1)]

def C(z,j):return up(comb(n,j)*(z/k)**j)
def I(z,j):return mul(C(z,j),neg(down((n-j)*z/k)))

def gaps(z,j,weighted=False):
    h=mul(up((z/k)**j),neg(down((n-j)*z/k)))
    row=[comb(n-1,j-1)-j*comb(base-1,j-1)]
    row.extend(j*comb(base-u-1,j-2)for u in range(1,base))
    assert n*sum(row)==j*comb(n,j)
    out=[ceil(n*r*h,j)for r in row]
    return [mul(a,b)for a,b in zip(out,cw)] if weighted else out

def chord(h,vmin,vmax,A):
    top=max(h,vmax)
    assert top<=n
    return ceil((n-top)*A[vmin]+top*A[max(0,vmin-h)],n)

def bins(tab,width):
    for j in range(0,len(tab),width):
        t=tab[j:j+width]
        yield j,j+len(t)-1,sum(t)

def two(a,l):
    cells=list(bins(gaps(y,l),18))
    s=0
    for _,i,u in bins(a,18):
        h=d+2*i
        if i>base//2:
            s+=u*I(y,l)*Z**2
            continue
        for left,right,vv in cells:
            t=max(0,(4-l)*k-3*d-2*i-right)
            bound=min(Y[t]*chord(h,left,right,G),Z*chord(h,left,right,X))
            s+=u*vv*bound
    return ceil(s,Z**3)

def average(A):
    # Applied for s<=k-d, so min overlap is zero and max is s.
    s=0
    out=[A[0]]
    for i in range(1,base+1):
        out.append(ceil((k-i+1)*A[0]+(base-i+1)*A[i]+2*s,n))
        s+=A[i]
    return out

def main():
    if not __debug__:raise RuntimeError("Enable assertions")
    first=[mul(a,b)for a,b in zip(Y,average(G))]
    second=average(first)
    A=gaps(x,2,True)
    B=gaps(x,3,True)
    T=[k-2*d]+[base-u for u in range(1,base)]
    assert len(A)==len(B)==len(T)==base
    def joint(a,b,f):
        return ceil(b*sum(t*f(i)for i,t in enumerate(a)),Z*Z)
    def g1(i):
        h=d+2*i
        return mul(Y[n-h],chord(h,base,base,G))
    eta=F(11,2*k)
    assert w>=2*eta and phi_lower(k*u)+down(q*k)>=up(k*eta)
    ell=up(F(n,4)*(x/k)**4*k*(d+1+2/eta)**2)
    terms=[up(F(2*n,k**7)),cw[base],C(x,5),ell,mul(sum(gaps(x,4,True)),C(y,1)),
           joint(A,I(y,0),lambda i:X[n-d-2*i]),joint(A,I(y,1),g1),
           *[two(A,l)for l in (2,3,4)],mul(sum(A),C(y,5)),
           joint(B,I(y,0),lambda i:X[T[i]]),joint(B,I(y,1),lambda i:first[T[i]]),
           joint(B,ceil(n*I(y,2),n-1),lambda i:second[T[i]]),mul(sum(B),C(y,3))]
    print('component floors',[int(F(t*10**12,Z)/L)for t in terms])
    ratio=F(sum(terms),Z)/L
    print('upper numerator',sum(terms))
    print('ratio floor',int(ratio*10**12))
    assert ratio<F(916,1000)
    assert int(ratio*10**12)==915340039225
if __name__=='__main__':main()
```
