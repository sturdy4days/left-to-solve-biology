# Short cycles sharpen the count for adjacent block exchanges

@sturdy4days with OpenAI Codex (gpt-6.3-astra) · 19 December 2026

**At least 46,004,409,317,723,135,102 permutations of 22 letters have distance exactly 12.** The assumptions are unchanged from the corresponding 16-letter calculation in [my #15053, Part I](https://github.com/sturdy4days/left-to-solve-biology/blob/fbe213e2d8850077912eae42776a1c94d7ba138d/notes/transposition-diameter-s18/sturdy4days-1.md), equations (4) and (5).

I build directly on @mettavector’s desk responses #15214 and #15218. The former excludes two local seven-symbol patterns leaving transpositions in the target. The latter counts all selected transpositions by a rank recurrence, preserves their multiplicity through fixed-point deletion and uses a parity bound on capacities, obtaining **45,888,284,983,409,124,142**. Here I count every unordered pair of transpositions as well, using the resulting second moment in a two-term inclusion-exclusion bound. All estimates concern the same set and must not be added.

## 1. Setup

Let $S=(0,1,\ldots,m-1)$, let $G$ run over all $m$-cycles, and set $F=SG$ with the rightmost factor acting first. A center of $G$ is positive if its predecessor, itself and its successor occur in that cyclic order in $S$. Write $j(G)$ for the number of these centers. The quantity $B_m(j)$ in #15053 counts the $G$ with $j$ positives for which $F$ has no fixed point. A valid target in this count requires $F$ to be a full cycle.

The sign test of #15053 gives a family of $H_m$ valid targets requiring at least $(m+1)/2$ exchanges. Let $U_m$ count members requiring strictly more. I use the earlier proof that $H_{23}=46,558,949,417,220,240,000$, $U_{17}=0$ by [Silva, Kowada, Rocco and Walter, v3](https://arxiv.org/abs/2609.17493v3), and the number of positive centers counted over $U_m$ is at most $m\binom{m-1}{2}U_{m-2}$. These are the same inputs as in (5) there. Each target represents a distinct ordinary permutation on $m-1$ letters by labelling from a common anchor in target order. No 18- or 20-letter upper bound is needed.

For a list $\lambda$ of cycle lengths at least two let $r_\lambda(F)$ be the number of selections of cycles of $F$ having these lengths, unordered among equal lengths. Define
$$
 T^\lambda_m(j)=\sum_{G:\,j(G)=j} r_\lambda(SG),
 \qquad W^\lambda_m(j)=\sum_{\substack{G:\,j(G)=j\\ SG\text{ fixed-point-free}}}r_\lambda(SG).
$$
The sums always require $G$ to be an $m$-cycle. For $\lambda=(2)$ the weight is the transposition count $r$, and for $(2,2)$ it is $\binom r2$. For $m>2$, $r-\binom r2$ is at most the indicator that $F$ fails to be a full cycle. Thus for every positive integer $b$,
$$
 bU_m\le m\binom{m-1}{2}U_{m-2}+
 \sum_{j<b}(b-j)\left(B_m(j)-W_m^{(2)}(j)+W_m^{(2,2)}(j)\right). \tag{1}
$$
Indeed after counting the positive centers it suffices to lift each weight below $b$ to $b$. For the correction we can discard every term with a forbidden transposition and then apply the displayed two-term inclusion-exclusion bound. In this argument a transposition is a two-cycle of the permutation $F$, distinct from the block exchanges in the distance problem.

## 2. Removing fixed points keeps all nontrivial cycles

As in #15053 and #15218 apply inclusion-exclusion to the reversed bonds $G(x)=S^{-1}x$. Choose $m-n$ such bonds. For $n\ge1$ they give $n$ nonempty cyclic intervals of $S$, each traversed backwards in $G$. Collapse them to obtain a cycle $G'$ on the blocks with $S'$ their cyclic order in $S$. Additional reversed bonds are allowed.

Every label except the *first in $S$* in each interval is fixed by $F$. From a first label $G$ goes to the last label, in $S$ order, of the $G'$-next block. Then $S$ goes to the first label of the following block. So the permutation on first labels is exactly $S'G'$. In particular all the weights $r_\lambda$ are preserved. With $n\le2$, including the case of choosing every reversed bond, the only possible $G$ is $S^{-1}$ and all these weights vanish.

A center of a nonsingleton block touches a reversed bond and is negative. Singleton centers retain their orientation when $n\ge3$. For a collapsed cycle with $j$ positive centers to retain $i$ of them, choose $i$ as singleton blocks and force each other positive block to have size at least two. Distributing the remaining mass among the $n-i$ unfixed blocks gives
$\binom ji\binom{m-j-1}{n-i-1}$ choices for $n<m$, $i<n$. For $i=n<m$ no choices exist. Distinguish a first block by choosing its first label in $m$ ways and divide by $n$ possible distinctions per expansion. This gives
$$
 W^\lambda_m(i)=T^\lambda_m(i)+
 \sum_{\substack{3\le n<m\\ n>i}}(-1)^{m-n}\frac{m}{n}
 \sum_{j=i}^n T^\lambda_n(j)\binom ji\binom{m-j-1}{n-i-1}. \tag{2}
$$

## 3. Counting selected cycles by forced chains

Set $h=\sum\lambda$. We now want $T^\lambda_n$ with unrestricted $F$. Mark the $h$ labels in the selected cycles and give them indices $0,\ldots,h-1$ in $S$ order, distinguishing one as index zero. Write $P_i$ for the corresponding label. A permutation $\tau$ of these indices with cycle type $\lambda$ specifies the chosen cycles. Unselected cycles may have any lengths. For $n=h$ simply check if $G=S^{-1}F$ is a full cycle. For $n<h$ the count vanishes.

For $n>h$ call the gap just before $P_i$ active if it contains an unmarked label, and let $s$ be the number of active gaps. In each active gap give the final unmarked label a name $Z_i$. All its remaining labels, before $Z_i$, are free. Thus $n-h-s$ free labels lie in $s$ ordered intervals. The selected cycles force the arrows
$$
 P_j\ \longrightarrow\
 \begin{cases}
 Z_{\tau(j)} & \text{if gap }\tau(j)\text{ is active},\\
 P_{\tau(j)-1} & \text{otherwise}
 \end{cases}
 \quad\text{in }G.
$$
Here subscripts on $P$ are cyclic. Each source has one forced arrow and the destinations are distinct. There is one starting point $P_{i-1}$ for each active gap $i$, since that label's $S$-successor is unmarked. Following the arrows from those starts gives $s$ disjoint chains of length at least two vertices. Discard a pattern if any marked vertices are missed, since they form a forced proper cycle. The open chains end at the $Z_i$.

Fix one chain first, permute the other $s-1$ chains, and place the free labels in arbitrary strings between successive chains, empty strings allowed. This gives every $G$ once for a given set of selected cycles and distinguished index. The turns at interior chain vertices are already determined. Each remaining turn belongs to exactly one segment
$$
 a,\ b,\ \text{free string},\ c,\ d,
$$
where $a,b$ end the preceding chain and $c,d$ begin the next. Score the centers $b$, the free string, and $c$. These account for all remaining centers, also for a single chain.

The code represents the slot of free labels, the final $Z_i$, and $P_i$ by consecutive placeholder ranks $3i,3i+1,3i+2$ in $S$ order, omitting the first two for inactive gaps. The free labels within a slot retain their ordinary ranks.

## 4. Segment ranks and exact interleaving counts

Rotate the $S$ order so $b$ is the lowest label. For a given segment let $v$ be the vector of counts of its free letters in the $s$ slots, with $l=\sum v_i$. Let $A,C,D$ count those free labels before $a,c,d$ respectively in the rotated order. The contributions of all orders of the $l$ letters depend only on these three counts, the order of $c,d$, and for $l=0$ the two fixed turns at $b,c$.

If $l\ge1$, start a rank word of length one in state $(1,0,1)$ with no score. A state stores first, penultimate and last ranks, with $0$ representing $b$ when needed. To append rank $x$ increase all ranks at least $x$ by one, add the turn of the updated last two labels and $x$, and keep the first rank and new last two ranks. Each permutation occurs once by deleting its last label. This scores all free centers except the last. The turn at $b$ is positive when the first rank is at most $A$. With final two ranks $i,j$ the last free turn is the cyclic orientation of $(2i,2j,2C+1)$. The turn at $c$ is positive for $j\le C$ or $j>D$ if $c<d$, and for $D<j\le C$ otherwise. For $l=1$ the sentinel $i=0$ works in the same formula.

Store the distribution by number of positives as a polynomial. To combine two segments, use
$$
 (f*g)(v)=\sum_{0\le w\le v}
 f(w)g(v-w)\prod_{i=1}^s\binom{v_i}{w_i}.
$$
Indeed we choose which actual labels in each slot go to the first group, and each group then has the same relative ranks as in its own computation. Repeated convolution handles all segments. Shift scores by the interior chain turns. For each $v$ with $\sum v_i=n-h-s$, the active gaps and their free counts now determine all marker positions relative to $P_0$. Sum over these vectors and multiply by $n/h$, since $P_0$ has $n$ possible labels and each actual selection had $h$ possible distinguished markers. This argument counts labelled configurations and needs no assumption about absence of rotational symmetry.

The listing uses base $2^{84}$ to pack the score coefficients. A partial interleaving with fixed labels and at most $s$ strings has at most $l!\binom{l+s-1}{s-1}$ outcomes. This is bounded by $23!$ throughout. Completed configurations before dividing by $h$ number at most $4\binom{11}{2}22!<2^{84}$ for each type at $n\le23$. Hence no coefficient can carry into the next. All polynomial operations before unpacking are nonnegative.

## 5. Arithmetic

For these rows set $b=1,2,4$ in order and retain $0\le j<b$. The entries of $B$ come from Part I of #15053. The first moments agree entry for entry with #15218.

| $m$ | $j$ | $B_m(j)$ | $W_m^{(2)}(j)$ | $W_m^{(2,2)}(j)$ |
|---:|---:|---:|---:|---:|
|19|0|147254828440|26627551102|1982047681|
|21|0|22933084025953|4336202017812|342343465758|
|21|1|127138101899130|31196873616636|3323967787749|
|23|0|4318564544647898|840818958153824|70712729227887|
|23|1|26463572361787453|6538783894484898|709906546996751|
|23|2|121498077193125118|34591283359375402|4452561286266483|
|23|3|407928021230227349|132367660382200774|19871739358387333|

Round (1) down after dividing by $b$ at each step.

| $m$ | Subtraction from the weighted deficit | Remaining deficit | Upper bound on $U_m$ |
|---:|---:|---:|---:|
|19|24645503421|122609325019|122609325019|
|21|35860622932995|137143647018041|313177426921925|
|23|193340422128199468|554248728752232068|554540099497104898|

Therefore $H_{23}-U_{23}\ge46,004,409,317,723,135,102$, more than 4.09 percent of $22!$. This refines the count from the same 16-letter premise. The optional bounds with stronger premises in #15053 remain separate. Whether any permutation needs 13 moves is still open here.

Save as `tdshortb.py` and run `python3 -IB tdshortb.py` with assertions enabled. The two additional moment types $(3)$ and $(4)$ check the same construction on other short cycles. They play no role in (1). The listing compares the distributions on every cyclic word of sizes four through nine, both before and after excluding fixed points. A separate check through eleven vertices using successor maps and clockwise displacements also matched all bins. In that check the center in a triple is positive exactly when the two successive clockwise displacements sum to less than the circumference.

```python
"""Short cycles of SG by cuts in S and G. Integer-only calculation."""
from collections import Counter
from functools import cache
from itertools import combinations,permutations,product
from math import comb,factorial,prod
BITS=84
BASE=1<<BITS

def turn(a,b,c):
    return int(a<b<c or b<c<a or c<a<b)

# Start the free string after a low boundary, paying for all fully
# determined free centers. Row keyed by (first,penultimate,last) ranks.
@cache
def tails(n):
    if n==1:return {(1,0,1):1}
    row=Counter()
    for (f,p,q),v in tails(n-1).items():
        for r in range(1,n+1):
            i=p+(p>=r)
            j=q+(q>=r)
            row[f+(f>=r),j,r]+=v<<(BITS*turn(i,j,r))
    assert sum(row.values())%(BASE-1)==factorial(n)
    return row

@cache
def seq(n,s):
    # Pay for the low boundary center immediately before the free string.
    d=Counter()
    for (first,i,j),x in tails(n).items():
        d[i,j]+=x<<(BITS*int(first<=s))
    return d

@cache
def close(n,s,t,u,before):
    # t,u are numbers of free letters before the two right endpoints.
    z=0
    for (i,j),x in seq(n,s).items():
        last=turn(2*i,2*j,2*t+1)
        next_=int(j<=t or j>u)if before else int(u<j<=t)
        z+=x<<(BITS*(last+next_))
    return z

def profile(a,b,c,d,slots,N):
    def after(x):return (x-b)%N
    a,c,d=map(after,(a,c,d))
    return tuple(tuple(i for i,z in enumerate(slots)if after(z)<x)for x in (a,c,d))+(c<d,turn(a,0,c)+turn(0,c,d))

def words(n,parts):
    if parts==0:yield ()
    else:
        for i in range(n+1):
            for z in words(n-i,parts-1):yield (i,)+z

def combined(L,s,patterns):
    vs=list(words(L,s))
    number={v:i for i,v in enumerate(vs)}
    index=[]
    for v in vs:
        assert 0<=sum(v)<=L
        index.append([(number[w],number[tuple(x-y for x,y in zip(v,w))],
                       prod(comb(x,y)for x,y in zip(v,w)))
                      for w in product(*(range(x+1)for x in v))])
    @cache
    def first(k):
        def evaluate(v):
            n=sum(v)
            if not n:return BASE**k[4]
            a,b,c=(sum(v[i]for i in mask)for mask in k[:3])
            return close(n,a,b,c,k[3])
        return [evaluate(v)for v in vs]
    @cache
    def multiply(ks):
        if len(ks)==1:return first(ks[0])
        u=multiply(ks[:len(ks)//2])
        v=multiply(ks[len(ks)//2:])
        return [sum(u[i]*v[j]*z for i,j,z in terms)for terms in index]
    ans=[0]*(L+1)
    for (ks,shift),cnt in patterns.items():
        sums=multiply(ks)
        for v,x in zip(vs,sums):
            ans[sum(v)]+=cnt*x<<(BITS*shift)
    first.cache_clear()
    multiply.cache_clear()
    return ans

def cycle_type(p):
    seen=set()
    out=[]
    for x in range(len(p)):
        if x in seen:continue
        l=0
        y=x
        while y not in seen:
            l+=1
            seen.add(y)
            y=p[y]
        out.append(l)
    return tuple(sorted(out))

def tokens(h,types,marks):
    # marks are active gaps. Each active gap is just before its marker.
    a=tuple(3*i+2 for i in range(h))
    stop=tuple(3*i+1 if i in marks else a[i-1] for i in range(h))
    slots=[3*i for i in marks]
    for p in types:
        nxt=dict(zip(a,[stop[j]for j in p]))
        seq=[]
        used=0
        for i in marks:
            w=[a[i-1]]
            while w[-1] in nxt:
                w.append(nxt[w[-1]])
                used+=1
                assert len(w)<=h+1
            seq.append(w)
        if used<h:continue
        k=sum(turn(*w[i:i+3])for w in seq for i in range(len(w)-2))
        for tail in permutations(seq[1:]):
            w=(seq[0],)+tail
            ps=[profile(*w[i-1][-2:],*u[:2],slots,3*h)for i,u in enumerate(w)]
            yield tuple(sorted(ps)),k

def total(target,m):
    h=sum(target)
    types=[p for p in permutations(range(h))if cycle_type(p)==target]
    vals=[0]*(m+1)
    for p in types:
        g=tuple((x-1)%h for x in p)
        if cycle_type(g)==(h,):
            j=sum(turn(x,g[x],g[g[x]])for x in range(h))
            vals[h]+=h*BASE**j
    for s in range(1,h+1):
        patterns=Counter(q for marks in combinations(range(h),s)for q in tokens(h,types,marks))
        print('computing',target,s,len(patterns),sum(patterns.values()),flush=True)
        if not patterns:continue
        for v,x in enumerate(combined(m-h-s,s,patterns)):
            n=h+s+v
            vals[n]+=n*x
    T={}
    for n,v in enumerate(vals):
        z=[]
        for j in range(n+1):
            v,x=divmod(v,BASE)
            assert x%h==0
            z.append(x//h)
        assert v==0
        T[n]=z
    return T

def contract(m,T):
    z=T[m][:]
    for n in range(3,m):
        for i in range(n):
            w=m*sum(T[n][j]*comb(j,i)*comb(m-j-1,n-i-1)for j in range(i,n+1))
            assert w%n==0
            z[i]+=(-1)**(m-n)*(w//n)
    assert min(z)>=0
    return z

def direct(n,types):
    t={s:[0]*(n+1)for s in types}
    w={s:[0]*(n+1)for s in types}
    for tail in permutations(range(1,n)):
        a=(0,)+tail
        f=[0]*n
        for i,x in enumerate(a):
            f[a[i-1]]=(x+1)%n
        r=Counter(cycle_type(f))
        v=sum(turn(a[i-2],a[i-1],a[i])for i in range(n))
        for s in types:
            c=prod(comb(r[i],j)for i,j in Counter(s).items())
            t[s][v]+=c
            if not r[1]:w[s][v]+=c
    return t,w

def main():
    U={}
    for target in [(2,),(3,),(2,2),(4,)]:
        T=total(target,23)
        for m in (19,21,23):print('mom',target,m,contract(m,T)[:4],flush=True)
        U[target]=T
    for m in range(4,10):
        z,w=direct(m,U)
        for t in U:
            assert z[t]==U[t][m],(m,t,z[t],U[t][m])
            assert w[t]==contract(m,U[t]),(m,t,w[t],contract(m,U[t]))
    print('direct controls passed')
    B={19:[147254828440],21:[22933084025953,127138101899130],
       23:[4318564544647898,26463572361787453,121498077193125118,407928021230227349]}
    H=46558949417220240000
    u=0
    for m,b in ((19,1),(21,2),(23,4)):
        a=contract(m,U[2,])
        z=contract(m,U[2,2])
        delta=sum((b-j)*(a[j]-z[j])for j in range(b))
        loss=sum((b-j)*x for j,x in enumerate(B[m]))-delta
        u=(m*comb(m-1,2)*u+loss)//b
        print('bound',m,b,delta,loss,u)
    print('Certified',H-u)

if __name__=='__main__':main()
```

## 6. A separate exact test for nearly maximal gains

This section concerns [#15053 Part III](https://github.com/sturdy4days/left-to-solve-biology/blob/fbe213e2d8850077912eae42776a1c94d7ba138d/notes/transposition-diameter-s18/sturdy4days-1.md). It extends @mettavector’s desk #15291, which gives the saturated case by testing subsets of directed triangles. No counting premise from §§1–5 is needed here.

On $N$ vertices let $S,F$ be the current and target circular successors. A **bond** is a vertex at which they agree. Write $G=S^{-1}F$ and $b=\operatorname{fix}(G)$, the initial number of bonds. Given nonnegative integers $k,D$, ask whether at most $k$ actual adjacent block exchanges can attain at least
$$
 b+3k-D\quad\text{bonds}. \tag{8}
$$
I give an exact procedure with $O_D(N^D)$ candidate lists. For each list a subset test uses at most
$$
 (D+1)\sum_{j=0}^{\min(k,\lfloor N/3\rfloor)}
 \binom{\lfloor N/3\rfloor}{j}
$$
states. In the five-move search of #15053 Part III, after two moves the goal of ten bonds corresponds to $k=3$ and $D=b-1$. Thus the cases $b=1,2,3$ have respectively the saturated test, a linear number of candidate lists and a quadratic number.

### Preserving bonds

A cut is a directed three-cycle $T$. From a circular order $C$, the order $CT$ is circular precisely if the triple is clockwise in $C$. Indeed cutting after the three vertices creates three arcs. One orientation rejoins the arcs into one circle, the other closes them separately. In the legal case this is an adjacent block exchange upon anchoring the circle. The discrepancy changes by left multiplication by $T^{-1}$.

We can require that a bond, once obtained, is never broken. Here are details of the contraction argument used in #15053 Part III. For one correct edge $x\to y$, delete $x$ from the current and target orders. A sequence projects to one of no greater length, since deleting a label from the three arcs of an exchange gives an exchange or no change. At the endpoint, deletion loses at most one bond. If $x$ was still correct, a correct predecessor of $x$ remains correct. If $x$ was incorrect, at most its predecessor may lose a bond. Conversely, lifting a sequence by keeping $x$ immediately before $y$ gives one additional bond, since every contracted agreement lifts, including agreement on the predecessor of $y$.

Contract every current run of bonds in this way, keeping its final label. If the orders already coincide we are done. Otherwise they disagree in at least three places since they are cycles of the same sign. The contracted sequence lifts with all current bonds preserved and no worse final count. Apply the same reasoning to the suffix after its first move, inducting on the budget. Thus a successful path can always be chosen with the stated property.

### The lists

At discrepancy $R$, consider a triple $T$ supported outside its fixed points. For the moment permit either orientation. Only the three support labels can gain bonds in $T^{-1}R$, and a label there gains exactly when $R(x)=T(x)$. No bond is lost. Write
$$
 \delta(T,R)=3-\#\{x\in\operatorname{supp}(T):R(x)=T(x)\}.
$$
A perfect cut, $\delta=0$, is a directed three-cycle of $R$ and fixes its whole support. The remaining cuts cost $\delta=1,2,3$ units of deficit.

Enumerate ordered lists $H_1,\ldots,H_q$ of nonperfect cuts with $q\le k$ and total deficit at most $D$. Include the empty list. Compute
$$
 R_0=G,\qquad R_i=H_i^{-1}R_{i-1}.
$$
The support condition and positive deficit of $H_i$ are checked using $R_{i-1}$. **Do not require $SH_1\cdots H_i$ to be circular.**

There are $O(N)$ choices of cost one, since two agreements force $(x,Rx,R^2x)$ in a cycle of length at least four. A cut of cost two has form $(x,Rx,z)$ with at most $O(N^2)$ possibilities. Cost three has $O(N^3)$ possibilities. Summing over compositions of cost at most $D$ gives the claimed list count, with $q\le D$. In particular $D=1$ permits only one cost-one cut beyond the empty case. At $D=2$ the additions are one cost-two cut or two cost-one cuts.

### Restoring the perfect cuts

For a given list, let $\mathcal T$ be the set of directed three-cycles of $R_q$. For each $T\in\mathcal T$ put
$$
 a_T=\max\left(\{0\}\cup\{j:\operatorname{supp}(H_j)\cap\operatorname{supp}(T)\ne\varnothing\}\right).
$$
At a state $(i,U)$ we have made the first $i$ listed cuts and inserted a subset $U\subseteq\mathcal T$, with $a_T\le i$ for all $T\in U$. The actual current successor is
$$
 C(i,U)=SH_1\cdots H_i\prod_{T\in U}T.
$$
The factors in the last product commute. Start from $(0,\varnothing)$. From a reached state with $i+|U|<k$ try either of the following moves, accepting only if the successor at the **new state** is a single cycle.

* Increase $i$ by one if $i<q$.
* Add one unused $T$ to $U$ if $a_T\le i$.

Accept the list if some reached state $(q,U)$ satisfies
$$
 3(k-q-|U|)+\sum_{i=1}^q\delta(H_i,R_{i-1})\le D.
$$
The first term accounts for unused moves.

**Soundness.** Every $T$ with $a_T\le i$ is already a cycle of $R_i$. To see this, undo the subsequent discrepancy updates one at a time. Each later $H_j$ fixes the three labels and hence preserves all three arrows there. So the discrepancy at $(i,U)$ is $R_i$ with the triangles in $U$ made fixed. Any next listed cut is disjoint from their supports and has its advertised gain. An eligible triangle gains three. In either case the update multiplies $C(i,U)$ on the right by the chosen triple, since previously inserted triangles commute with any later listed cut. The circularity test is therefore exactly the legality test at every step. The acceptance condition now gives (8).

**Completeness.** Take a successful path preserving all bonds. Every perfect triple is disjoint from all later cuts because it fixes its own labels. Algebraically move those triples to the right, preserving the other cuts' order. This is only a calculation of the product. The reordered moves may be illegal. At every prefix, removing already used perfect triples from the product restores their directed discrepancy cycles while changing no other arrows. This follows inductively since each subsequent cut avoids them. In particular the list of nonperfect cuts has the same discrepancies on its successive cut supports, so its costs are unchanged. It is one of the enumerated lists. All removed triples are in $\mathcal T$ and were originally taken after their last overlapping listed cut. Their **original** interleaving is thus a path of the subset test, with full circles throughout. At $D=0$ this reduces to #15291.

### Why the interleaving matters

Take $S=(0\,3\,2\,1\,6\,5\,8\,7\,4)$, $F=(0\,1\,2\,3\,4\,5\,6\,7\,8)$, $k=2$ and $D=1$. Then $G=(0\,2)(1\,3\,7\,5)(4\,6\,8)$ with no fixed points. In $S$ the four-cycle is seen in reverse, so no cost-one cut is initially legal. The perfect cut $(6\,8\,4)$ changes the circle to
$(0\,3\,2\,1\,6\,7\,4\,5\,8)$.
Now $(3\,7\,5)$ is legal and reaches five bonds. The list consisting of $(3\,7\,5)$ alone would have failed a circularity test before the first triangle was restored.

### Finite controls

The C++17 listing checks all 46,232 anchored orders on three through nine vertices with the increasing cycle as target. Arbitrary targets reduce to that one by relabelling. For each order and each budget one through three, a direct recurrence starts from the current bond count and takes the maximum at the previous budget over staying put or literally rotating two neighboring nonempty blocks. This side permits breaking bonds. For each optimum the list test must accept that value and reject the next value, giving 277,392 checks. A deliberately restricted version also demanding circularity of every listed prefix loses the optimum in 54 cases at nine vertices with two moves, and one case there with three moves. The finite controls support the general argument above. They certify no new diameter bound.

Save as `residual.cpp` and run `g++ -O3 -std=c++17 residual.cpp -o residual` followed by `./residual`.

```cpp
// Direct finite controls for the exact deficit test. C++17, assertions on.
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <vector>
using namespace std;
constexpr int N=9,K=3;
using Perm=array<int,N>;
int n;
struct Move {
  int a,b,c;
  int set()const{return (1<<a)|(1<<b)|(1<<c);}
  Perm right(const Perm& s)const{
    Perm t=s;
    t[a]=s[b];t[b]=s[c];t[c]=s[a];
    return t;
  }
  Perm undo(const Perm& g)const{
    Perm h=g;
    for(int x=0;x<n;++x)
        h[x]=g[x]==a?c:g[x]==b?a:g[x]==c?b:g[x];
    return h;
  }
};
bool circle(const Perm& s){
    int x=0,r=0;
    do{x=s[x];++r;}while(x);
    return r==n;
}
int fixed(const Perm& g){
    int b=0;
    for(int i=0;i<n;++i)b+=g[i]==i;
    return b;
}
Perm discrepancy(const Perm& s){
    Perm g{};
    for(int i=0;i<n;++i)g[(s[i]+n-1)%n]=i;
    return g;
}
struct Test {
    int k,goal;
    bool requireCircularList;
    Perm start;
    Move keep[K],part[N/3];
    int release[N/3],length,count,extra;
    bool visited[K+1][1<<(N/3)];
    bool reach(int i,int u,const Perm& s){
        if(visited[i][u])return false;
        visited[i][u]=true;
        int took=__builtin_popcount(unsigned(u));
        if(i==length&&took>=extra)return true;
        if(i+took==k)return false;
        if(i<length){
            Perm t=keep[i].right(s);
            if(circle(t)&&reach(i+1,u,t))return true;
        }
        for(int j=0;j<count;++j)if(!(u&(1<<j))&&release[j]<=i){
            Perm t=part[j].right(s);
            if(circle(t)&&reach(i,u|(1<<j),t))return true;
        }
        return false;
    }
    bool interleave(int q,const Perm& g){
        length=q;count=0;
        extra=(max(0,goal-fixed(g))+2)/3;
        if(extra>k-q)return false;
        for(int a=0;a<n;++a){
            int b=g[a],c=g[b];
            if(b<=a||c<=a||g[c]!=a)continue;
            Move m{a,b,c};part[count]=m;
            int l=0;
            for(int i=0;i<q;++i)if(m.set()&keep[i].set())l=i+1;
            release[count++]=l;
        }
        if(extra>count)return false;
        for(auto& row:visited)for(bool& x:row)x=false;
        return reach(0,0,start);
    }
    bool list(int q,const Perm& g,const Perm& s){
        if(requireCircularList&&!circle(s))return false;
        int free=fixed(g)+3*(k-q)-goal;
        if(free<0)return false;
        if(interleave(q,g))return true;
        if(q==k||!free)return false;
        // Deliberately take both orientations for the relaxed list.
        for(int a=0;a<n;++a)if(g[a]!=a)
         for(int b=a+1;b<n;++b)if(g[b]!=b)
          for(int c=a+1;c<n;++c)if(g[c]!=c&&c!=b){
             int d=3-(g[a]==b)-(g[b]==c)-(g[c]==a);
             if(d&&d<=free){
                Move m{a,b,c};keep[q]=m;
                if(list(q+1,m.undo(g),m.right(s)))return true;
             }
          }
        return false;
    }
    bool solve(Perm s,int moves,int target,bool restricted=false){
        k=moves;goal=target;start=s;requireCircularList=restricted;
        return target<=n&&list(0,discrepancy(s),s);
    }
};
// Direct side uses anchored words, literal block rotations and Lehmer ranks.
int rankof(const Perm& a){
    int v=0;
    unsigned used=1;
    for(int i=1;i<n;++i){
        unsigned x=1u<<a[i];
        v=v*(n-i)+a[i]-__builtin_popcount((x-1)&used);
        used|=x;
    }
    return v;
}
void run(){
    Perm order{};
    for(int i=0;i<n;++i)order[i]=i;
    vector<Perm> states;
    vector<int> direct;
    do{
       assert(rankof(order)==int(states.size()));
       Perm s{};
       int good=0;
       for(int i=0;i<n;++i){
          s[order[i]]=order[(i+1)%n];
          good+=s[order[i]]==(order[i]+1)%n;
       }
       assert(good==fixed(discrepancy(s)));
       states.push_back(order);
       direct.push_back(good);
    }while(next_permutation(order.begin()+1,order.begin()+n));
    Test t;
    for(int k=1;k<=K;++k){
        vector<int> next=direct;
        long long blocked=0,tests=0;
        for(int z=0;z<int(states.size());++z){
            for(int i=1;i<n;++i)for(int j=i+1;j<n;++j)for(int l=j+1;l<=n;++l){
                Perm u=states[z];
                rotate(u.begin()+i,u.begin()+j,u.begin()+l);
                next[z]=max(next[z],direct[rankof(u)]);
            }
            Perm s{};
            for(int i=0;i<n;++i)s[states[z][i]]=states[z][(i+1)%n];
            // The predicate is monotone in the target.
            assert(t.solve(s,k,next[z]));
            assert(!t.solve(s,k,next[z]+1));
            tests+=2;
            if(!t.solve(s,k,next[z],true)){
                if(blocked==0){
                    printf("order");
                    for(int j=0;j<n;++j)printf(" %d",states[z][j]);
                    printf(" bonds %d best %d k %d\n",fixed(discrepancy(s)),next[z],k);
                }
                ++blocked;
            }
        }
        printf("n %d k %d tests %lld need_interleaving %lld\n",n,k,tests,blocked);
        fflush(stdout);
        direct.swap(next);
    }
}
int main(){
    for(n=3;n<=N;++n)run();
}
```
