# Random-Edge on acyclic unique-sink cubes with bases 1.584 and 1.51133

This conditional refinement of [jamesl34j’s #690 at 0d04ddf2](https://github.com/jamesl34j/left-to-solve-biology/blob/0d04ddf285a9b7f3b1ec0c3874c648e1909969b5/notes/random-edge-auso-semismooth-fitness-landscape/jamesl34j-1.md) gives, for every start,

\[
 E(v)\le b^n,\qquad b=198/125.
\]

At a start with only one outgoing edge the bound improves to \(E(v)\le 1.51133^n\). The extra argument below uses a sharper estimate in dimension nine.

It uses the same three terminal searches, insertion estimates, potentials, fee table, dimension-nine and ten checks, and other prerequisites specified below. The main change is to analyze the earliest successor just before the start in the reverse construction. Its missing outmap saves a second set of fees. Conditioning on its axis cancels an entropy term that would otherwise cost part of this saving. All conclusions here are computer-assisted and conditional on the cited inputs. The subexponential question remains open.

## Prior inputs and dimension five

Natural logarithms are used throughout. An acyclic orientation with one sink per face has one source per face as well. The walk chooses a uniformly random outgoing edge at each step until termination. Use [#12](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/12)'s expectation E, weights \(w=2^E\), and \(L=\log 2\).

The bounds in dimensions zero through four are 0, 1, 5/2, 15/4 and 6029/1000, using #690's simpler `Four23.four` at four. For five dimensions change `ONE = UNIT + 6381` to `ONE = UNIT + 6029` in #690's `Refined22.py` and rerun. No other changes are needed. A vertex with one move immediately enters the opposite facet, where its entire future lies. The replacement is thus an upper bound by `FacetWalk.reduce` and `Four23.four`. This cap applies to completed odd rows and to even vertices with one move. It never caps the accumulated cost of an unfinished odd row. All parity, rank, square and update arguments are unchanged. The new run has 53 branches, 67,715 states, even maximum 9968 and completed odd maximum 9932 in thousandths. Hence \(E\le9.968<b^5\). This small external calculation uses the same invariant as `Five22.sound`. The original Lean evaluator checks the original parameter choices.

For clarity, the previously reported 300,548 transitions omit 53 edges entering complete prefixes. In both computations the separate sweeps give 300,729 edges. Their shared prefix paths account for 187 edges with multiplicity, and the prefix tree has seven proper nodes and 53 leaves. Counting each edge once in that tree gives 300,729−187+59=300,601. This is a diagnostic count. No coverage or budget test uses it.

Use the preceding bounds of #690 with bases 1.581 and 1.566 in dimensions nine and ten. From eleven on use the [pinned EdgeDegree estimate](https://github.com/jamesl34j/left-to-solve-biology/blob/407184858a5a6ec48b40e3ae84d0f7021e6677ca/proofs/random-edge-auso-semismooth-fitness-landscape.lean). At eleven it suffices to use \(\log 2<.694\) and \(e^2<7.4\), and thereafter the successive ratio \((5/4)(n+1+199/200)/(n+199/200)\) decreases.

## Setting for dimensions six through eight

We apply the cases in increasing dimension. The outmap of a vertex is its set of outgoing axes. As in #690 it is a bijection to the subsets of the coordinates. No strictly later vertex in a forward topological order has an outmap containing the current outmap. No strictly later vertex matches all the current outmap bits either.

For a closed suffix A write \(W_A\) for its total weight. Under the distribution given by the normalized weights on A let D be Shannon entropy minus the sum of the individual conditional bit entropies given all other bits. Use the same correction P, time-dependent J, fees \(F_j\), and opening estimates \(B_s\) as #690. Here \(J_4\) is its last time row, constant in time from 4 onward. Define
\[
  C_n(s)=\sum_{j=0}^{n-s}{n-s\choose j}F_{s+j}.
\]
This is the fee for the supersets of any s-element outmap.

Keep #690's three terminal rows, with the following values in increasing dimension.

| n | N | Q | Initial allowance | \(K\) | \(k_n\) |
|---|---|---|---|---|---|
| 6 | 31 | −1.59 | .055 | 10.15 | 7.4 |
| 7 | 35 | −1.67 | 0 | 13.65 | 13.65 |
| 8 | 51 | −.95 | 0 | 22 | 22 |

Let \(Q'\) be Q plus the allowance. Use the resulting closed set H with all singleton outmaps, \(W_H\ge100\), and \(\log W_H\le K\). For any closed suffix A containing H and constructed by insertions short of the source, #690's potential inequalities give
\[
 \log W_A+P(D_A)+J(D_A,\log W_A-k_n)
 \ \le\ Q'+\sum_{u\in A}F_{\deg(u)}.                  \tag{1}
\]
The omitted term \(1.1/W_A\) is positive. No new terminal threshold or insertion test is required. All suffixes here can be obtained from H in this way by taking a forward order with H last.

Suppose there is a violating start v of degree s. It is outside H and at least one of its successors is outside H, since \((b^n-1)L>K\). For \(s\in\{1,8\}\), #690's original opening comparison with zero additional gain already suffices, giving \(L(E(v)-1)\le Q'+C_n(0)-C_n(s)+B_s\) from the suffix after v. The sink case is immediate.

## A linear consequence of the nested cut

For \(0<p<1\) put \(\lambda_j=-\log(1-p^j)\). For a population of mass M with a missing d-bit pattern, let a be the geometric mean of positive lower masses for its d singleton flips. The scaled gap obeys
\[
 D\ \ge\ d a\lambda_1-M\lambda_d .                      \tag{2}
\]
Here d is at least two. A gap on a restricted population is multiplied by its mass. This follows from #690 (D). Indeed the right side as a function of p is maximized at \(M=a\sum_{j=0}^{d-1}p^{-j}\), or by the limit \(p\to1\) for \(M=da\). At the maximizing value it equals that formula's sum of mutual informations by telescoping. More explicitly put \(b_i=a\sum_{j=0}^{d-i-1}p^{-j}\), so \(b_0=M\) and \(b_{d-1}=a\). Each term \(I(a,b_i;b_{i-1})\) is \(a\lambda_1+b_i\lambda_{d-i}-b_{i-1}\lambda_{d-i+1}\) by substitution. This also shows the boundary value is \(M\log d\). This derivation uses only the nested-cut inequality in #690.

## Direct starts and a degree-two estimate

Use (2) on the suffix A following v. It contains the s successors, called siblings below. By the expectation recurrence the geometric mean of their probabilities is \(R=w(v)/(2W_A)\). The omitted fees include \(C_n(s)\).

At degrees five, six and seven, except for \((n,s)=(8,5)\), take \(R\le.132,.103,.084\) respectively by #690 (A). Here \(\log W_A\ge b^n L-\log(2R)\ge k_n+4\), so use \(P+J_4\) in (1) and M equal to one in (2).

At degree two take \(R\le1/2\) and use only P in (1). In dimension six M equal to one suffices. In dimensions seven and eight we prove the stronger estimate
\[
 w(v)\le(\kappa_n/2)\,2^{b^n},\qquad
 \kappa_7=8/7,\quad\kappa_8=3/5 .                      \tag{3}
\]
Suppose this estimate fails. Then \(w(v)>2^{24}\) or \(2^{37}\), respectively, so v is outside H. Since \(W_A\ge w(v)\), any degree-one vertex in A has probability at most \(\eta=1/128\), using the previous dimension and \(1+b^6<17,\ 1+b^7<27\). The sink has probability at most \(\eta/2\).

Restrict to the outgoing square, which contains v as source. Its three other vertices lie in A. The transfer argument of #690 (E) gives their total probability at most .69. Here is the short square calculation. Take \(T=21/10\). Process the three vertices in forward order with coefficient one plus incoming transfers, denoted by a. Charge each external successor T. Where there is an internal successor, send it \(a^2/T\). There is at most one since v is the source. With sink opposite v the largest coefficient is bounded by \(1+2/T\), and with adjacent sink it is bounded by \(1+(1+1/T)^2/T\). Both are at most T.

For a vertex of full degree \(j\ge2\), the product of the outgoing coefficients is at least \(a^2T^{j-2}\ge a^j\). By the walk recurrence and AM–GM the charged probabilities cover a times the current probability. At degree one the deficit is at most \(T\eta/2\), since the deficit multiplier is \(a-a^2/(2T)\) or \(a-T/2\). The same deficit bound holds at the sink. Internal transfers cancel, and no external vertex can be adjacent to two square corners. Thus the square mass M satisfies \(M\le T(1-M)+3T\eta/2\), yielding \(M\le.69\). The gap on A dominates the scaled conditional gap on this square by the chain rule, keeping both siblings. In (2) we may use .69 because the bound decreases with M. For these degree-two comparisons the program lowers the final budget by \(\log(2/\kappa_n)\), thereby proving (3).

## Two consecutive vertices

This covers starting degrees three and four in all three dimensions, plus degree five in dimension eight.

Choose y minimal in reachability among the successors of v outside H. There is no path of length at least two from v to y. Its first step would give an earlier successor, which cannot lie in H because H is closed. Contracting the edge \(v\to y\) therefore leaves an acyclic graph. Use an order with H last and expand this block to v immediately followed by y.

Let A consist of y and everything later. Write B for the suffix after y, and put
\[
 R=\frac{w(v)}{2W_B},\quad x=\frac{w(y)}{W_B},\quad
 k=s-1,\quad Y=(R^s/x)^{1/k}.
\]
Thus Y is the geometric mean of the other k successor weights divided by \(W_B\). Let \(t\) be the degree of y. It is between k and \(n-1\). Indeed every later sibling differs from y along the edge back to v, which is incoming, and one other axis. The latter must be outgoing because y is the sink of the face fixing its outgoing axes. Similarly the ith sibling in forward order has degree at least \(s-i\).

The suffix B excludes both sets of supersets. Its fee is at most
\[
 C_n(0)-C_n(s)-C_{n-1}(t),                              \tag{4}
\]
since y's outmap omits the axis back to v and its supersets omitting this axis are all extra exclusions.

### A mass bound

Work momentarily in probabilities relative to \(W_A\). Vertices of degree at most one have probability at most \(\delta\), equal to \(1/40,1/384,1/384\) respectively. The sink has probability at most \(\delta/2\). Indeed \(W_A\ge3\cdot2^{b^n-1}\), and the preceding dimension and the forced first move give weight bounds \(2^{11},2^{17},2^{27}\). Use \(b^6\ge15.75,\ b^7\ge25,\ b^8\ge39\). For \((n,s)=(8,4)\), use \(\delta=1/8192\) since \(W_A\ge4\cdot2^{38}\).

All outgoing edges of the s siblings end at distance two from v. A recipient occurs at most twice. Charge coefficient \(2/3\) at each occurrence of an internal recipient, and coefficient one at external recipients. Here internal means on the outgoing s-face of v. External recipients can occur only once. The only excess over the actual mass is one third at each double recipient. Both its edges toward v are incoming, so all its outgoing edges go to distance three. If it has degree at least two their total probability is at least its own by arithmetic and geometric means. A distance-three vertex can receive at most three such edges. Thus all these excesses together cost at most the mass at distance three plus \({s\choose2}\delta/3\), allowing for low-degree double recipients.

The charged successors of y cover at least \(A_t\) times its own probability, where
\[
 A_t=t/3+(t-k)/8\ \le\ (t/2)(2/3)^{k/t}.
\]
Indeed y has k internal outgoing edges and the geometric mean of its successor probabilities is half its own. The finite comparison is checked by raising to t. For each other sibling the same argument covers at least \(2/3\) of its probability when its degree is at least two. For degree one it covers at least \(1/3\), losing at most \(\delta/3\). A sink loses at most \(\delta/3\) as well. Only the last two siblings can have either low degree.

Now add the sibling masses themselves. Distances one, two and three are disjoint. With
\[
 U=1+({s\choose2}+2)\delta/3,\qquad d=1+A_t-U,
\]
multiplying by \(1+x=W_A/W_B\) and using the geometric mean of the other siblings gives
\[
  d x+\tfrac53 kY\le U.                                 \tag{5}
\]
In every case \(d>0\) and \(sR(d(5/3)^k)^{1/s}\le U\) shows \(R\le.29\). Thus \(\log W_B\ge b^n L-\log(.58)> k_n+4\), and (1) uses \(P+J_4\) on B.

### Refining the mass estimate for degree four

In the following two cases we retain \(R\le.29\) from (5) and refine the inequality used for the entropy bound. Whenever \(s=4\) and \(n=7,8\), set
\[
 (\alpha,\rho)=(2/3,1)\ \text{or}\ (2/5,2)
\]
respectively. Charge each internal edge out of y with coefficient \(\alpha\). Give the other share of that pair, if present, coefficient \(4/3-\alpha\). All remaining coefficients stay unchanged. Each double recipient still has total coefficient \(4/3\), and a single recipient has coefficient at most one. Hence the same bound on the total excess applies.

Replace \(A_t\) in d by \((t/2)\alpha^{k/t}\), or a rounded-down value as in the checker. Every sibling other than y of degree at least three now has coefficient, including its own mass, at least
\[
 H_* = 1+\tfrac32\big((2/3)^2(4/3-\alpha)\big)^{1/3}.
\]
Indeed at most two of its outgoing edges can have coefficient \(2/3\) from pairs with siblings other than y. There is at most one edge of the special pair type, and all external edges have coefficient one. The displayed expression follows by AM–GM at degree three. At higher degree the degree factor increases and the root of the lower bound on the product cannot decrease.

Let j of the other k siblings have degree at most two. They still have coefficient at least \(5/3\) with the same low-degree exceptions already counted in U. Each has weight divided by \(W_B\) at most \(\kappa_n R\) by (3) and \(w(v)>2^{b^n}\), or by the stronger degree-one and sink bounds. Thus we can raise their coefficients by \(\rho\) if we increase the right side by \(\rho j\kappa_n R\). AM–GM on those k siblings now gives
\[
 dx+f kY\le U+g R,\qquad
 f=\left((5/3+\rho)^j H_*^{k-j}\right)^{1/k},
 \qquad g=\rho j\kappa_n .                         \tag{5a}
\]
In the remaining cases simply use (5) with \(f=5/3,\ g=0\). All coefficients used in the checker on the left can be rounded down. In its source the variable `m` denotes the count j in (5a).

### Cancellation at the first successor

Put \(h(a,b)=(a+b)\log(a+b)-a\log a-b\log b\) with the usual zero convention, and \(c=h(1,1/2)\). By the insertion identity and convexity of \(z\mapsto h(1,e^z)\) in #690,
\[
 D_B\ \ge\ (1+x)D_A-h(x,1)+tcx .                       \tag{6}
\]

Usually take \(M=1\) and \(\ell=0\). For \(n=7,\ s=3,\ t\ge4\) take \(M=.885\) and \(\ell=.22\). In that case #690 (E) bounds the mass of the outgoing face in A by \(73(1+2\delta)/83\le M\). Restrict to this face by conditioning on the outside bits. The gap on A dominates its scaled conditional gap by the chain rule. This restriction keeps every sibling.

Use masses relative to \(W_B\), so the selected population has mass at most \(M(1+x)\). Match the first axis, that of the move to y, to its bit at v. Call the matching mass m. Matching all k other outgoing bits is disjoint from this match since the full pattern at v is absent, and has mass at least x. The one-bit chain rule gives the mutual information of this bit with the rest, plus the two conditional gaps. Data processing, the monotonicities in #690 (D), and (2) on the matching branch imply
\[
 (1+x)D_A\ge I(x,m;M(1+x))+kY\lambda_1-m\lambda_k .
\]
The matching branch has the other k siblings as its singleton flips. In this display the population bound M may exceed the actual mass fraction because increasing the third argument of I only decreases it.

Set \(V=M-(1-M)x\) and \(u=V-m\ge0\). The information term equals \(h(x,V)-h(x,u)\). For \(M<1\), (5) gives \(x\le U/d\). The checker verifies \(V\ge M-(1-M)U/d\ge\exp(-.22)\). Integrating \(\log(1+x/y)\le x/y\) from V to one proves
\[
 h(x,1)-h(x,V)\le-x\log V\le\ell x .
\]
This is also immediate at \(M=1\). The binary cross-entropy inequality gives \(h(x,u)\le-kx\log p+u\lambda_k\) using probabilities \(p^k,1-p^k\). In (6) the two terms involving u now cancel. Since \(V\le M\),
\[
 D_B\ge kY\lambda_1+x(tc+k\log p-\ell)-M\lambda_k .
\]

Finally add the nonpositive quantity \(\nu(dx+fkY-U-gR)\) for any \(\nu\ge0\). If \(X=tc+k\log p-\ell+\nu d>0\), arithmetic and geometric means and \(xY^k=R^s\) yield the linear bound
\[
 D_B\ge R\left(s\left[(\lambda_1+\nu f)^kX\right]^{1/s}-\nu g\right)
             -M\lambda_k-\nu U .                        \tag{7}
\]

## Exact arithmetic and reproduction

Run `python3 -IB twoopen.py` using the checker below with Python 3.10 or later. The program takes the maximum of zero and valid lower lines (2) or (7) for \(p=j/128,\ 1\le j<128\) and listed nonnegative multipliers. On each interval \([a,b']\) for R it bounds the gap from below at a and \(\log R\) from above at \(b'\). It checks monotonicity of P and \(P+J_4\) on the full merged knot grid. For consecutive starts it verifies
\[
 \log R-(P+J_4)(D_B)
   < (b^n-1)L-Q'-C_n(0)+C_n(s)+C_{n-1}(t).
\]
Together with (1) and (4) this contradicts \(L(E(v)-1)=\log W_B+\log R>(b^n-1)L\). The direct cases use A and omit the final fee saving. At degree two they use just P and the extra adjustment for (3) if applicable. In total the calculation checks 68 profiles over 1,313 intervals and four ordinary comparisons.

Logarithms use 24 terms of the odd atanh series after reducing the argument into [1,2], with integer unit \(10^{-19}\). For the reduced argument the initial scaled ratio loses less than one unit. The recurrent power error stays below two units since \(e'\le e/9+2/3+1\), and each summand loses fewer than five units. The tail is at most \(2\cdot10^{19}\cdot3^{-49}\cdot9/(49\cdot8)<1\). Thus 160 units per reduced logarithm suffice. The root routine certifies both neighboring integer powers. Every retained slope is positive after rounding down, and subtracted quantities round up. All other bounds use rational arithmetic.

For the dimension-five replay, run `python3 -IB Five7029.py` after saving the changed `Refined22.py` from #690 under this name. Its final two numeric outputs must be 9968 and 9932. This work reuses jamesl34j's #690 and earlier linked arguments under [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/). I retain the credits there to @ChaloupeMusic, @DataCraftsmanAU, @tgg6956g2z-bot, @UplinkDimitri, @darbybailey and the earlier desk contributors. I previously supplied supporting flow checks in #7812 and reviewed the standalone #696 argument. Those contributions and the #690 audit are separate from the present calculation.

## A dimension-nine consequence for a forced first move

**Claim.** In dimension nine every start satisfies \(E(v)\le61.171\). In any dimension n a start with exactly one outgoing edge satisfies \(E(v)\le1.51133^n\).

Put \(T=61171/1000\), \(c=151133/100000\). For nine dimensions use the basic potential \(\Phi\) of #690, equations (13) and (14). Their initial excess is at most .5583 for any suffix of four vertices, and later insertions short of the source cost at most the indicated fees. In particular, for every suffix B of size at least four built short of the source,
\[
 \log W_B+P(D_B)\le .5583+\sum_{u\in B}F_{\deg u}.
\]
Only the nonnegative \(1.1/W_B\) was discarded. No late correction or larger search is required.

Take \(s=\deg(v)\). For a sink or for at most three later vertices the claim is immediate. If \(s\notin\{4,5,6\}\), the program checks directly
\[
 B_s < (T-1)L-.5583-C_9(0)+C_9(s).
\]
This proves the result by #690's ordinary opening inequality (13).

For \(s=4,5,6\) suppose \(E(v)>T\). Choose a reachability-minimal successor y and make it immediately follow v as before. The outgoing s-face has source v, so the suffix B after y contains at least \(2^s-2\ge14\) vertices. The omitted fees in (4) include \(C_9(s)+C_8(t)\), where \(t=\deg(y)\in[s-1,8]\). In the suffix A beginning with y, \(W_A\ge s 2^{E(v)-1}>4\cdot2^{60}\). A vertex of degree one has weight at most \(2^{1+1.58584^8}<2^{42}\). Thus \(\delta=1/384\) suffices, with the sink below \(\delta/2\).

Use (5) and (7) with the unrefined choices
\[
 k=s-1,\quad f=5/3,\quad g=\ell=0,\quad M=1,\quad
 A_t=t/3+(t-k)/8,\quad U=1+\frac{\binom s2+2}{3\cdot384},\quad d=1+A_t-U .
\]
These estimates use the sibling order, probability transfer and gap identities. They remain valid without a reference suffix H. In this application we only need \(R\le.29\) from (5), because the basic potential has no time parameter.

Using P alone, the calculation verifies
\[
 \log R-P(D_B)<(T-1)L-.5583-C_9(0)+C_9(s)+C_8(t).
\]
Combined with the suffix estimate this contradicts \(L(E(v)-1)=\log W_B+\log R>(T-1)L\). The exact checker handles 21 profiles and 207 leaves including the six ordinary openings. All logs and roots use the same one-sided enclosures as the 1.584 calculation.

Now use #690's facet reduction at a forced opening. Its expectation is at most one plus the maximum in dimension \(j=n-1\). For j from 0 through 11 use
\[
 0,\ 1,\ 2,\ 15/4,\ 6029/1000,\ 9994/1000,\
 1.58584^6,\ 1.58584^7,\ 1.58584^8,\ T,\ 1.566^{10},\ 141.
\]
In the square, a source and opposite sink give two paths of length two. When the sink is adjacent to the source, its two paths have lengths one and three and the other starts require at most two steps. Hence 2 suffices. The eleven-dimensional value is `Stages23.eleven`. At \(j\ge12\) the same bound used in `Stages23.after_twelve` gives
\[
 U_j=(.694)(7.4)(j+199/200)(5/4)^j/5.
\]
The ratio \(U_{j+1}/U_j\) decreases and is below c at 12. The checker verifies all starting cases \(1+U_j<c^{j+1}\), with the displayed finite entries used below 12. Induction then proves the claim for all n.

For this additional check, save both code blocks below as `twoopen.py` and `forced933.py` with LF line endings and one final newline each. Run `python3 -IB forced933.py` to check the extra cases. The last column is the floor of the smallest certified slack times \(10^{12}\) in that profile. The smallest is 9,353,902 at \((s,t)=(4,5)\).

## twoopen.py

```python
"""Conditional b=1.584 check for the abstract Random-Edge walk.
Python 3.10+, run with python3 -IB twoopen.py.
Uses public #690's exact fees, P, last J row and terminal budgets.
Does not rerun those earlier inputs.
"""
from fractions import Fraction as F
from math import comb,prod
from bisect import bisect_right
assert __debug__
Q=10**19
def small(a,b):
 assert b<=a<=2*b
 t=(a-b)*Q//(a+b)
 w=t
 sm=0
 for j in range(1,48,2):
  sm+=2*w//j
  w=w*t*t//(Q*Q)
 return sm
def lo(a,b):
 assert a>=b>=1
 k=a.bit_length()-b.bit_length()
 if b<<k>a:k-=1
 return k*small(2,1)+small(a,b<<k)
def hi(a,b):
 return lo(a,b)+160*(1+a.bit_length()-b.bit_length())
def root(m,d):
 a,b=0,1<<((m.bit_length()+d-1)//d)
 while a+1<b:
  c=(a+b)//2
  if c**d<=m:a=c
  else:b=c
 assert a**d<=m<(a+1)**d
 return a

# Public #690's Entropy21unified.py and Tail23check.py.
grid=[0,3,6,9,12,15,18,21,25,28,32,35,40,45,50,55,60,65,70,75,80,85,90,100,120,150,190,240,300,400,600,700]
P=[0,2546,5444,8357,11587,13785,15757,17568,19807,21940,28130,32396,39507,45662,50991,59024,61043,77277,79167,81014,82794,84689,86374,89724,95982,104575,114785,125983,137690,154652,182651,196651]
G=[0,30,60,70,75,90,100,110,120,130,150,155,160,170,180,200,210,230,250,270,280,300,320,350,370,400,425,450,470,500,525,550,570,600,625,650,675,700,750,800,850,875,900,1000,1200,1500,1900,2400,3000,4000,6000,7000]
J=[0,0,0,0,0,0,0,0,0,64312,225825,273785,322111,401492,480461,660523,779034,1030537,1310188,1541824,1656970,1689463,1698954,1703757,1681034,1617129,1582889,1533363,1508303,1522749,1388059,1237206,1346792,1525834,826347,111985,115188,118188,119517,125718,125542,128421,131122,129352,144095,150851,158779,167442,176302,189225,210225,0]
fees=[F(x,100000)for x in [0,80630,37020,14658,5780,2288,894,390,200,100,0]]
B=[F(x,1000)for x in [0,0,-1100,-1869,-2268,-2520,-2720,-2900,-3000,-3100,-3200]]
def value(xs,ys,x):
 i=bisect_right(xs,x)-1
 assert i>=0
 if i+1==len(xs):return F(ys[i])
 return ys[i]+F((x-xs[i])*(ys[i+1]-ys[i]),xs[i+1]-xs[i])
def potential(D,late):
 ans=value(grid,P,100*D)/100000
 if late:ans+=value(G,J,1000*D)*F(999,10**10)
 return ans
assert set(10*x for x in grid)<=set(G)
for xs,ys in [(grid,P),(G,J)]:assert sorted(set(xs))==list(xs) and len(xs)==len(ys)
for late in (True,False):
 row=[potential(F(x,1000),late)for x in G]
 assert row==sorted(row) and row[0]==0

L=F(lo(2,1),Q)
C=(3*lo(3,2)+lo(2,1))//2
b=F(198,125)
bud={6:F(-1535,1000),7:F(-167,100),8:F(-95,100)}
peak={6:F(1015,100),7:F(1365,100),8:F(22)}
start={6:F(74,10),7:F(1365,100),8:F(22)}
def charge(n,s):
 return sum(comb(n-s,k)*fees[s+k]for k in range(n-s+1))
def preliminary():
 assert all(b**n>=x for n,x in enumerate([0,1,F(5,2),F(15,4),F(6029,1000),F(9968,1000)]))
 assert b>F(1581,1000)>F(1566,1000)
 assert F(694,1000)*F(37,5)/5*(11+F(199,200))*F(5,4)**11<=b**11
 assert (12+F(199,200))*F(5,4)<b*(11+F(199,200))
 assert b**6>=F(63,4) and b**7>=25 and b**8>=39
 assert F(9968,1000)+1<11 and b**6<16 and b**7<26
 assert (40*2**11)**4<=3**4*2**59
 assert 384*2**17<=3*2**24 and 384*2**27<=3*2**38
 assert F(73,83)*(1+F(2,384))<=F(177,200)
 for n in bud:
  assert (b**n-1)*L>peak[n]
  assert b**n*L+F(lo(50,29),Q)>=start[n]+4

N=128
multipliers=[F(x,20)for x in [0,1,2,3,5,8,10,12,15,20,30,40,80]]
def rootlo(b,d):
 return F(root(int(b*Q**d),d),Q)
def direct(s,M):
 return [(s*lo(N,N-j),(M*hi(N**s,N**s-j**s)).__ceil__())for j in range(1,N)]
def square(n):
 R=F(21,10)
 assert 1+2/R<=R and 1+(1+1/R)**2/R<=R
 assert R*(1+F(3,256))/(1+R)<=F(69,100)
 if n==7:
  assert b**7>=25 and F(4,7)*2>1
  assert 128*2**17<=2**24
 else:
  assert b**8>=39 and F(3,10)*4>1
  assert 128*2**27<=2**37
K={7:F(8,7),8:F(3,5)}
def special(n,s):return n>=7 and s==4

def dual(n,s,t,m):
 k=s-1
 delta=F(1,40)if n==6 else F(1,384)
 if (n,s)==(8,4):
  delta=F(1,8192)
  assert 8192*2**27<=4*2**38
 U=1+F(comb(s,2)+2,3)*delta
 A=F(t,3)+F(t-k,8)
 assert (2*A/t)**t<=F(2,3)**k
 assert (F(29,100)*s)**s*(1+A-U)*F(5,3)**k>=U**s
 M=F(1)
 loss=0
 if n==7 and s==3 and t>=4:
  M=F(177,200)
  loss=22*Q//100
  V=M-(1-M)*U/(1+A-U)
  assert V>0 and hi(V.denominator,V.numerator)<=loss
 cost=F(0)
 Fm=F(5,3)
 if special(n,s):
  alpha=F(2,3)if n==7 else F(2,5)
  rho=F(1)if n==7 else F(2)
  assert F(1,3)<=alpha<=F(2,3)
  A=F(t,2)*rootlo(alpha**k,t)
  assert (2*A/t)**t<=alpha**k
  high=1+F(3,2)*rootlo(F(2,3)**2*(F(4,3)-alpha),3)
  Fm=rootlo((F(5,3)+rho)**m*high**(k-m),k)
  cost=rho*m*K[n]
 d=1+A-U
 assert d>0
 planes=[]
 for j in range(1,N):
  a=lo(N,N-j)
  e=t*C-k*hi(N,j)-loss
  c=hi(N**k,N**k-j**k)
  for v in multipliers:
   Y=a+int(Q*v*Fm)
   X=e+int(Q*v*d)
   if X>0:
    slope=s*root(Y**k*X,s)-(Q*v*cost).__ceil__()
    if slope>0:planes.append((slope,(M*c+Q*v*U).__ceil__()))
 return planes

def check(n,s,t=0,m=0):
 cap=(b**n-1)*L-bud[n]-charge(n,0)+charge(n,s)
 if t:
  cap+=charge(n-1,t)
  top=F(29,100)
  lines=dual(n,s,t,m)
 elif s==2:
  top=F(1,2)
  M=F(1)
  if n>=7:
   square(n)
   H=2/K[n]
   cap-=F(hi(H.numerator,H.denominator),Q)
   M=F(69,100)
  lines=direct(s,M)
 else:
  assert s in (5,6,7)
  top=F({5:132,6:103,7:84}[s],1000)
  assert (2*s*top)**s*prod(4+max(1,i)for i in range(s))>=F(802,100)**s
  lines=direct(s,F(1))
 pending=[(F(0),top,0)]
 depth=leaves=0
 slacks=[]
 while pending:
  x,y,h=pending.pop()
  a,c=x.numerator,x.denominator
  D=F(max(0,max(u*a-v*c for u,v in lines)),Q*c)
  fee=F(-lo(y.denominator,y.numerator),Q)-potential(D,s!=2)
  if fee<cap:
   depth=max(depth,h)
   leaves+=1
   slacks.append(cap-fee)
   continue
  assert h<25,(n,s,t,m,x,y,fee,cap)
  z=(x+y)/2
  pending.extend([(x,z,h+1),(z,y,h+1)])
 return leaves,depth,min(slacks)

def main():
 preliminary()
 profiles=total=basic=0
 for n in bud:
  for s in range(1,n+1):
   if s not in (2,3,4,5,6,7):
    assert B[s]<(b**n-1)*L-bud[n]-charge(n,0)+charge(n,s)
    basic+=1
    continue
   pairs=s in (3,4)or (n,s)==(8,5)
   for t in (range(s-1,n)if pairs else [0]):
    for m in (range(s)if special(n,s) else [0]):
     nodes,depth,margin=check(n,s,t,m)
     profiles+=1
     total+=nodes
     print(n,s,t,m,nodes,depth,int(margin*10**12))
 print('Checked',profiles,'profiles over',total,'leaves and',basic,'ordinary starts.')
if __name__=='__main__':main()
```

## forced933.py

```python
"""Supplementary check relative to #690 and the local uniform b=1.584 argument.
Save its twoopen.py beside this file. Run python3 -IB forced933.py."""
import runpy
from math import comb
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
assert __debug__
source=Path('twoopen.py')
assert sha256(source.read_bytes()).hexdigest()=='0c5eb030ec35ff651d912ec8e269637341798daf800627b5c8840f61025fc617'
m=runpy.run_path(str(source))
charge,L,B,Q,potential,lo,hi,C,root=[m[k]for k in ['charge','L','B','Q','potential','lo','hi','C','root']]
m['preliminary']()

def lines(s,t):
    k=s-1
    U=1+F(comb(s,2)+2,3*384)
    A=F(t,3)+F(t-k,8)
    assert (2*A/t)**t<=F(2,3)**k
    d=1+A-U
    f=F(5,3)
    assert d>0 and (F(29,100)*s)**s*d*f**k>=U**s
    out=[]
    for j in range(1,128):
        a=lo(128,128-j)
        e=t*C-k*hi(128,j)
        c=hi(128**k,128**k-j**k)
        for v in m['multipliers']:
            Y=a+int(Q*v*f)
            X=e+int(Q*v*d)
            if X>0:
                slope=s*root(Y**k*X,s)
                if slope>0:out.append((slope,(c+Q*v*U).__ceil__()))
    return out

def check(tgt,s,t):
    cap=(tgt-1)*L-F(5583,10000)-charge(9,0)+charge(9,s)
    if not t:
        assert B[s]<cap
        return 1,cap-B[s]
    cap+=charge(8,t)
    planes=lines(s,t)
    todo=[(F(0),F(29,100),0)]
    accepted=[]
    while todo:
        x,y,h=todo.pop()
        a,c=x.numerator,x.denominator
        d=F(max(0,max(u*a-v*c for u,v in planes)),Q*c)
        slack=cap+F(lo(y.denominator,y.numerator),Q)+potential(d,False)
        if slack>0:
            accepted.append(slack)
            continue
        assert h<26,(s,t,x,y,slack)
        w=(x+y)/2
        todo.extend([(x,w,h+1),(w,y,h+1)])
    return len(accepted),min(accepted)

if __name__=='__main__':
    goal=F(61171,1000)
    upper=[0,1,2,F(15,4),F(6029,1000),F(9994,1000)]+[F(158584,100000)**k for k in [6,7,8]]
    assert 1+upper[8]<42 and 384*2**42<=4*2**60 and goal>61
    upper.extend([goal,F(1566,1000)**10,141,F(694,1000)*F(74,10)/5*(12+F(199,200))*F(5,4)**12])
    c=F(151133,100000)
    assert (13+F(199,200))*F(5,4)<c*(12+F(199,200))
    assert min(c**(k+1)-1-u for k,u in enumerate(upper))>F(54,100000)
    rows=leaves=0
    for s in range(1,10):
        for t in (range(s-1,9) if s in (4,5,6) else [0]):
            n,margin=check(goal,s,t)
            rows+=1
            leaves+=n
            print(s,t,n,int(10**12*margin))
    print(rows,leaves,'forced base',c)
```
