# Counting exact distances under adjacent block exchanges

**At least 45,866,951,173,097,417,483 distinct 22-letter permutations have distance exactly 12.** This is more than 4.08 percent of all \(22!\) permutations. The count follows from an odd-cycle sign, a cancellation by marked triples, a rank recurrence, fixed-point exclusion and the published 16-letter bound. An explicit construction without the rank recurrence already gives over \(7.53\cdot10^{18}\) examples. It remains open whether TD(22) is 12 or 13.

The same sign also gives exact distances for arbitrarily large families of reverse projections. The two counts in Part I and the search examples of Part III may overlap. They should not be added.

1. A lower bound using signs in a Clifford algebra and the first non-gaining moves on specified supports is sharp for arbitrarily large families of reverse projections. The general sign test is a Pfaffian calculation over the three-element field. The section on counting one-cycle words proves the main estimate. A separate path certificate uses 135 pairs of projected orders.
2. An odd cycle of length \(2k+1\) has one local order per divisor of k that precludes a gain of two odd cycles with a new fixed point. This explains the finite table of powers in Silva et al. It also gives a classification when neither sorting direction permits such a move and there are at most two nontrivial cycles. I give a shortest schedule for the exceptional stride family.
3. Relaxing the direction of each cut gives an exact formula for how many correct successors are attainable with a given budget. This yields a necessary test for actual exchanges. I apply it to small parts of the 20- and 22-letter residual searches.

## Sources and scope

The Bafna–Pevzner odd-cycle bound, the reverse-permutation formula of Meidanis, Walter and Dias, and the Elias–Hartman lower bound for odd sizes are part of the background discussed in [Silva, Kowada, Rocco and Walter, v3](https://arxiv.org/abs/2609.17493v3). Part I uses the reverse formula. Part II builds on Silva et al.'s qualifying-move criterion and even-pair reduction. I make no literature-priority claim.

The notation, inverse-order strategy and paired enumerators come from @0thomas’s [#1182](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/1182) and #6089. The earlier 18-letter work includes @MoistGavin’s #3678 and #3702, Darby Bailey's contributions, @theopavlove's [#410](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/410), #9038 item 1 with #9070, and the independent checks cited in #1182. @dotneet's #6463 and #6626 give an earlier audit and larger incomplete search. Some of the Part III example pieces may already be included in that work. Only Part III's numerical application needs files from #1182. Part I also states two optional stronger counts assuming the indicated later upper bounds.

Each part states its own notation and uses N for the number of circular vertices, one more than the letter count. Products act rightmost first. The current circular successor S and desired successor F determine the discrepancy \(G=S^{-1}F\). Fixed points of G correspond to correct adjacencies. The appendix provides the finite checks, including the rank calculation for the count above and positive upper-bound certificates for the specified pairs.

## I. Exact distances for reverse projections

### The family and the bound

Let S be the current cyclic order on N vertices, including the zero anchor. Color it in t colors of sizes \(m_i=2k_i+1\ge5\). Each color must occur in at most two runs, counting cyclically. Write \(S_i\) for the induced order on color i, fixing the other vertices. Let
\[
 G=\prod_i S_i^{-2},\qquad F=SG,\qquad L=\sum_i k_i=(N-t)/2,\qquad b_i=\lfloor k_i/2\rfloor\bmod 2.
\]
Thus each color, taken alone, has its reverse as local target \(S_i S_i^{-2}\). Let \(c_0,c_1\) count colors with \(b_i=0,1\), respectively.

**Theorem.** The target F is a full cycle. Its distance from S by adjacent block exchanges satisfies
\[
 D(S,F)\ \ge\ L+\left\lceil c_0/2\right\rceil+\left\lceil c_1/2\right\rceil .
 \tag{A}
\]
Equality holds whenever the colors in each parity group can be paired, leaving at most one unmatched per group, so that each pair has either total size at most 22 or equal sizes and one run per color in the initial full circle. In particular equality holds for arbitrarily many colors of sizes \(5,7,9,11\), as well as for all allowed colorings with \(N\le23\). For a single pair the equal-size schedule also works directly whenever it is processed first and the initial two-color projection has one run each.

For example, with two colors of sizes m and n having different \(\lfloor m/4\rfloor,\lfloor n/4\rfloor\) parities, no pairing is needed and the distance is \((m+n)/2+1\) for arbitrary such m,n. More generally the right-hand side of (A) is \(\lceil N/2\rceil\) plus one exactly when both groups have odd size.

### Charging the colors

Every exchange cuts after three symbols x,y,z in clockwise order and sends the current successor S to ST for \(T=(x\,y\,z)\), with rightmost-first composition. Its discrepancy \(G=S^{-1}F\) becomes \(G'=T^{-1}G\). To see ordinary block exchanges, anchor at zero and start each triple at the first cut in the anchored order. It swaps the arcs (x,y] and (y,z].

A move pure on a color has all three cuts there. It induces the same exchange on the projection to that color. An exterior move has none there. It preserves that projection provided the color has at most two runs, since the runs stay intact and at most two strings cannot change cyclic order. Both kinds of moves preserve the run count. For more than one color this is the number of successor edges from the given color to its complement. An exterior move leaves these edges unchanged, and a pure move permutes three successors within the count. The one-color case is immediate.

By the reverse formula the local order \(S_i\) can be changed to its reverse in \(k_i+1\) exchanges, and no fewer. Its number of letters is \(m_i-1=2k_i\). The product of those cuts is exactly \(S_i^{-2}\) as a permutation fixing every other color. Lifting the local sequences one after another therefore reaches F. This proves that F is circular.

For completeness the even-letter reverse formula used here follows directly. The reverse word on \(2k\) letters has \(2k-1\) descents. The first and last exchanges each reduce this by exactly one. An intermediate exchange can decrease it by at most two, since turning three old descents \((a,b),(c,d),(e,f)\) into the three ascents \((a,d),(e,b),(c,f)\) would force \(a<d<c<f<e<b<a\), as in the descent test in #1182. At the ends there are fewer changed adjacencies. Hence at least \(k+1\) moves are needed. For the upper bound swap the two halves, then in zero-anchored positions for \(j=k,k-1,\ldots,1\) exchange the half-open slices \([j,j+2)\) and \([j+2,j+k+1)\). After u exchanges beyond the halves the symbols following zero are
\[
 k,\ldots,u+1,\quad 2k-u,\ldots,k+1,\quad
 1,\ldots,u,\quad 2k-u+1,\ldots,2k ,
\]
with the first two ranges decreasing and last two increasing, skipping empty ranges. Indeed the next move takes \(u+1,2k-u\) from the touching ends of the two decreasing ranges to the far end of the first increasing range, just before the second increasing range. This proves the formula for \(k\ge2\).

A move changes the odd-cycle count by \(0,\pm2\), including fixed points. A transposition can gain two only by splitting an even cycle into two odd cycles. Writing a three-cycle as two transpositions with a common vertex shows that both cannot gain. Apply this also to the inverse. I call the three types gains, neutral moves and losses.

A cut meeting two discrepancy cycles leaves two cycles there, so a gain requires both old cycles to be even. A cut meeting three joins them and cannot gain. Within a single odd cycle a gain splits it into three odd cycles. These statements follow by reconnecting the incoming arrows at the three cut labels in \(T^{-1}G\). For example, writing the cycle as UVW with x,y,z first in the respective strings splits it into U,V,W, while the opposite order keeps a single cycle.

Charge each color to the first neutral move or loss touching it. Until that charge, every discrepancy cycle on that color is pure and odd, and no move cutting this color and another can have touched it. Indeed this holds initially and a gain touching it must split one of its odd cycles into three odd cycles. It must eventually receive a charge. Otherwise exterior moves would preserve its projection throughout, and it would be sorted by \(k_i\) internal gains alone, contradicting the local reverse distance. Here its pure product must equal \(S_i^{-2}\) since all remaining cuts avoid that color and the total product must be G.

Let u count neutral moves and v count losses in a sorting. From t odd cycles to N requires length \(L+u+2v\). A neutral move can receive charges from at most two colors, since three newly charged colors would supply three separate odd cycles and incur a loss. A loss receives at most three. Thus \(2u+3v\ge t\) and \(D\ge L+\lceil t/2\rceil\).

Only the case of both groups odd requires another unit. Suppose then that a sorting has length \(L+t/2\). Necessarily there are no losses and every neutral move receives charges from exactly two previously uncharged colors. All discrepancy cycles stay odd. Indeed a neutral move charged by two colors must meet two odd cycles and leave two odd cycles. Meeting a third cycle would be a loss, and gains preserve oddness. The following sign computation rules out precisely this length when both groups are odd.

### Signs of cuts

Use the real Clifford algebra generated by \(e_s^2=1\) with distinct generators anticommuting. Products in increasing index order form its basis. Equivalently multiply basis monomials by symmetric difference of their index sets with sign given by the parity of inversions from the first set to the second. The empty monomial is the scalar 1. Define
\[
 v_{xy}=(e_x-e_y)/\sqrt2,\qquad
 [x_1\ldots x_m]=v_{x_1x_2}\cdots v_{x_{m-1}x_m}
\]
for a word without repetition, taking the empty product at a singleton. Each v squares to 1. Conjugation by \(v_{xy}\) sends \(e_s\) to \(-e_{(xy)s}\), so conjugation by a bracket acts on the support labels by the represented cycle with common sign \((-1)^{m-1}\). Conjugating the bracket by itself therefore shows that cyclic rotation of the word gives the sign \((-1)^{m-1}\).

Write \(\widehat C\) for the bracket of an odd cycle and \(\widehat G\) for the product over cycles of an all-odd permutation, with fixed points contributing 1. The order of factors is immaterial since even-degree products on disjoint supports commute. For a single cycle S of arbitrary length let \(\overline S\) be its word's bracket multiplied by the sign of the word relative to a fixed reference ordering of that support. This is independent of rotation even in even length.

For nonempty disjoint strings U,V of lengths p,q with first symbols x,y and last symbols X,Y, moving the bridge vector past either string gives
\[
 [UV]=(-1)^{p-1}v_{xy}[U][V]
     =(-1)^{q-1}[U][V]v_{XY}.
\]
In particular for \(T=(x\,y\,z)\), \(\widehat T=v_{xy}v_{yz}\) and \(\widehat T^3=1\). Indeed \(\widehat T+\widehat T^{-1}=-1\).

For a legal move write the current circle as UVW ending its strings at x,y,z, of lengths p,q,r. The new circle is UWV. Two applications of the bridge identity give
\[
 [UVW]=(-1)^{q-1}[U][V][W]\widehat T,\qquad
 [UWV]=(-1)^{r-1}[U][W][V]\widehat T^{-1}.
\]
Interchanging the two bracket factors gives sign \((-1)^{(q-1)(r-1)}\) and interchanging the two strings in the sign of the word gives \((-1)^{qr}\). Consequently every legal move obeys
\[
 \overline S\widehat T=-\overline{ST}. \tag{1}
\]

A gain on odd cycles splits a single cycle with word UVW where x,y,z are now the **first** symbols, and all three lengths are odd. The new cycles have words U,V,W. Moving bridges to the left gives \(\widehat G=\widehat T\widehat{G'}\).

For each such mixed neutral move the two old cycles can be written UV and W with first symbols of the three strings again x,y,z and \(T=(x\,y\,z)\). The new cycles are U and VW. Thus p,r are odd, q is even. The same identities give
\[
 [UV][W]=v_{xy}[U][V][W],\qquad
 [U][VW]=-v_{yz}[U][V][W].
\]
Other odd cycles commute through the factors. Hence \(\widehat G=-\widehat T\widehat{G'}\). Multiplying along a hypothetical short path of length \(L+t/2\) with its \(t/2\) neutral moves and L gains, then applying (1), gives
\[
 \overline S^{-1}\overline F=(-1)^L\widehat G. \tag{2}
\]
Here the final identity discrepancy has bracket 1.

More generally, if any all-odd discrepancy with o cycles can be sorted in the basic lower bound \((N-o)/2\), every move is a gain of the first type. A necessary test is
\[
 \overline S^{-1}\overline F=(-1)^{(N-o)/2}\widehat G .\tag{B}
\]
Failure improves the basic odd-cycle lower bound by at least one.

### The sign of reverse projections

For a cycle U of length \(2k+1\), where \(k\ge2\), one has
\[
 \overline U^{-1}\overline{U^{-1}}
 =(-1)^k\widehat U^{-2}
 =(-1)^{k+\lfloor k/2\rfloor}\widehat{U^{-2}}. \tag{3}
\]
Indeed reversing the word gives sign \((-1)^k\), and reversing its \(2k\) bracket vectors while negating each gives the inverse bracket.

For the last sign in (3), two even products of unit vectors implementing the same orthogonal map by conjugation differ by a scalar sign. Their ratio commutes with every generator and every nonempty even basis monomial anticommutes with a generator in its support. Thus the ratio is scalar. Reversing the factors gives the inverse, forcing the scalar to be ±1. The scalar part of the bracket of any \((2k+1)\)-cycle is \((-1/2)^k\). The first vector has zero dot product with all but the second, with which its dot product is \(-1/2\). The contraction formula below gives the result by removing successive pairs.

On the Euclidean span of the generators of this cycle the cyclic shift has one fixed direction and k orthogonal rotation planes with angles \(2\pi j/(2k+1)\), \(1\le j\le k\), using real and imaginary parts of the Fourier modes. For orthonormal u,v, conjugation by \(\cos(\theta/2)-uv\sin(\theta/2)\) rotates their plane by \(\theta\) and fixes its orthogonal complement by direct multiplication. This is a product of two unit vectors. The plane factors commute. Their product represents U up to the sign just described. Squaring its inverse removes that sign. Its scalar part after this squaring is
\(\prod_{j=1}^k\cos(2\pi j/(2k+1))\), since products from nonempty sets of mutually orthogonal planes have zero scalar part. Exactly \(k-\lfloor k/2\rfloor\) factors are negative. Comparing to the scalar part \((-1/2)^k\) of the canonical bracket of \(U^{-2}\) proves (3).

Apply (1) on the whole circle and on the relevant color to each pure sequence used to prove circularity. The identical factors and signs give the same quotient of barred endpoints. Since the other projections stay unchanged, multiplying the local quotients in (3) gives
\[
 \overline S^{-1}\overline F=(-1)^{L+c_1}\widehat G.
\]
For odd \(c_1\) this contradicts (2). This proves (A).

### Computing the general sign test

For an arbitrary all-odd discrepancy with o cycles, the additional unit in (B) can be tested in cubic time. Let \(\chi\) be the sign defined by \(\overline S^{-1}\overline F=\chi\widehat G\). It exists because both sides without the scalar sign are even products inducing G by conjugation. Take the scalar part of
\(\overline S^{-1}\overline F\widehat G^{-1}\).

For a product of r vectors \(v_1,\ldots,v_r\), r even, its scalar part satisfies
\[
 \operatorname{sc}(v_1\cdots v_r)
 =\sum_{j=2}^r(-1)^j (v_1\cdot v_j)
 \operatorname{sc}(v_2\cdots v_{j-1}v_{j+1}\cdots v_r).
\]
Commute \(v_1\) to the far right using \(xy+yx=2x\cdot y\) for vectors. The last term has the negative of the original scalar part, since the scalar part of a product AB equals that of BA, immediate on basis monomials. This proves the formula, with value 1 for an empty product.

Here \(r=3N-o-2\). Keep the word signs separately. For the bracket vectors in product order, take the skew matrix with upper entries \(2v_i\cdot v_j\), which are integers. The recurrence is exactly its Pfaffian expansion divided by \(2^{r/2}\). Only the sign ±1 after restoring the word signs is required. It therefore suffices to compute modulo 3. In the active matrix, move any nonzero entry of the first row to column 2, also swapping its corresponding rows and accounting for the permutation sign. For pivot b in position (1,2), multiply the running Pfaffian by b and continue on indices \(i,j>2\) with
\[
 a_{ij}\leftarrow a_{ij}-(a_{1i}a_{2j}-a_{1j}a_{2i})/b .
\]
Indeed, subtract multiples of the first two rows and the same multiples of the corresponding columns to isolate the leading skew block, preserving the Pfaffian by alternation. The final Pfaffian is nonzero modulo 3 by the sign identity. Hence a pivot always exists, and each b equals its own inverse. This gives \(O(N^3)\) small field operations and \(O(N^2)\) space.

### Counting one-cycle words at a certified distance

For an odd number \(m=2k+1\) of circular vertices, prescribe the current m-cycle S and vary the target m-cycle F. Each target gives one distinct ordinary permutation on \(m-1\) letters, by labeling in F order from the common zero anchor. Consider the targets with \(G=S^{-1}F\) also a single m-cycle. Write
\[
 \overline S^{-1}\overline F=\chi\widehat G,\qquad \sigma=(-1)^k\chi .
\]
The necessary test (B) says that \(\sigma=-1\) requires distance at least \(k+1\). For these one-cycle targets, let \(C_m\) be their total number, \(D_m\) the sum of their signs \(\sigma\), and \(H_m\) the number requiring that additional unit by the sign test. Then
\[
 C_m=\frac{2(m-1)!}{m+1},\qquad
 D_m=\frac{(m-1)!}{2^k},\qquad H_m=\frac{C_m-D_m}{2}. \tag{4}
\]
The first is the classical one-cycle count, a special case of the cycle-type enumeration discussed by Silva et al. I include a derivation for completeness.

#### Signed count by consecutive triples

Assume \(m\ge3\) and mark one of the m starting symbols x. Write \(y=Gx\), \(z=Gy\). Call the mark positive when x,y,z occur in that order in S. This refers to the order, independently of the sign \(\sigma\).

The total signed contribution of the other marks is zero. For this argument allow all S, then divide by \((m-1)!\) since relabeling preserves everything being counted. For a negative mark use the legal \(T=(x\,z\,y)\), replace S by \(ST\), keep F, and mark y. Indeed, if G has word \(x\,y\,z\,W\), the new discrepancy \(G'=T^{-1}G\) has word \(y\,x\,z\,W\). The cut reverses the relative cyclic order of its three symbols, so the new mark is negative. Repeating uses the inverse cut and recovers the original data.

The brackets are
\[
 \widehat G=\widehat T^{-1}[zW],\qquad
 \widehat{G'}=\widehat T[zW],
\]
so \(\widehat G=\widehat T\widehat{G'}\). Equation (1) shows that \(\chi\) changes sign. Here k stays fixed, so \(\sigma\) also changes sign. This proves the cancellation.

For a positive mark take \(T=(x\,y\,z)\). Now \(G'\) fixes x,y and has one remaining cycle \(zW\), possibly a singleton. Again \(\widehat G=\widehat T\widehat{G'}\). The sign \(\chi\) changes and the cost index drops by one, so the smaller state has the same \(\sigma\). Suppressing x and y preserves the quotient of the barred endpoints. For any new fixed point u the two cyclic orders have the same successor v there. Rotate each word to start at u,v. Removing u drops the same first factor \(v_{uv}\) and gives the same change to both word signs.

For fixed S there are \(m\binom{m-1}{2}\) choices of a positive triple. For each, after applying T and skipping x,y the current order on the remaining support is determined. **Any** one-cycle instance on this smaller order lifts uniquely. Extend its discrepancy H by fixing x,y and take \(G=TH\), \(F=(ST)H\). This G has word \(x\,y\,z\,W\) when H has word \(zW\). The target is a full cycle because x,y merely lengthen arcs of the smaller target. Conversely the mark recovers the triple and the contraction. This count proves
\[
 mD_m=m\binom{m-1}{2}D_{m-2}.
\]
Starting from \(D_1=1\) gives (4) for the signed sum.

#### Total count

Here is an exterior-algebra proof of the first identity in (4). Let V be the coordinate-sum-zero subspace of \(\mathbb R^m\). For a permutation P,
\[
 \det(I-P|_V)=m\,{\bf 1}_{P\text{ is an }m\text{-cycle}}.
\]
Indeed, \(\det(I-zP)\) on the full space is the product of \(1-z^\ell\) over its cycle lengths, and one divides by \(1-z\) before setting \(z=1\).

Average the action on \(\bigwedge^j V\) of a uniformly chosen m-cycle G. This average is scalar. To see it, on the full exterior power of \(\mathbb R^m\) every permutation-invariant linear operator has matrix entries in the ordered subset basis supported only on pairs of j-subsets differing by at most one replacement. If two symbols belong to one subset but not the other, transposing them forces a zero entry. The diagonal and the one-replacement pairs are each a single orbit up to the forced signs. Thus the commuting algebra has dimension at most two. For \(1\le j<m\) it contains the two nonzero complementary projections onto \(\bigwedge^j V\) and \({\bf1}\wedge\bigwedge^{j-1}V\), where \({\bf1}\) is the all-ones vector. This proves the scalar claim. The case \(j=0\) is immediate.

The trace of an m-cycle on \(\bigwedge^j V\) is \((-1)^j\), by the coefficients of \((1-z^m)/(1-z)\). The averaged operator is therefore \((-1)^j/\binom{m-1}j\) times the identity. Expanding the determinant of \(I-SG\) on V by these traces yields
\[
 \frac{m C_m}{(m-1)!}
 =\sum_{j=0}^{m-1}\frac{(-1)^j}{\binom{m-1}j}
 =m\int_0^1 ((1-x)^m+x^m)\,dx
 =\frac{2m}{m+1}.
\]
The integral follows from \(1/\binom{m-1}j=m\int_0^1 x^j(1-x)^{m-1-j}\,dx\) and summing the finite geometric series for odd m.

#### Exact distances by lifting

A positive-mark lift increases the odd-cycle lower bound by one and can be sorted by its defining move followed by the smaller path. Thus \(\sigma=-1\) and exact distance \((m-1)/2\) on \(m-2\) vertices lift to \(\sigma=-1\) and distance \((m+1)/2\) on m vertices. This gives explicit disjoint examples by prescribing the marked starting vertex at each stage. The remaining two marked vertices are then recoverable from the discrepancy, so the factor per lift is exactly \(\binom{m-1}{2}\).

Using the published [TD(16)=9 bound](https://arxiv.org/abs/2609.17493v3), all \(H_{17}=1,121,512,392,000\) such sign failures on 17 vertices have exact distance 9. Lifting successively to 19, 21 and 23 vertices by this fixed-root rule produces
\[
 H_{17}\binom{18}{2}\binom{20}{2}\binom{22}{2}
 =7,531,146,369,386,640,000
\]
distinct words on 22 letters of exact distance 12. This count uses neither TD(18) nor TD(20).

#### Allowing every positive mark

Let \(U_m\) count the instances among the \(H_m\) whose distance exceeds \((m+1)/2\). Write \(A_m(j)\) for the number of m-cycles G with j positive marks in the fixed current order S. Write \(B_m(j)\) for the same count restricted to G for which SG has **no fixed point**. For \(B_m\) we still allow SG to have several cycles. Every valid target here is included when \(m>1\).

Every positive mark on one of the \(U_m\) contracts to an instance among the \(U_{m-2}\). Otherwise the defining cut and the shorter path suffice. Thus for every integer \(1\le b\le m\),
\[
 bU_m\le m\binom{m-1}{2} U_{m-2}+\sum_{j=0}^{b-1}(b-j)B_m(j). \tag{5}
\]
Indeed, count these targets weighted by their numbers of positive marks. The first term bounds this weighted count by the lift bijection. Raising each weight below b to b costs at most the second term.

For \(A_m\), use the order \(S=(0,1,\ldots,m-1)\) and write G starting at 0. A triple of ranks is positive if exactly two of its three successive comparisons, including the wrap, are increasing. For a word with n nonzero symbols keep the ranks \(a,b',c\) of its first nonzero, penultimate and last symbols among \(1,\ldots,n\), and a count v of positive nonwrapping triples. At \(n=2\) the two states are \((1,1,2,1)\) and \((2,2,1,0)\). To append a new last value of rank r from 1 through \(n+1\), increase each previous rank at least r by one. The new state retains the updated a and c, adds r and increments v according to the newly completed triple. This generates each ranked word once by deletion of its last symbol. At the final length add the two tests \((b',c,0)\) and \((c,0,a)\). In the listing the counts by v are the digits of an integer in base \(2^{80}>22!\), so all updates are exact.

To obtain \(B_m\) use inclusion-exclusion on edges \(x\mapsto S^{-1}x\) of G. These are precisely the fixed points of SG. With \(m-n\) such edges selected, contract them into n nonempty blocks whenever \(n\ge1\). In cyclic S order they are intervals and in G each is traversed backwards. Other backwards edges may occur. For \(3\le n<m\) the collapsed G is an arbitrary n-cycle on the cyclically ordered blocks. Count a mark at the **center** y of its triple \(x,y,z\), which indexes the same m marks. Inside a block of length at least two, each center touches a backwards edge and is negative, since the endpoints of that edge are consecutive in S in the opposite order. A singleton center has its two neighbors in distinct other blocks, so its orientation is unchanged by expansion.

If j of the n centers were positive, exactly i of them must be singleton blocks to retain i positives. Choose them in \(\binom ji\) ways. After placing one vertex in every block and a second in the \(j-i\) other positive blocks, distribute the remaining \(m-n-j+i\) vertices among the \(n-i\) blocks free to grow. This gives \(\binom{m-j-1}{n-i-1}\) choices for \(i<n\), using zero for infeasible choices. For \(i=n<m\) there are no choices. Choose the first vertex in cyclic S order of a distinguished first block in m ways. Each expanded object, including its selected edges, has exactly n choices for this distinguished block.

Hence to obtain \(B_m(i)\), start with \(A_m(i)\) and for each \(3\le n<m\) with \(n>i\) add
\[
 (-1)^{m-n}\frac{m}{n}
 \sum_{j=i}^n A_n(j)\binom ji\binom{m-j-1}{n-i-1}.
\]
For \(n=0,1,2\) only \(G=S^{-1}\) is possible. The selected edges force the entire cycle except at most two joins, whose order is forced by cyclicity. These terms contribute \(\sum_{n=0}^2(-1)^{m-n}\binom mn\) at \(i=0\) only.

Using (5) from \(U_{17}=0\) and rounding down after division by b gives the following bounds.

| m | b | \(B_m(0),\ldots,B_m(b-1)\) in order | Upper bound on \(U_m\) |
|---:|---:|---|---:|
| 19 | 1 | 147254828440 | 147254828440 |
| 21 | 2 | 22933084025953, 127138101899130 | 380275517713318 |
| 23 | 4 | 4318564544647898, 26463572361787453, 121498077193125118, 407928021230227349 | 691998244122822517 |

Thus of \(H_{23}=46,558,949,417,220,240,000\) permutations that need at least 12 moves by (B), **at least 45,866,951,173,097,417,483 have exact distance 12**. This exceeds 4.08 percent of all \(22!\) permutations. No estimate of the maximum beyond the existing interval 12 to 13 follows. In particular (5) makes no claim that any unresolved word actually needs 13 moves.

If using the earlier 18-letter upper bound as an extra input, start instead from \(U_{19}=0\) and use b=1,2. This gives at least 46,480,477,328,779,754,231 exact-distance-12 words. With the supplemental 20-letter upper bound from #1182, start at \(U_{21}=0\) and use b=1. This gives at least 46,554,630,852,675,592,102. These are alternative lower bounds on the same set. The calculation from TD(16) uses neither of these extra inputs.

The integer-only listing td_marks.py checks both rank counts and fixed-point exclusion through eight letters by literal enumeration and computes all displayed bounds from the recurrences. The fixed-root argument and (4) do not depend on this calculation.

### Matching upper bounds for reverse projections

The small pair certificate in the appendix handles all odd sizes \(m,n\ge5\) with \(m+n\le22\) and the same parity of \(\lfloor m/4\rfloor,\lfloor n/4\rfloor\). It gives the pair cost \((m+n)/2=k_m+k_n+1\), saving one over separate reversals. The symbol \(k_m\) here means \((m-1)/2\).

For a pair of equal sizes m forming one run each on the projection, there is also an elementary schedule at every odd \(m\ge5\). Anchor at the first vertex of the first color and use natural labels. The induced desired word obtained from the two local discrepancies is
\[
 (0,\ m-1,\ldots,1,\ m,\ 2m-1,\ldots,m+1).
\]
Sort this word to the natural order by the m adjacent block exchanges \((j,j+2,j+m)\) for \(j=m,m-1,\ldots,1\), swapping the half-open slices starting at j and \(j+2\) and ending just before \(j+m\). After \(1\le u\le m-1\) steps the word is
\[
 (0,\ m-1,\ldots,u,\ 2m-1-u,\ldots,m,\ 1,\ldots,u-1,\ 2m-u,\ldots,2m-1),
\]
where the first two ranges descend, the last two ascend, and empty ranges are skipped. The initial exchange gives this at u=1. For \(u<m-1\) the next exchange moves the adjacent pair \(u,2m-1-u\), inserted immediately before \(2m-u\). At \(u=m-1\) the final exchange moves \(m-1,m\) behind \(1,\ldots,m-2\), giving the identity. Reverse this sorting path to attain the target in m moves.

Project onto any two colors to be paired. Neither can have more than two runs there, since skipping exterior vertices cannot increase the count. Use the equal-size schedule when applicable or the certified sequence on this projection, lifting by the same cut symbols. Its product is exactly the two required discrepancy factors, fixing the entire exterior. Every other color retains its projection and run count. In particular any color initially confined to a single run is still confined to one run when its pair is processed, so the equal-size schedule remains available. Already cleared vertices remain fixed in the discrepancy. Thus all pairs can be handled successively, then any singletons by their reverse formula. Leaving at most one unmatched color in each group realizes (A). For \(N\le23\), any pair fits unless it occupies the entire circle and has sum 23, which is impossible for two odd sizes. For arbitrary N the same argument works if all sizes are in \(5,7,9,11\).

Here are the certificate conventions. Let the current circle be the natural order on labels starting at 0. Arrange runs of lengths \(x,y,m-x,n-y\) alternating between the two colors, with \(x=m,y=n\) for one run each. Construct the target word f by following F from 0. Changing the root and subtracting the new first label, reversing both orders, or exchanging the two orders preserves distance. Reversing both uses the same undirected exchanges with the cuts at the opposite ends of the arcs. Exchanging the orders reverses a shortest path, and after relabeling replaces f by its inverse. The verifier generates every permitted composition and takes the least of these equivalent words.

The 135 pair records in the appendix give paths from each resulting word to the natural order. In each line the first string is that word and the second string codes cut triples, with A equal to 0, B equal to 1 and so on. The triple \(i<j<k\) swaps the half-open slices \([i,j)\) and \([j,k)\) in the current word with \(1\le i<j<k\le m+n\). The checker removes each word from the required set exactly once and verifies all 1,295 exchanges by literal list operations. No failed search is used.

### Counting reverse projections at 21 and 22 letters

These are counts of distinct targets with S fixed, before identifying symmetries. They are also counts of distinct permutations on \(N-1\) letters, by labeling each vertex with its F-rank from the zero anchor. The color supports can be recovered as the cycles of \(S^{-1}F\), so no unrecorded coincidence occurs.

| N | Unordered sizes | Targets | Exact distance |
|---:|---|---:|---:|
| 22 | 5,17 | 726 | 12 |
| 22 | 7,15 | 946 | 11 |
| 22 | 9,13 | 1,078 | 12 |
| 22 | 11,11 | 561 | 11 |
| 22 | 5,5,5,7 | 175,362 | 11 |
| 23 | 23 | 1 | 12 |
| 23 | 5,5,13 | 11,661 | 12 |
| 23 | 5,7,11 | 28,290 | 12 |
| 23 | 5,9,9 | 14,973 | 12 |
| 23 | 7,7,9 | 16,537 | 12 |

For at least two colors, label the colors temporarily and choose one or two runs \(r_i\) of each. Put \(R=\sum r_i\). Count linear lists of the R run colors with frequencies \(r_i\) and adjacent colors distinct including across the wrap. Each list has N choices of the first run start and \(\prod_i\binom{m_i-1}{r_i-1}\) choices of lengths. Divide by R because each actual coloring distinguishes any one of its R starts. Sum over run counts, then divide by factorials of multiplicities of equal sizes. For one color the sole target is the reverse. These computations give 1,804 words of distance 12 and 176,869 of distance 11 on 21 letters, and 71,462 words of distance 12 on 22 letters.

### Reproducing the lower and upper checks

The small-pair upper bounds use the finite pair certificate. The estimate from (5) uses td_marks.py. The sign identities, the fixed-root count and the other general claims require no numerical traversal. The Python scripts need only the standard library. Use assertions throughout.

~~~sh
python3 -IB td_marks.py
python3 -IB td_pairs_cert.py
python3 -IB td_pf.py
g++ -O3 -Wall -Wextra -pedantic -std=c++17 -ftrapv td_sign.cpp -o td_sign
./td_sign
~~~

The third script evaluates the Pfaffian sign and compares the reverse-pair values for sizes \(m,n\equiv1\bmod4\) through N=22. The C++ control multiplies integer Clifford monomials, keeping the normalization separately. It checks 70 legal-cut identities, 7,110 gain identities and 10,152 identities for neutral moves meeting two odd cycles through N=7. Against BFS on all circular orders through N=8 starting at N=3, the sign test improves the basic bound on 661 out of 3,464 all-odd cases without exceeding any true distance. The two sign implementations agree on the counts by size. The C++ test also checks 283 reverse pairs of sizes 1 modulo 4 at N=10 and 14.

## II. A divisor test for odd-cycle gains

### Orders, gains and supports

Let S and F be the current and desired circular successors, both N-cycles. Use rightmost-first composition and \(G=S^{-1}F\). A legal exchange cuts at x,y,z clockwise in S, swaps the arcs (x,y] and (y,z] and replaces S by ST for \(T=(x\,y\,z)\). Thus G becomes \(T^{-1}G\). Anchoring at zero gives ordinary adjacent block exchanges. Exchanging the roles of S and F preserves distance by reversing the sorting path and replaces G by its inverse. In the convention of Silva et al. the algebraic permutation \(FS^{-1}=SGS^{-1}\) is conjugate to G by the current successor. The two conventions agree on cycle lengths and induced cyclic orders.

A 2-move increases the number of odd cycles by two, counting fixed points. Call it qualifying if it also creates a fixed point. Each exchange gains at most two odd cycles. In a decomposition into two transpositions sharing a vertex, a gain of two by the first would require splitting an even cycle into odd cycles, placing the shared vertex on an odd cycle and preventing another gain by the second.

If G has any even cycle it has at least two, since G is even. Choose z on the second cycle and take the first vertex x of the first cycle after z, then \(y=Gx\). The legal cut (x y z) fixes x and joins the rest of its cycle to the second, producing another odd cycle. Hence a qualifying move exists.

Otherwise all cycles are odd. A cut meeting two or three cycles leaves at most two or one cycles there, respectively, so gains are internal to a single cycle C. Let \(S_C\) be the induced order, skipping other vertices. A cut in the opposite orientation to C keeps a single cycle. In matching orientation it splits C into the three forward gaps along C, measured in arrows. Thus a 2-move needs all three gaps odd. To qualify, one must be 1.

All fixed vertices can be suppressed throughout. On the retained vertices the induced orders satisfy \(F'=S'G'\) because F agrees with S outside them. A sorting sequence there lifts by using the same cut labels. The orders induced on retained vertices evolve by the same exchanges, and every suppressed vertex stays fixed in the discrepancy.

### Divisor test

Write C as \(+1\) modulo \(m=2k+1>1\). The following are equivalent.

1. No qualifying 2-move is supported on C.
2. \(S_C=C^{2a}\) for some positive divisor a of k.
3. \(C=S_C^{-d}\) for some positive divisor d of k.

The parameters satisfy \(ad=k\), as \(-2ad\equiv1\pmod m\).

By the gap test, a qualifying triple can be rotated to \((i,i+1,i+2j)\), \(1\le j\le k\). Thus in \(R=S_C^{-1}\) every vertex strictly between i and i+1 has odd forward C-offset from i. The endpoint i+1 does too. The first R-step from any i is therefore \(-2u_i\pmod m\) with \(1\le u_i\le k\).

Give this step length \(u_i\). The R-arc from i to i+1 has total length k. Indeed, if a running length D first exceeded k, it would be between \(k+1\) and \(2k=m-1\). Its C-offset \(2m-2D\) would be even. This is impossible anywhere on that arc including the endpoint. Thus \(D\le k\) and reaching i+1 requires equality.

The circle now has integer circumference \(\sum_i u_i=am\) since the total label change \(-2\sum_i u_i\) vanishes modulo m. Translation by k sends marker i to marker i+1, so the orbit length is m. Consequently \(am/\gcd(am,k)=m\). Since \(\gcd(m,k)=1\), a divides k. The m markers form an entire coset of the multiples of a, so every \(u_i=a\) and \(S_C=C^{2a}\). Conversely constant lengths \(a\mid k\) give only odd offsets through i+1, proving the test.

There are exactly \(\tau(k)\) such local orders on a fixed cycle. The reverse \(d=1\) is the unoriented case. The other powers of the natural order \(S_C\), with exponents \(m-d\), give the following rows.

| m | Exponents after omitting the reverse |
|---|---|
| 5 | 3 |
| 7 | 4 |
| 9 | 5, 7 |
| 11 | 6 |
| 13 | 7, 10, 11 |
| 15 | 8 |
| 17 | 9, 13, 15 |
| 19 | 10, 16 |
| 21 | 11, 16, 19 |
| 23 | 12 |

The rows through 17 other than 15 agree with the odd-length reduction table of Silva et al. Their additional support-clearing checks are a separate question.

In fact **no 2-move at all** is supported on C exactly for \(d=1\) or \(a=1\). Reversal is immediate. For \(a=1\) the forward span in \(C^2\) of an odd C-gap h is \((m+h)/2\). Three such spans sum to \(2m\), so the cut has opposite orientation. If \(a,d\ge2\), use C-gaps \(2a-1,2a-1,2a(d-2)+3\). Their first two forward spans in \(S_C\) are each \(d+1\), with \(2d+2<m\). Thus this is a legal 2-move with no fixed point.

### One cycle and a shortest stride schedule

To clear a support by exchanges entirely within it requires \(S_C C\) to be a full cycle. Restricted to that support the current order always remains cyclic, and the product of the applied cuts must be C. Conversely, if \(S_C C\) is a cycle it can be reached by adjacent swaps on the support. In the exceptional orders above the precise condition is \(\gcd(m,2a+1)=1\). This explains why the exceptional nine-cycle \(C=S_C^5\) cannot be cleared internally in any number of moves. There \(S_C=C^2\), so the required local target is \(C^3\).

If C is the only nontrivial cycle and no 2-move is available, reversal on C is impossible by that test. Thus \(S_C=C^2\), \(F_C=C^3\), and m is odd, at least 5 and coprime to 3. The distance is **\((m+1)/2\)**. From \(N-m+1\) odd cycles to N requires at least \((m-1)/2\) gains, and the first move cannot gain. The same argument applies to the local sorting problem whenever these orders occur on a support.

With \(C=+1\), the current and target orders are +2 and +3. In position-to-label notation these are the stride words \(p(i)=2\cdot3^{-1}i\bmod m\), including \(p(i)=7i\bmod19\). Start with the legal cut (0,1,3), fixing 0. Suppress 0. The resulting state H(m) has discrepancy \((1\ 2)(3\ 4\ \ldots\ m-1)\) and current order
\[
 (1,\ 5,7,\ldots,m-2,\ 3,\ 2,\ 4,6,\ldots,m-1).
\]
An increasing range with lower endpoint above the upper endpoint is empty. For \(m\ge11\), use three cuts. Each is clockwise in the preceding order and consecutive in its discrepancy cycle, hence fixes its first two vertices. Suppressing each newly fixed pair gives
\[
\begin{array}{ll}
 (3,4,5)&(1,\ 5,\ 2,\ 7,9,\ldots,m-2,\ 6,8,\ldots,m-1)\\
 (m-2,m-1,5)&(1,\ 5,\ 6,8,\ldots,m-3,\ 2,\ 7,9,\ldots,m-4)\\
 (m-3,5,6)&(1,\ 8,10,\ldots,m-5,\ 6,\ 2,\ 7,9,\ldots,m-4).
\end{array}
\]
The remaining discrepancy is \((1\ 2)(6\ 7\ \ldots\ m-4)\). Subtract three from every remaining label ≥6 and keep 1,2 unchanged. This is H(m−6). Finish H(5) by (1,2,4),(2,4,3), or H(7) by (1,2,4),(2,4,5),(5,6,3). Thus H(m) uses \((m-1)/2\) moves as required.

### Testing both sorting directions

Suppose neither direction has a qualifying 2-move. After suppressing fixed vertices, any cycle C with two consecutive vertices in the current circle must have
\[
 m\equiv1\bmod4,\qquad C=S_C^{-2},\qquad F_C=S_C^{-1}.
\]
Indeed the two divisor tests give \(S_C=C^{2a}\), \(F_C=C^{-2b}\) with \(a,b\mid k\). An edge of S internal to the support gives one point where \(F_C\) agrees with \(S_C C\), since \(F(C^{-1}x)=S(x)\) there. Both maps are powers of C, so they agree everywhere. Thus \(2a+2b+1\) is divisible by m and lies strictly between zero and \(2m\). Hence \(a+b=k\). Two positive divisors summing to k must both equal \(k/2\). This proves the claim. For a single component, this leaves exactly the global reverses with \(m\equiv1\bmod4\).

Now suppose there are exactly two nontrivial cycles A and B. Call a run a maximal string of a single color, using the supports as colors. There are r runs of each. Precisely two configurations can meet both tests.

* The colors alternate, have equal odd sizes and the full target is the reverse.
* Both sizes are 1 modulo 4, \(A=S_A^{-2}\), \(B=S_B^{-2}\), and \(r=1\) or 2.

To prove this, first suppose some A vertices are consecutive. We have \(F_A=S_A A\). Start at the first B vertex of any B run. Following F must exit B at the A vertex immediately after that same run, since the entry was from an A vertex whose successor under \(F_A=S_A A\) is exactly that exit. Equivalently the first-return map of \(S_B B\) on the B-run starts is the forward cyclic shift of those starts. Indeed, at an exit one simply skips the following A run. If every B vertex were isolated this would imply \(S_B B=S_B\), impossible. Thus B also has consecutive vertices, so \(S_B B=S_B^{-1}\). Its first-return map is the backward shift. Equality of forward and backward shifts forces \(r\le2\). Conversely, in that case both shifts agree. Both projected local targets are reverses, and the same run argument gives \(F_A=S_A^{-1}\), \(F_B=S_B^{-1}\), so both divisor tests hold.

Otherwise neither color has consecutive vertices. Write the order \(A_i,B_i,A_{i+1},B_{i+1},\ldots\) modulo the common size \(m=2k+1\). The discrepancy acts by shifts \(-d,-e\) on the two index sets with \(d,e\mid k\). Both induced target orders shift by \(1-d-e\). In the reverse problem the discrepancies shift by d,e, so the two tests give
\[
 d\equiv(d+e-1)d',\qquad e\equiv(d+e-1)e'\pmod m,\quad d',e'\mid k.
\]
Assume \(d\ge e\). Multiply the first congruence by \(2k/d'\) to obtain
\[
 (2k/d'+1)d+e-1=Lm,\qquad 1\le L\le d.
\]
The upper bound follows because the left side is at most \(md+e-1<m(d+1)\). Reducing modulo d gives \(L\equiv e-1\). If \(e>1\), this forces \(L=e-1\), hence \((2k/d'+1)d=2k(e-1)\), impossible by parity after division by d. Thus \(e=1\), so \(de'\equiv1\pmod m\). For \(d>1\) the inverse of d modulo m is \(m-2k/d>k\), impossible for \(e'\mid k\). Hence \(d=e=1\), giving the global reverse. Conversely the reverse on alternating colors of equal odd sizes has precisely these two cycles and passes both tests.

For a reverse on m circular vertices the Meidanis–Walter–Dias formula gives \(\lfloor(m-1)/2\rfloor+1\) exchanges for \(m\ge4\). This handles the single and alternating cases. In the two-run or one-run case clear A internally as a reverse, then B. During the first clearing, each original B run stays intact. Two or fewer such strings retain their cyclic order, so the induced B order is unchanged. The second clearing preserves the fixed A vertices. Consequently these instances need at most \((|A|+|B|)/2+1\) moves. Part I gives their exact distances whenever the two size parities there differ or the matching condition holds.

For example, with 23 circular vertices and no fixed points, a single discrepancy cycle always has a qualifying move in at least one direction. Exactly two nontrivial cycles cannot pass both tests on that odd size. This does not imply a twelve-move sorting sequence for every input. A qualifying move may create only one fixed point.

### Counting and finite checks

Take the natural current order with an even number N≥6 of vertices, no fixed points and exactly two discrepancy cycles. The configurations just classified require \(N=4h+2\). There is one alternating case. The one-run and two-run counts are respectively
\[
 N(h-1)/2,\qquad 2Nh(h^2-1)/3.
\]
Indeed, sum over ordered lengths \(4i+1,4(h-i)+1\), \(1\le i<h\), first labeling the colors and then dividing by two. At r runs of each color choose the starting position of a distinguished first A run, compose the two lengths into r positive parts each, and divide by r for the distinguished run. This gives N choices for r=1 and \(N(4i)(4h-4i)/2\) for r=2 before unlabeling. These choices really give full target cycles. For either color the local target is the reverse, hence an entire cycle. Its return map on the run starts is the forward shift since r≤2. Thus an F-walk entering a run at its start follows a local return segment and exits at the start of the next run of the other color in the original order. It visits all run starts and exhausts the local return segments.

The proofs in Part II need no enumeration. The following C++17 checks use assertions.

* `td_power.cpp` fixes the natural circular order and tries all 3,669,866 choices of a single cycle of each odd length 3 through 11. It computes odd counts directly after legal cuts, stopping once a qualifying move is found. It checks both the divisor criterion and the two forms with no 2-move. It also generates the exceptional orders of two cycles on every coloring up to N=18 with vertex 0 in the first color. Of 528,912 pairs of orders and colorings, 81,141 give full target cycles. Testing their inverse orders against the divisor criterion agrees with the two cases above. At N=18 the counts in order are 1, 27 and 720.
* `td_odd.cpp` ranges over every even discrepancy through N=10 without assuming a single component or a full target. It compares the no-2-move test against literal odd counts. For N=10 there are 1,814,400 even discrepancies, 11,569 with no 2-move, 1,622 of those with full target and 372 of those with exactly one nontrivial component. It then tests all 333 stride moduli \(5\le m\le1001\) coprime to 6, directly rotating adjacent blocks without suppressing fixed vertices. All 83,833 exchanges were legal and gave the claimed targets in the stated lengths.

~~~sh
g++ -O3 -Wall -Wextra -pedantic -std=c++17 td_power.cpp -o td_power
./td_power
g++ -O3 -Wall -Wextra -pedantic -std=c++17 td_odd.cpp -o td_odd
./td_odd
~~~

## III. Partial agreement with a fixed budget

### Formula

For a circular order with successor S and desired successor F on N vertices, G=S⁻¹F is even. Each legal exchange replaces S by ST for a clockwise three-cycle T. An exchange cuts after three vertices in cyclic order and gives each the old successor of the next. A sequence of at most k exchanges therefore makes a bond at x if and only if its product H satisfies H(x)=G(x). Dropping the clockwise constraint gives the following exact relaxation.

Let G be any even permutation of N elements, with k a nonnegative integer. Count fixed points as cycles of length one. Let its odd cycle lengths in nondecreasing order be s₁,…,sₒ and its even cycle lengths be e₁,…,eᵣ. The number r is even. Define
\[
 c_i=(s_i-1)/2,\qquad L=(N-o)/2,\qquad
 a(k)=\max\{0\le j\le o\mid\sum_{i=1}^j c_i\le k\}.
\]
Let B(k) be the maximum number of sources on which a product of at most k unrestricted three-cycles agrees with G.

* If k≥L, then B(k)=N.
* If k<L and a(k)<o, then B(k)=2k+a(k).
* Otherwise k<L and a(k)=o. Put D=2(L−k). Then B(k)=N−D, except that **one must subtract one** if D=2 or if all even cycles have length two and D≡2 mod 4.

In particular, a prefix of j exchanges with b current bonds on a path aiming for 2t bonds after t exchanges must have **at least 2j−b nontrivial odd cycles** whose costs (length−1)/2 sum to at most t−j, whenever 2j>b. Apply the formula to the current discrepancy and the remaining t−j moves. Fixed points cost zero. The parity exceptions can only tighten the necessary condition. A five-move search after two exchanges therefore requires three triangles if b=1, two triangles or a triangle and a five-cycle if b=2, and at least one odd cycle of length 3,5 or 7 if b=3. These are necessary tests. Legal clockwise cuts impose further constraints.

### Proof

For an even permutation P, its unrestricted three-cycle length is (N−o(P))/2, where o(P) counts odd cycles. Indeed a single three-cycle changes the odd-cycle count by at most two. View it as two transpositions sharing a vertex. A transposition increases the count by two only by splitting an even cycle into two odd cycles. The shared vertex is then on an odd cycle, so the second transposition cannot make a second such split. Applying the argument to the inverse bounds the decrease as well.

For attainability, an odd cycle (x₁ … x₂ᵤ₊₁) is the product (x₁ x₂ x₃)(x₃ x₄ x₅)…(x₂ᵤ₋₁ x₂ᵤ x₂ᵤ₊₁), with rightmost factor acting first. An even cycle similarly uses the initial odd cycle and one last transposition. Pair the remaining transpositions from disjoint even cycles using (a b)(c d)=(a c b)(a c d). This gives exactly the stated length.

Suppose H agrees at A sources. Let q be its number of odd cycles that are also cycles of G with every arrow identical. Every other odd cycle of H contains at least one of the N−A disagreeing sources. Thus
\[
 N-2k\le o(H)\le q+N-A.
\]
The q shared odd cycles cost at most k by the length formula, so q≤a(k). Consequently A≤2k+a(k). If k≥L take H=G. If a(k)<o, copy the cheapest a(k) odd cycles. Let h be the unused budget. By maximality, \(2h<s_{a(k)+1}-1\). Close the first 2h+1 points of that next cycle into their own cycle, fixing everything else still unused. This makes 2h more agreements and attains the upper bound.

It remains to handle a(k)=o and D>0. All odd cycles fit, and the total number E of vertices on even cycles is at least D. If D=2, agreement at exactly N−2 sources would make H⁻¹G a transposition, impossible for even H and G. Dropping the last factor from a shortest unrestricted three-cycle factorization gives N−3 agreements. This proves that exception.

If every even cycle of G is a transposition and D≡2 mod 4, equality at N−D would force q=o and equality in the odd-cycle count above. All unshared odd cycles of H would have exactly one disagreement each, and every even cycle of H would be entirely shared. On the remaining points G is a product of disjoint transpositions. A longer odd cycle with only one disagreement would contain two consecutive agreements, impossible for transpositions. Thus every unshared odd cycle must be fixed. The number of copied transpositions would be (E−D)/2, odd, contradicting evenness of H. To attain one fewer agreement, copy the odd cycles and (E−D)/2−1 transpositions. The omitted transpositions include at least two, say (a b),(c d). One last factor (a b c) gives exactly one additional agreement on these points and uses exactly the remaining budget.

For the ordinary case choose an even number h of even cycles in which to omit a total of D arrows. For 4 dividing D take h=min(r,D/2). For D≡2 mod 4 we now have D≥6 and at least one even cycle of length at least four. Take h=min(r,D/2−1), including a longest even cycle. In either case 2h≤D and the chosen lengths sum to at least D. Assign even omissions dᵢ between 2 and eᵢ to those h cycles totalling D, first assigning two each and distributing the rest in pairs up to each capacity. Copy all other cycles. On each chosen one, close a consecutive string of length eᵢ−dᵢ+1 into an odd cycle and leave its other points fixed. This creates eᵢ−dᵢ agreements. The untouched even cycles are even in number. The resulting H has length (N−o−D)/2=k and exactly N−D agreements.

### Independent checks and bounded application

As a check of the formula, I used one representative of each even cycle type up to N=23 and both orientations of every triple. Relabeling preserves unrestricted moves. On the resulting graph of types, start with the fixed-point count and replace each value by the maximum over itself and its neighbors for each of the next ⌊N/2⌋ budgets. All 30,828 comparisons on 2,921 types agreed with the formula. This check is supplementary to the proof.

Prepend zero, so N is the letter count plus one. Take the residual representatives emitted by @0thomas’s roots.cpp and confirmed by dual.cpp with both secondary parameters zero and M from 2 through 10. Here M is the maximum backward step over the two orderings as in #1182 §3. I searched both the input and its inverse, whose sorting distances coincide by reversing and inverting the factors. In the search for 2t bonds the code counts short odd cycles in four-bit fields, trying the cheapest first. If a proper prefix has already reached two bonds per move, a shorter test applies. The code can preserve new bonds by contracting them. Deleting the second point of a correct pair in both orders projects any exchange to an exchange or the identity and costs at most one final bond. Lifting restores at least one.

Each reported prefix is checked directly, so no completeness assertion about the path finder is required. Contract the 2t correct adjacencies it creates by treating each consecutive run as one symbol. Quotient exchanges lift by cutting at run ends, including when a run contains zero. I use TD(m)≤m/2+1 for m=6,8,10,12,14,16 from the earlier small cases and [the induction cited in #1182](https://github.com/0thomas/left-to-solve-biology/blob/79d8d8464b80f40b2b6e9ae55480dc43cee4ee6d/notes/transposition-diameter-s18/0thomas-1.md). Thus t moves and the smaller bound cost at most 11 or 12 respectively. Fifteen full paths are included directly. The two reverse-word paths use the pattern of #1182 §2.

| Letters | t=3 | t=4 | t=5 | t=6 | t=7 | Full path | Total |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 29725 | 8170 | 382 | 52 | 18 | 2 | 38349 |
| 22 | 12568 | 11580 | 643 | 95 | 23 | 13 | 24922 |

For reproduction use a fresh directory with roots.cpp, dual.cpp and compare.hpp from the [exact #1182 note](https://github.com/0thomas/left-to-solve-biology/blob/33bc4688e0a552760bcb840d3cc9836089a9a894/notes/transposition-diameter-s18/0thomas-2.md). Save the two listings in the appendix as td_gain.cpp and td_gain.py. With assertions enabled, g++ and Python 3.10+, run `python3 -IB td_gain.py`. The checker independently updates symbol positions and recovers each final bond count. It checks all 212,350 listed exchanges. The output SHA-256 values for concatenated path lines in increasing M order are

~~~
21 4e1bac5696de3a4bcc291e6c5861f6eff193eb2fcc8b5e51a272676b5b9ec049
23 f4b556d494710df543137b419d2690be25006178828ec0b30670158621d2e72a
~~~

## Appendix of verifiers and path certificates

### td_marks.py

~~~python
"""Positive-mark counts with a fixed-point exclusion. Python 3.10+, exact integers, assertions on."""
from collections import defaultdict
from itertools import permutations
from math import factorial,comb

def full_pairs(m):
    assert m%2 and m>0
    den = m+1
    all_cycles = factorial(m-1)
    assert 2*all_cycles%den == 0
    c = 2*all_cycles//den
    q = 2**((m-1)//2)
    assert all_cycles%q == 0
    d = all_cycles//q
    assert (c-d)%2==0
    return c,d,(c-d)//2

def pos(a,b,c):
    return int((a<b)+(b<c)+(c<a)==2)

def tiny(m):
    h = [0]*(m+1)
    g = [0]*(m+1)
    for p in permutations(range(1,m)):
        w = (0,)+p
        v = sum(pos(w[i-2],w[i-1],w[i]) for i in range(m))
        h[v]+=1
        if all((w[i]-w[i-1])%m!=m-1 for i in range(m)):
            g[v]+=1
    return h,g

def all_marks(M):
    # Pack the positive-mark generating polynomial with exact base B.
    # Every coefficient is bounded by the total (M-1)!.
    B = 1<<80
    assert factorial(M-1)<B
    dp = {(1,1,2):B,(2,2,1):1}
    out = {}
    for n in range(2,M):
        u = sum(z*B**(pos(b,c,0)+pos(c,0,a))
                for (a,b,c),z in dp.items())
        v = [u//B**j%B for j in range(n+2)]
        assert sum(v)==factorial(n) and v==v[::-1]
        out[n+1]=v
        if n==M-1:
            return out
        fresh = defaultdict(int)
        for (a,b,c),z in dp.items():
            for r in range(1,n+2):
                d,e = b+(b>=r), c+(c>=r)
                fresh[a+(a>=r),e,r]+=z*B**pos(d,e,r)
        dp = fresh

def exclude_fixed(m,h):
    g = h[m].copy()
    for n in range(3,m):
        d = m-n
        for i in range(n):
            # Among j positive blocks, just i must be singletons.
            a = m*sum(h[n][j]*comb(j,i)*comb(m-j-1,n-i-1)
                      for j in range(i,n+1))
            assert a%n==0
            g[i] += (-1)**d*(a//n)
    g[0] += sum((-1)**(m-n)*comb(m,n) for n in range(3))
    total = sum((-1)**d*comb(m,d)*factorial(m-d-1) for d in range(m))
    assert min(g)>=0 and sum(g)==total+(-1)**m
    return g

def upper(m,old,b,h):
    weight = m*comb(m-1,2)*old
    excess = sum((b-j)*h[m][j] for j in range(b))
    return (weight+excess)//b

if __name__=='__main__':
    h = all_marks(23)
    g = {m:exclude_fixed(m,h) for m in h}
    for m in range(3,10):
        assert (h[m],g[m])==tiny(m)
    u = 0
    lifts = full_pairs(17)[2]
    for m,b in ((19,1),(21,2),(23,4)):
        c,d,f = full_pairs(m)
        lifts *= comb(m-1,2)
        u = upper(m,u,b,g)
        print(m,'low',g[m][:b],'C D H',c,d,f,'U',u,'certified',f-u)
    assert lifts==7531146369386640000
    assert f==46558949417220240000 and f-u==45866951173097417483
    assert 10000*(f-u)>408*factorial(22)
    print('fixed roots',lifts)
    print('if TD(18)<=10', f-upper(23,upper(21,0,1,g),2,g))
    print('if TD(20)<=11', f-upper(23,0,1,g))
~~~

### td_pairs_cert.py

~~~python
witnesses="""
AEDCBFJIHG CFJBIKDHJEIKCFJ
AEIDCBJHGF CDGDHKCFHDGIBEH
AEJHDCBIGF DHJBDKCFIBDHCGJ
AGCJFEBIHD CEHDHKCEHBDGBHJ
AEDCBFLKJIHG IJKCFLBFJDIMBFICHL
AEKDCBLJIHGF CHIEHJBILDIMCFIDHJ
AELJDCBKIHGF CDIDGJBILDIMCFIDHJ
AELKIDCBJHGF EJKDGJBFKDHLCFKDJM
AFDLKJIHECBG DEMCFJDILCFIBHKEHI
AGCLFEBKJIHD IJKFHMCIMFIMDHLBFK
AHDCLGFBKJIE EIJBILCGLGJMDHLGJM
AGFEDCBHNMLKJI CHMBDIEINDFKCEJBDICHO
AGMFEDCBNLKJIH MNOFGHBHLEGMDGLCEKEJO
AGNLFEDCBMKJIH CNOBFGFJMBFKDJNCFJDIO
AGNMKFEDCBLJIH DELBIJDHLCEKDJNGKOFHL
AICNHGFEBMLKJD CDJBHOFINEGLDGKEJODHK
AIDNHGFCMLKJEB EFGCDIGLOCGMBELEKNGJO
AJEDNIHGCMLKFB HINJKLDLOBFJDGMCHKDFO
AEDCBFRQPONMLKJIHG CFNBELCKRBEKFJSEHPDGNEMOCFN
AEQDCBRPONMLKJIHGF EJRDKNEMSCJQIMRHLOINSEKRBKN
AERPDCBQONMLKJIHGF DKNFIOEJMCFLFJSJMPCKODNQBFI
AERQODCBPNMLKJIHGF BHMDISCGQIORGJPFJNEHKFJODGN
AERQPNDCBOMLKJIHGF CHQKPRLOSJMRGKQDLOFIPCHOBIL
AERQPOMDCBNLKJIHGF BJRILSGJRFNPGJQEHPDGNEMOCDO
AERQPONLDCBMKJIHGF DGNBHOFJREHOJNSILPDGJCDNDHM
AFDRQPONMLKJIHECBG CLQEJSCMPEGRBJQDNRCFIDHQBEP
AGCRFEBQPONMLKJIHD BGLCHQFPSDHPJMSINQGJPFJNILO
AHDCRGFBQPONMLKJIE JMPGKOHNQJMRKQSDLOFISCMRBFL
AIDRQPONMLKHCBJGFE KNPBLODMQBEJDNRGPSEHRDNPEHQ
AIHGFEDCBJRQPONMLK JLSIKRHJQGIPFHOEGNDFMCELBDK
AIQHGFEDCBRPONMLKJ FLSEHNCFMBDLCKQHORBJMDJNEMP
AIRPHGFEDCBQONMLKJ ELRBJLCKMBQSFNPGOQHPRIPSCKR
AIRQOHGFEDCBPNMLKJ BLPEIQDGNCHMDLRIQSGJRNPSEOR
AIRQPNHGFEDCBOMLKJ GNRJQSBJNEMOFNPGNQIPRJQSCKR
AJDRQPONMLICBKHGFE KMPBKODNQCFJCNRFPSDGRCMPEHQ
AKCRJIHGFEBQPONMLD DHKEJNBFMFKRELNFMSDGRCGPJNS
AKDRJIHGFCQPONMLEB IQRDIMFLSBLQDHMKPRLQSHMRLPS
AKDRQPONMJCBLIHGFE JKOBKODMPCEODLQHNREJQFPSDGR
AKERJIHGDQPONMLFCB HMQDKOFKRBGQGKSCFQBFOBGMEHP
ALEDRKJIHGCQPONMFB KNSDNQBEJEORGISFKNEGJFIOEIM
ALFERKJIHDQPONMGCB DIKDPQFKRCKOBKQCFRGQSBHRKNS
AMGFERLKJIDQPONHCB JMPEKOFNRDHNGKOFLQEPSBGMGIN
AEDCBFTSRQPONMLKJIHG CFPBJNEKOFNRGQUDIMELTCHQBIMCHP
AESDCBTRQPONMLKJIHGF GNRJOSCKRBMPDGQCLOHPTKOUDNTQRS
AETRDCBSQPONMLKJIHGF LMNBGODKTCGSFJQEJNFLRINUHLQDIP
AETSQDCBRPONMLKJIHGF CTUBIODKUEKOCFNDMTCGLDKQCHKDJR
AETSRPDCBQONMLKJIHGF DINBDMCMPKOTEIMFLQHMUGKRDIQGHI
AETSRQODCBPNMLKJIHGF BJPDKRJNSFMQIMRGLTCLSEOUDHPQRS
AETSRQPNDCBOMLKJIHGF BKTJMUIPSJNTHKSEIRCMPEIQDFNMOP
AETSRQPOMDCBNLKJIHGF DEFBLRCQTHMUGLQJOTEMPKNRFLQDJN
AFDTSRQPONMLKJIHECBG EFGCMSFKULOREJNFMPGOTDHRCKOBIM
AGCTFEBSRQPONMLKJIHD FLUEIPFNTKOUDLTKMUJPTCKSBJOMNO
AGFEDCBHTSRQPONMLKJI BGSCGOEHNFMTDGSFKQEIMFLTCHPDOU
AGSFEDCBTRQPONMLKJIH GHIBGNFJTEMQHORFIQGLSDHRFOUEHM
AGTRFEDCBSQPONMLKJIH GHIBINEIUDKRGNSCHRINTHKPEIOJMP
AGTSQFEDCBRPONMLKJIH GORIMSHMPIOTDJSBKPEHTCHRDPUDEF
AGTSRPFEDCBQONMLKJIH JKLBJTKNUJOSHPTFISEJQDGNHLREIL
AGTSRQOFEDCBPNMLKJIH IJKBFIBLNEJOCHKINRJQTLOUDMTJRU
AGTSRQPNFEDCBOMLKJIH BMNCEKDJTCGOIMUHLRFIQELODFJEIP
AHDCTGFBSRQPONMLKJIE HNRKNSGJUDJOEMTKRUDIPCOTBFLQRS
AHFTSRQPONMLKJGEDCBI BCTBJPEJUDGQEPTCKSBFLCKODNRGJS
AHGETSRQPONMLKJFDCBI GJMHLRFIQGLOCHNFLUBMQEITCLREFH
AICTHGFEBSRQPONMLKJD BEFHKUDPTBGKDISJOUHOSGJMHLTGJQ
AIDTHGFCSRQPONMLKJEB FKOCIQEMUDHNCFRJMQKPSDLTBJQBEF
AIDTSRQPONMLKHCBJGFE CFPDOUCFKFJTEIQDHNFLOEGNBFMOPQ
AIHGFEDCBJTSRQPONMLK BIQGKTFJQKPUJMQKPTCHPDOSMQUENT
AISHGFEDCBTRQPONMLKJ GJQFLOGNRCHQBINCILDKSKOTHMSJTU
AITRHGFEDCBSQPONMLKJ OPQDKNBDIDHOCIMDLQEPSGJTFORGQU
AITSQHGFEDCBRPONMLKJ GJPDHOHLQLORGMQBENELSCKQCLUJKL
AITSRPHGFEDCBQONMLKJ STUEMOBEJEIPCJMDLQEPSGKUFNRGQT
AITSRQOHGFEDCBPNMLKJ EKNFMQBGPCFNEITDIQJOUIKQHKPSTU
AJDCTIHGFBSRQPONMLKE BFGDSUFKSBGRFJPDGOCJMDLTKPUCFR
AJDTSRQPONMLICBKHGFE BHNEKTDKOFJSCGRBEOEIPKNQCJQETU
AJEDTIHGCSRQPONMLKFB BTUFGLHLUEISCNQJMRGKQLORHMQEKO
AJHTSRQPONMLIGFEDCBK HIJCJOEJUBNREJTCLQDKOENRDGKEJS
AJIGTSRQPONMLHFEDCBK GHICFUBMSGPRHQTCISBKNCLTBFLCKS
AJIHFTSRQPONMLGEDCBK JKLELQGLUFJQDIRCINBJQILPJOTCKS
AKCTJIHGFEBSRQPONMLD DIMELOGJPFKNGMQHPUCJOEGIBENLMN
AKDTJIHGFCSRQPONMLEB MNOIOTCLPFIUDNTBGMGORINSHLOINR
AKDTSRQPONMJCBLIHGFE CGNFKSEKOGKTFLQEGLDMSBERCHPETU
AKEDCTJIHGBSRQPONMLF INUFJTDGSLQUEMTCNUBGRFOTJQUGHI
AKETJIHGDSRQPONMLFCB KLMIJTCPTELUDGQFPTILUDJTMRUBEN
AKFEDTJIHCSRQPONMLGB BTUCDIEISFQUNQTIOSLQTJMSDMQCFI
ALDCTKJIHGFBSRQPONME OPQBLODHQCFNGMUFLPDKNFJOCJMEJN
ALDTSRQPONKCBMJIHGFE BMQCLSILTEJSDJOENUCGQGPTDINEFU
ALEDTKJIHGCSRQPONMFB OPQJLTDQTFLUCHQDPTGKUCHSMQUBDN
ALFEDCTKJIHBSRQPONMG FKPBGODGSCNQDLTCJMDHSERUJOUJKL
ALFETKJIHDSRQPONMGCB NOPEFLINTNRUKOSHLRGLODHNBGLFHM
ALGFEDTKJICSRQPONMHB DOTCGJEHKDFJEIOHKRBMQCKSJMTBTU
AMEDCTLKJIHGBSRQPONF FKODGNFLQEGPGMRBHQELSKQTFTUQRS
AMFEDTLKJIHCSRQPONGB KNTELSKQTFLSDKUCGOBIMEHNCRTGHO
AMFTLKJIHESRQPONGDCB BEFEHLBFKCJSHOUBMQDKOENSCGNFMR
AMFTSRQPOLEDCBNKJIHG MNOBMTHLUDOSEMTGNRFILGMSEHPKNS
AMGFETLKJIDSRQPONHCB CQRBEICHMEJUBOTENTDGJEISDKPCKR
AMHGFEDTLKJCSRQPONIB BTULOUIJUHLSCNQEJMGJNFILGKOHNR
ANGFEDTMLKJICSRQPOHB CRSBHJFRUBHSHNUFNSEHLFKRDLQCFJ
ANHGFETMLKJDSRQPOICB KQSDLRFKTNRUGOSBHNGLOILPFGURST
AGFEDCBHVUTSRQPONMLKJI CHPBKLINSBJRGPUCHTFQVJSWGLQHPVEJQ
AGUFEDCBVTSRQPONMLKJIH FPTIQUCJSBHNDMQGNRHQVLRWFNVBCDRST
AGVTFEDCBUSRQPONMLKJIH HPTKQUDLTBIOCNRFOSGRVJPWEMVFUVHIW
AGVUSFEDCBTRQPONMLKJIH IPUMRVDNUBINCMSGPTHSWKSVFLTLMNDEF
AGVUTRFEDCBSQPONMLKJIH JRVFMSBHNCMRJPTKSWGMQHPVFLRDEFQST
AGVUTSQFEDCBRPONMLKJIH FJRBHQCOUKOTGRVJSWHLRIQVFLRCDEJKL
AGVUTSRPFEDCBQONMLKJIH HOPJKLBNSDLVMSWEOSFRVHLTGMQCHODNU
AGVUTSRQOFEDCBPNMLKJIH EFGLMNBNSDMVLRWEOSFQVIMTHLQCIPEOU
AHFVUTSRQPONMLKJGEDCBI HLUFKRGQWCLPFMRGQVKSWELVBJPCDESTU
AHGEVUTSRQPONMLKJFDCBI TUVFGHDLTINWCQTINVHLRBIQFMSKOTHLS
AICVHGFEBUTSRQPONMLKJD GHIOPQBIOCIUDLPEOSHNTISWDLTKOUGLT
AIDVHGFCUTSRQPONMLKJEB QRSHVWBHODJUEKPFOSIPTJSWEMTJOUGKT
AJDCVIHGFBUTSRQPONMLKE HQUKRVELUBJPDJVCIMFJNGMUEMSPQRBSW
AJEDVIHGCUTSRQPONMLKFB DEJBEFGOVDLQGKWJNVIMSBJRFMTLPUIMT
AKEDCVJIHGBUTSRQPONMLF JQWELSFRVDHOENUCNSBFPENRHOWCTUJVW
AKFEDVJIHCUTSRQPONMLGB IOWEKSFRVDHREQUCLSBGOFLQJNWBGHMNO
AKJIHGFEDCBLVUTSRQPONM CLMLNWKMVJLUIKTHJSGIRFHQEGPDFOBEN
AKUJIHGFEDCBVTSRQPONML IQUCJTBHOCNRFOSGRVJRWELTDJNBTUTVW
AKVTJIHGFEDCBUSRQPONML GLRBHQELVDLPEOTHQUCITIOWHLRTUWFGH
AKVUSJIHGFEDCBTRQPONML HMRBIQEMSJOTDMQEPUHPTCISGPWGHILMN
AKVUTRJIHGFEDCBSQPONML FNRBGQDOTGPUEJSMQTFNVCITGRWNOPJRS
AKVUTSQJIHGFEDCBRPONML FNRBHNCMQIOTDJSFOUKRVGMTHSWJQROPQ
ALFEDCVKJIHBUTSRQPONMG KQWDLVCGOIMUDJTGLRBKPCJSJOWCDEKVW
ALGFEDVKJICUTSRQPONMHB CDUBVWJOWGNUCLPHLTDRVGSWEIQFPVKPW
AMCVLKJIHGFEBUTSRQPOND BMVDMVLNWCSWFOQGPRHQSIRTJSUKTVLUW
AMDVLKJIHGFCUTSRQPONEB NOPBEFKPVELTDHLGRWBKTFQVJOWENTJOU
AMEVLKJIHGDUTSRQPONFCB HIJMNOKPVDOSENWBMSEMRFQUIPWEKRKOS
AMFVLKJIHEUTSRQPONGDCB OPQUVWIOTCLPFLUDIMEKTHPWBMTGPVLNW
AMFVUTSRQPOLEDCBNKJIHG JKLBPQCHNFKVENSGLWFMSDNVCGMDLQEPU
AMHGFEDVLKJCUTSRQPONIB CDUIJKKQWGMSBJOIMRDPTGQUEIPFOVLQW
ANEDVMLKJIHGCUTSRQPOFB JQUEKTIRVFJUJSWBMTFKOGNVNTWEFVCDH
ANFEVMLKJIHDUTSRQPOGCB OPQFGHLNVDMUCHMESWBHTIRVLPWGPUKPV
ANFVUTSRQPMEDCBOLKJIHG DVWBPQDIOGLVCKSHPWFQUIMVEPTHNUDHS
ANGFVMLKJIEUTSRQPOHDCB BFGQRSKNUEPSFMVHMRISWGKRBHQGMSLPU
ANIHGFEDVMLKCUTSRQPOJB EFGBVWCNSEJVDIRKOUEMTGJQFKOGNWFKQ
AOGFEVNMLKJIDUTSRQPHCB CDTBFGKOUEOSJPTHRVKQWIOUBJTFNVMSW
AOHGFVNMLKJEUTSRQPIDCB LOUEMTIRWFJVBHPHLPIOSKQWJNRFGVBCD
APIHGFVONMLKEUTSRQJDCB UVWCRSGIWFNVBKPFJQDKULRUIMTELRJPS
"""
from itertools import combinations_with_replacement, permutations, product
from collections import Counter
from math import factorial, prod

def key(f):
    # Reanchor, reverse both orders, or interchange the orders.
    n = len(f)
    p = [f.index(i) for i in range(n)]
    return min(tuple(s*(g[(j+s*i)%n]-g[j])%n for i in range(n))
               for g in (f,p) for s in (1,-1) for j in range(n))

def target(a,b,x,y):
    # Natural S. The starts are at 0 and x for the first two runs.
    n = a+b
    A = list(range(x))+list(range(x+y,a+y))
    B = sorted(set(range(n))-set(A))
    assert len(A)==a and len(B)==b
    f = [-1]*n
    for c in (A,B):
        for j,u in enumerate(c):
            f[u] = (c[j-2]+1)%n
    w = [0]
    while len(w)<n:
        w.append(f[w[-1]])
    assert sorted(w)==list(range(n)) and f[w[-1]]==0
    return w

def verify():
    expected = set()
    for n in range(10,23,2):
        for a in range(5,n-4,2):
            b = n-a
            if (a//4+b//4)%2:
                continue
            expected.add(key(target(a,b,a,b)))
            for x in range(1,a):
                for y in range(1,b):
                    expected.add(key(target(a,b,x,y)))
    visits, paths = 0,0
    for line in witnesses.strip().splitlines():
        f,t = [[ord(c)-65 for c in w] for w in line.split()]
        expected.remove(tuple(f))
        assert 2*len(t)==3*len(f)
        paths += 1
        for h in range(0,len(t),3):
            i,j,k = t[h:h+3]
            assert 1<=i<j<k<=len(f)
            f[i:k] = f[j:k]+f[i:j]
            visits += 1
        assert f==list(range(len(f)))
    assert not expected and paths==135
    print('pair witnesses',paths,visits)

def count(m):
    if len(m)==1:
        return 1
    z = 0
    for r in product((1,2),repeat=len(m)):
        colors = [j for j,a in enumerate(r) for _ in range(a)]
        h = sum(all(w[j-1]!=w[j] for j in range(len(w)))
                for w in set(permutations(colors)))
        q = sum(m)*h*prod(b-1 for a,b in zip(r,m) if a==2)
        assert q%sum(r)==0
        z += q//sum(r)
    div = prod(factorial(t) for t in Counter(m).values())
    assert z%div==0
    return z//div

if __name__=='__main__':
    verify()
    for n in (22,23):
        c = Counter()
        for t in range(1,n//5+1):
            for m in combinations_with_replacement(range(5,n+1,2),t):
                if sum(m)!=n:
                    continue
                d = (n+1)//2+(0 if t%2 else sum(b//4 for b in m)%2)
                q = count(m)
                c[d]+=q
                print(n,m,q,d)
        print(n,sorted(c.items()))
~~~

### td_pf.py

~~~python
"""Exact all-odd sign test in the three-element field. Python 3, assertions on."""
from itertools import combinations, permutations

def pf3(a):
    n = len(a)
    assert n % 2 == 0
    t = 1
    for i in range(0,n,2):
        j = i+1
        k = next(k for k in range(j,n) if a[i][k])
        if k != j:
            a[j],a[k] = a[k],a[j]
            for row in a:
                row[j],row[k] = row[k],row[j]
            t = -t
        b = a[i][j]
        t = t*b % 3
        # In F_3 every nonzero pivot equals its inverse.
        for u in range(j+1,n):
            p,q = b*a[i][u], b*a[j][u]
            if p or q:
                for v in range(u+1,n):
                    h = (a[u][v]-p*a[j][v]+q*a[i][v]) % 3
                    a[u][v],a[v][u] = h,(-h)%3
    return t%3

def sign_test(f):
    # S=(0,1,...,n-1). f is the desired cycle in word order.
    n = len(f)
    w = list(range(n))
    assert f[0] == 0 and sorted(f) == w
    g = [None]*n
    for i,x in enumerate(f):
        g[x] = (f[(i+1)%n]-1)%n
    seen = set()
    cycles = []
    for x in w:
        if x in seen:
            continue
        c = []
        while x not in seen:
            seen.add(x)
            c.append(x)
            x = g[x]
        if len(c)%2 == 0:
            return None
        cycles.append(c)
    def path(v):
        return list(zip(v,v[1:]))
    edges = path(w)[::-1]+path(f)+[e for c in cycles for e in path(c)[::-1]]
    r = len(edges)
    mat = [[0]*r for _ in edges]
    for i,(x,y) in enumerate(edges):
        for j in range(i+1,r):
            u,v = edges[j]
            a = (int(x==u)-(x==v)-(y==u)+(y==v)) % 3
            mat[i][j],mat[j][i] = a,(-a)%3
    inv = sum(x>y for x,y in combinations(f,2))
    residue = (pf3(mat)*(-1)**(inv+r//2))%3
    assert residue in (1,2)
    value = 1 if residue == 1 else -1
    lower = (n-len(cycles))//2
    return value, lower, lower+int(value!=(-1)**lower)

def pairs(n):
    all_f = set()
    for m in range(5,n-4,4):
        l = n-m
        for a,b in [(m,l)]+[(x,y) for x in range(1,m) for y in range(1,l)]:
            order = list(range(n))
            A = order[:a]+order[a+b:m+b]
            B = order[a:a+b]+order[m+b:]
            g = [None]*n
            for c in (A,B):
                for j,u in enumerate(c):
                    g[u] = c[j-2]
            for t in range(n):
                f = [0]
                while len(f)<n:
                    f.append((g[(f[-1]+t)%n]+1-t)%n)
                assert len(set(f))==n
                all_f.add(tuple(f))
    return all_f

if __name__=='__main__':
    for n in range(3,9):
        tests = [sign_test((0,)+v) for v in permutations(range(1,n))]
        tests = [r for r in tests if r is not None]
        print(n,len(tests),sum(a<b for s,a,b in tests),flush=True)
    for n in [10,14,18,22]:
        h = (n-2)//4
        f = pairs(n)
        assert len(f)==n*(h-1)//2+2*n*h*(h*h-1)//3
        for w in f:
            assert sign_test(w)[0]==(-1)**h
        print(n,len(f),(-1)**h,flush=True)
~~~

### td_sign.cpp

~~~cpp
#include <algorithm>
#include <cassert>
#include <iostream>
#include <map>
#include <numeric>
#include <vector>
using namespace std;
using W=vector<int>;
using Cycles=vector<W>;
W identity(int n){W w(n);iota(w.begin(),w.end(),0);return w;}
int sign(const W&w){
 int s=1;
 for(int i:w)for(auto j=w.begin();*j!=i;++j)if(*j>i)s=-s;
 return s;
}
// Integer numerator, denominator (sqrt(2))^d.
struct Poly {
 int d=0;
 W a,b;
 explicit Poly(int n):a(1<<n),b(1<<n){a[0]=1;}
 void v(int x,int y) {
  ++d;
  fill(b.begin(),b.end(),0);
  for(int u=0;u<int(a.size());++u)if(a[u]){
   int t=a[u];
   b[u^(1<<x)]+=__builtin_parity(u>>(1+x))?-t:t;
   b[u^(1<<y)]+=__builtin_parity(u>>(1+y))?t:-t;
  }
  swap(a,b);
 }
 void cycle(const W&c){for(int i=1;i<int(c.size());++i)v(c[i-1],c[i]);}
 void cycles(const Cycles&u){for(const auto&c:u)cycle(c);}
 void bar(const W&c){cycle(c);if(sign(c)<0)for(int&t:a)t=-t;}
 int ratio(const Poly&other) const {
  if(d<other.d)return other.ratio(*this);
  assert(a.size()==other.a.size()&&!((d-other.d)%2));
  int f=1<<((d-other.d)/2),s=0;
  for(int i=0;i<int(a.size());++i){
   long long y=1LL*f*other.a[i];
   if(!s&&y)s=a[i]==y?1:-1;
   assert(a[i]==s*y);
  }
  assert(s);return s;
 }
};
Cycles odd(const W&g){
 W seen(g.size());
 Cycles out;
 for(int i:identity(g.size()))if(!seen[i]){
  W c;int j=i;
  do{seen[j]=1;c.push_back(j);j=g[j];}while(j!=i);
  if(c.size()%2==0)return {};
  out.push_back(c);
 }
 return out;
}
W target(const W&g){
 W w;int j=0,n=g.size();
 do{w.push_back(j);j=(g[j]+1)%n;}while(j);
 if(int(w.size())<n)return {};
 return w;
}
template<class F>void cuts(int n,F go){
 for(int x=0;x<n;x++)for(int y=x+1;y<n;y++)for(int z=y+1;z<n;z++)go(x,y,z);
}
void changes(int n){
 auto s=identity(n),g=s;
 int legal=0,gain=0,mixed=0;
 cuts(n,[&](int x,int y,int z){
  auto q=s;rotate(q.begin()+x+1,q.begin()+y+1,q.begin()+z+1);
  Poly a(n),b(n);
  a.bar(s);a.cycle({x,y,z});b.bar(q);
  assert(a.ratio(b)==-1);++legal;
 });
 do{
  auto c=odd(g);if(c.empty())continue;
  W col(n);int k=0;
  for(auto&u:c){for(int x:u)col[x]=k;++k;}
  cuts(n,[&](int x,int y,int z){
   W p=g;
   for(int&i:p){if(i==x)i=z;else if(i==y)i=x;else if(i==z)i=y;}
   auto d=odd(p);
   bool up=d.size()==c.size()+2;
   bool neutral=d.size()==c.size()&&(col[x]!=col[y]||col[x]!=col[z]);
   if(!up&&!neutral)return;
   Poly a(n),b(n);a.cycles(c);b.cycle({x,y,z});b.cycles(d);
   assert(a.ratio(b)==(up?1:-1));gain+=up;mixed+=neutral;
  });
 }while(next_permutation(g.begin(),g.end()));
 cout<<"cuts "<<n<<" "<<legal<<" "<<gain<<" "<<mixed<<endl;
}
void distances(int n){
 W s=identity(n);
 map<W,int>d{{s,0}};vector<W> q{s};
 int count=0,strict=0;
 for(size_t i=0;i<q.size();i++){
  W f=q[i],g(n);
  int dist=d.at(f);
  for(int x=0;x<n;++x)g[f[x]]=(f[(x+1)%n]+n-1)%n;
  auto c=odd(g);
  if(!c.empty()){
   int t=(n-int(c.size()))/2;
   Poly a(n),b(n);a.bar(s);a.cycles(c);b.bar(f);
   int extra=a.ratio(b)!=(t%2?-1:1);
   assert(t+extra<=dist);++count;strict+=extra;
  }
  cuts(n,[&](int x,int y,int z){
   W u=f;rotate(u.begin()+x+1,u.begin()+y+1,u.begin()+z+1);
   if(d.emplace(u,dist+1).second)q.push_back(u);
  });
 }
 cout<<"BFS "<<n<<" "<<q.size()<<" "<<count<<" "<<strict<<endl;
}
void pairs(int n){
 W s=identity(n);int h=(n-2)/4;
 int cases[3]={};
 for(int m=5;m<=n-5;m+=4){
  W bits(n);fill(bits.begin()+m,bits.end(),1);
  do{
   if(bits[0])continue;
   int r=0;W rows[2],g(n);
   for(int j:s){
    r+=!bits[j]&&bits[(j+1)%n];
    rows[bits[j]].push_back(j);
   }
   if(r>2)continue;
   for(auto&u:rows){int k=u.size();for(int j=0;j<k;++j)g[u[j]]=u[(j+k-2)%k];}
   auto c=odd(g);auto f=target(g);
   assert(c.size()==2&&int(f.size())==n);
   Poly a(n),b(n);a.bar(s);a.cycles(c);b.bar(f);
   assert(a.ratio(b)==(h%2?-1:1));++cases[r];
  }while(next_permutation(bits.begin(),bits.end()));
 }
 assert(cases[1]==n*(h-1)/2&&cases[2]==2*n*h*(h*h-1)/3);
 cout<<"pairs "<<n<<" "<<cases[1]<<" "<<cases[2]<<endl;
}
int main(){
 for(int n=3;n<=7;n++)changes(n);
 for(int n=3;n<=8;n++)distances(n);
 for(int n:{10,14})pairs(n);
}
~~~

### td_power.cpp

~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using P=array<int,24>;
int kval(P c,int m) {
 // Natural S, single C. Return half of the power S=C^(2a), a|k, or zero.
 int a=0;
 for(int i=1;i<=(m-1)/2;i++)
  if((m-1)%(2*i)==0) {
   int j=0;
   while(j<m&&c[j]==(j+m-(m-1)/(2*i))%m)++j;
   if(j==m){assert(!a);a=i;}
  }
 return a;
}
int odd(P p,int m) {
 int s=0,o=0;
 for(int i=0;i<m;i++)if(!(s>>i&1)){
  int j=i,t=0;
  do{s|=1<<j;++t;j=p[j];}while(j!=i);
  o+=t%2;
 }
 return o;
}
// Directly swap successors in the natural circular order; c=S^(-1)F.
int test(P c,int m){
 P d{};
 for(int i=0;i<m;i++)d[c[i]]=i;
 int gain=0;
 for(int x=0;x<m;x++)for(int y=x+1;y<m;y++)for(int z=y+1;z<m;z++) {
  bool fixed=c[x]==y||c[y]==z||c[z]==x;
  if(!fixed&&gain)continue;
  P p=c;
  p[d[x]]=z;p[d[y]]=x;p[d[z]]=y;
  if(odd(p,m)==3) {
   if(fixed)return 2;
   gain=1;
  }
 }
 return gain;
}
void local(int m) {
 P w{};iota(w.begin(),w.end(),0);
 int total=0,bad=0,stuck=0;
 vector<int> failures;
 do{
  ++total;P c{};
  for(int i=0;i<m;i++)c[w[i]]=w[(i+1)%m];
  int u=test(c,m),a=kval(c,m);
  assert((u<2)==(a>0));
  assert((u==0)==(a==1||2*a==m-1));
  if(a){
   ++bad;stuck+=u==0;
   failures.push_back(c[0]);
  }
 }while(next_permutation(w.begin()+1,w.begin()+m));
 cout<<"one "<<m<<" "<<total<<" "<<bad<<" "<<stuck;
 for(int h:failures)cout<<" "<<h;
 cout<<endl;
}
vector<int> divs(int m) {
 vector<int> d;
 for(int i=1;2*i<m;i++)if((m-1)%(2*i)==0)d.push_back(i);
 return d;
}
// Each color on m vertices is a local power in the natural order.
// Test all such orderings and read the projection in the F order directly.
void two(int n){
 long long inputs=0,valid=0,hit[3]={};
 for(int m=3;m<=n-3;m+=2) {
  int l=n-m;
  auto a=divs(m),b=divs(l);
  vector<int> bits(n);
  fill(bits.end()-l,bits.end(),1);
  do{
   P col[2]={};int count[2]={},runs=0;
   for(int i=0;i<n;i++) {
    int k=bits[i];col[k][count[k]++]=i;
    runs+=!k&&bits[(i+1)%n];
   }
   for(int d:a)for(int e:b) {
    ++inputs;P p{},inv{};
    for(int h:{0,1}) {
     int size=count[h];
     for(int i=0;i<size;i++) {
      int x=col[h][i],y=col[h][(i+size-(h?e:d))%size];
      p[x]=y;inv[y]=x;
     }
    }
    P position{},f{};int length=0,idx[2]={},v=0;
    do {
     position[v]=idx[bits[v]]++;
     f[v]=(1+p[v])%n;
     v=f[v];++length;
    }while(v);
    bool alt=runs==m&&runs==l&&d==1&&e==1;
    bool adj=runs<=2&&d==2&&e==2;
    if(length<n){assert(!(alt||adj));continue;}
    ++valid;
    bool blocked=true;
    for(int h:{0,1}) {
     P c{};
     for(int i=0;i<count[h];++i) {
      int x=col[h][i];
      c[position[x]]=position[inv[x]];
     }
     blocked &= kval(c,count[h])>0;
    }
    assert(blocked==(alt||adj));
    if(blocked) {
      ++hit[alt?0:runs];
      if(alt)for(int i=0;i<n;i++)assert(f[i]==(i+n-1)%n);
    }
   }
  }while(next_permutation(bits.begin()+1,bits.end()));
 }
 cout<<"two "<<n<<" "<<inputs<<" "<<valid<<" "<<hit[0]<<" "<<hit[1]<<" "<<hit[2]<<endl;
}
int main(){
 for(int m=3;m<=11;m+=2)local(m);
 for(int n=6;n<=18;n+=2)two(n);
}
~~~

### td_odd.cpp

~~~cpp
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using a10 = array<int,10>;
int odd(a10 p,int n) {
 int seen=0,o=0;
 for(int i=0;i<n;i++) if(!(seen>>i&1)) {
  int j=i,b=0;
  do { seen|=1<<j; j=p[j]; b^=1; } while(j!=i);
  o+=b;
 }
 return o;
}
// Are there any +2 moves? Compose on the left with (x z y).
bool gain(a10 p,int n,int o) {
 a10 pos;
 for(int i=0;i<n;i++) pos[p[i]]=i;
 for(int x=0;x<n;x++) for(int y=x+1;y<n;y++) for(int z=y+1;z<n;z++) {
  a10 q=p;
  q[pos[y]]=x; q[pos[z]]=y; q[pos[x]]=z;
  if(odd(q,n)==o+2) return true;
 }
 return false;
}
bool full(a10 p,int n) {
 int i=0,c=0;
 do { i=(p[i]+1)%n; ++c; } while(i);
 return c==n;
}
bool obstruction(a10 p,int n,int& len) {
 int seen=0,count=0;
 bool ok=true;
 for(int i=0;i<n;i++) if(!(seen>>i&1)) {
  int j=i,m=0;
  a10 u{};
  do { u[m++]=j;seen|=1<<j;j=p[j]; } while(j!=i);
  if(m==1)continue;
  ++count;len=m;
  sort(u.begin(),u.begin()+m);
  bool a=true,b=true;
  for(int k=0;k<m;k++) {
   int y=u[(k+1)%m];
   a&=p[y]==u[k];
   b&=p[p[u[k]]]==y;
  }
  ok&=m%2&&(a||b);
 }
 if(count!=1)len=0;
 return ok;
}
int main() {
 for(int n=1;n<=10;n++) {
  a10 p{};iota(p.begin(),p.begin()+n,0);
  int even=0,block=0,circ=0,both=0,single=0;
  do {
   int sign=0;
   for(int i=0;i<n;i++)for(int j=0;j<i;j++) sign^=p[i]<p[j];
   if(sign)continue;
   ++even;
   int m=0;
   bool a=obstruction(p,n,m),b=full(p,n);
   assert(a==!gain(p,n,odd(p,n)));
   block+=a; circ+=b; both+=a&&b;
   if(a&&b&&m) { ++single;assert(m>=5&&m%3); }
  } while(next_permutation(p.begin(),p.begin()+n));
  cout<<n<<" "<<even<<" "<<block<<" "<<circ<<" "<<both<<" "<<single<<"\n";
 }
 int cases=0,moves=0;
 for(int n=5;n<=1001;n+=2) if(n%3) {
  vector<int> w(n);
  for(int i=0;i<n;i++) w[i]=2*i%n;
  int count=0;
  auto exchange=[&](int x,int y,int z) {
   auto a=find(w.begin(),w.end(),x),b=find(w.begin(),w.end(),y),c=find(w.begin(),w.end(),z);
   assert(a<w.end()&&b<w.end()&&c<w.end());
   if(b<a&&b<c) {swap(a,b);swap(b,c);}
   if(c<a&&c<b) {swap(b,c);swap(a,b);}
   assert(a<b&&b<c);
   rotate(a+1,b+1,c+1);++count;
  };
  exchange(0,1,3);
  int l=3,r=n-1;
  while(r-l+4>=11) {
   exchange(l,l+1,l+2);
   exchange(r-1,r,l+2);
   exchange(r-2,l+2,l+3);
   l+=3;r-=3;
  }
  exchange(1,2,l+1);
  if(r==l+1)exchange(2,l+1,l);
  else {
   assert(r==l+3);
   exchange(2,l+1,l+2);exchange(l+2,l+3,l);
  }
  for(int i=0;i<n;i++)assert(w[i]==3*i%n);
  assert(2*count==n+1);
  ++cases;moves+=count;
 }
 cout<<cases<<" strides "<<moves<<" exchanges\n";
}
~~~

### td_gain.cpp

~~~cpp
// C++17. Read the N-byte records from #1182. Emit and verify one
// witness for every record. Use N=21 or 23, M=2,...,10.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <string>
using namespace std;
#ifdef NDEBUG
#error assertions required
#endif
using Arr=array<int,24>;
int T,n;
Arr F;
int credit(int len){
    assert(len>0&&len<=n);
    return (len&1)&&len<2*T ? 1<<(4*(len/2)):0;
}
bool ok(int packed,int r){
    int q=2*T-2*r-(packed&15),left=r;
    if(q<=0)return true;
    for(int j=1;j<=left;++j){
        packed>>=4;
        int have=packed&15;
        if(have>=q)return j*q<=left;
        q-=have;left-=j*have;
    }
    return false;
}
struct State {
    Arr w,p,g,len,phase,cycle;
    int packed,bonds;
    void prepare(){
        for(int i=0;i<n;++i)p[w[i]]=i;
        for(int x=0;x<n;++x){g[x]=w[(p[F[x]]+n-1)%n];cycle[x]=-1;}
        packed=0;
        for(int i=0;i<n;++i)if(cycle[i]<0){
            int u=i,j=0;
            do{cycle[u]=i;phase[u]=j++;u=g[u];}while(u!=i);
            u=i;do{len[u]=j;u=g[u];}while(u!=i);
            packed+=credit(j);
        }
        bonds=packed&15;
    }
    bool cw(int x,int y,int z) const {
        return (p[x]<p[y])+(p[y]<p[z])+(p[z]<p[x])==2;
    }
    int span(int x,int y)const{
        int d=phase[y]-phase[x];
        return d>0?d:d+len[x];
    }
    int pair_split(int x,int y,int z)const{
        int d=span(x,y);
        return packed-credit(len[x])-credit(len[z])+credit(d)+credit(len[x]-d+len[z]);
    }
    int estimate(int x,int y,int z) const {
        if(cycle[x]==cycle[y]){
            if(cycle[z]!=cycle[x])return pair_split(x,y,z);
            int a=span(x,y),b=span(x,z);
            if(a>b)return packed;
            return packed-credit(len[x])+credit(a)+credit(b-a)+credit(len[x]-b);
        }
        if(cycle[y]==cycle[z])return pair_split(y,z,x);
        if(cycle[z]==cycle[x])return pair_split(z,x,y);
        return packed-credit(len[x])-credit(len[y])-credit(len[z])+credit(len[x]+len[y]+len[z]);
    }
};
struct Move{int i,j,k;};
array<Move,7> answer;
State state[8];
int search(int r);
int act(int r,int gain,int x,int y,int z){
    const State &s=state[r];
    assert(s.cw(x,y,z)&&x!=y&&y!=z&&z!=x);
    int packed=s.estimate(x,y,z);
    assert((packed&15)==s.bonds+gain);
    if(!ok(packed,r-1))return 0;
    int a=s.p[x]+1,b=s.p[y]+1,c=s.p[z]+1;
    if(b<a&&b<c){int t=a;a=b;b=c;c=t;}
    else if(c<a&&c<b){int t=c;c=b;b=a;a=t;}
    assert(1<=a&&a<b&&b<c&&c<=n);
    State &v=state[r-1];
    v.w=s.w;
    rotate(v.w.begin()+a,v.w.begin()+b,v.w.begin()+c);
    v.prepare();assert(v.packed==packed);
    answer[T-r]={a,b,c};
    return search(r-1);
}
int search(int r){
    const State&s=state[r];const Arr&g=s.g;
    if(!r){assert(s.bonds==2*T);return 1;}
    int low=max(0,2*T-s.bonds-3*(r-1));
    int high=r==1?3:min(3,2*(T+1-r)-1-s.bonds);
    assert(0<=low&&low<=high&&high<=3);
    if(high>=2)for(int x=0;x<n;++x){
        int y=g[x],z=g[y];
        if(z==x||!s.cw(x,y,z))continue;
        int gain=2+(g[z]==x);
        if(gain<low||gain>high||(gain==3&&(x>y||x>z)))continue;
        int k=act(r,gain,x,y,z);
        if(k)return k;
    }
    if(low<=1&&high>=1)for(int x=0;x<n;++x){
        int y=g[x];if(x==y)continue;
        for(int i=(s.p[y]+1)%n;i!=s.p[x];i=(i+1)%n){
            int z=s.w[i];
            if(g[z]==z||g[z]==x||g[y]==z)continue;
            int k=act(r,1,x,y,z);
            if(k)return k;
        }
    }
    if(low==0)for(int i=0;i<n-2;++i){
        int x=s.w[i];if(g[x]==x)continue;
        for(int j=i+1;j<n-1;++j){
            int y=s.w[j];if(g[y]==y||g[x]==y)continue;
            for(int k=j+1;k<n;++k){
                int z=s.w[k];if(g[z]==z||g[y]==z||g[z]==x)continue;
                int h=act(r,0,x,y,z);
                if(h)return h;
            }
        }
    }
    return 0;
}
int test(const Arr&q){
    for(int j=0;j<n;++j)F[q[j]]=q[(j+1)%n];
    auto &u=state[T];iota(u.w.begin(),u.w.begin()+n,0);u.prepare();
    assert(!u.bonds);
    return search(T);
}
// Fallback sorting paths. The first string is the input or its inverse,
// a=0. In the second string a=1, three characters per cut.
const string extra[][2]={
    {"autsrqponmlkjihgfedcb","aclbkuakmblncmodnpeoqforhqsirtfgh"},
    {"amlcutsrqpokbnjihgfed","fghnopalpcnqeirdlqepsgotfishrubit"},
    {"awvutsrqponmlkjihgfedcb","acmblwalnbmocnpdoqeprfqsgqtisujtvghi"},
    {"awvonmfedutslkjcbrqpihg","bgjcipekrkpsbdvfghahphnqjpsgpwdksgrv"},
    {"apjihwvutonmgfedsrqlkcb","cfwbjulovakodmpfkqopqbejehudlsjmt"},
    {"apoihgwvutnmlfedsrqkjcb","dtwafrbqvfnsjmtdijhowltwlmvfmuelogjt"},
    {"awvnmleutskjidcbrqpohgf","aoufmvnqwbmrcflghkeivdgsfiqcgpknqhlt"},
    {"awnedcvutsrmlkbqpojihgf","mnsejnahkcgvftwdgnnopfirgqufjmglqhpt"},
    {"aofwvutsrqnedcbpmlkjihg","pqrmnostubfleivaitiqwfquinvdoscnujns"},
    {"aogfedcwvunmlkbtsrqpjih","bstgjphowfivegtdfscerhijefgejqafoimq"},
    {"aogfewvutsnmldrqpkjihcb","dknemrgqrbivchldkphnqgvwagthpvgkohnw"},
    {"awnihgfedcvmlkbutsrqpoj","cdefghklmmtweosagobgtfmqgpucjndlvmsw"},
    {"aojihwvutsnmlgfedcrqpkb","avwcuvdevbjlbrtemocsuhpriqwdltesuftv"},
    {"aojihwvutsnmlgfedrqpkcb","ctwaescpvbejekwdmrdeqilokmvjluklrekt"},
    {"aonihgwvutsmlkfedrqpjcb","mrubntfkvcgumnoiosgnpcglfkpgovhuwaiv"}
};
void certify(Arr w,int dir,const string& path,int t){
    assert(path.size()%3==0);
    for(size_t j=0;j<path.size();j+=3){
        int a=path[j]-'a'+1,b=path[j+1]-'a'+1,c=path[j+2]-'a'+1;
        assert(1<=a&&a<b&&b<c&&c<=n);
        rotate(w.begin()+a,w.begin()+b,w.begin()+c);
    }
    int b=0;
    for(int i=0;i<n;++i)b+=w[(i+1)%n]==(w[i]+1)%n;
    if(t)assert(3<=t&&t<=7&&int(path.size())==3*t&&b==2*t);
    else assert(b==n&&int(path.size())<=3*((n+1)/2));
    cout<<t<<" "<<dir<<" "<<path<<'\n';
}
void solve(const Arr&q,const Arr&p){
    for(T=3;T<=7;++T)for(int d:{1,0}){
        if(!test(d?q:p))continue;
        string path;
        for(int a=0;a<T;++a)for(int x:{answer[a].i,answer[a].j,answer[a].k})
            path+=char('a'+x-1);
        certify(d?p:q,d,path,T);
        return;
    }
    for(int d:{0,1}){
        const Arr &w=d?p:q;
        string k;
        for(int i=0;i<n;++i)k+=char('a'+w[i]);
        for(const auto&row:extra)if(row[0]==k){
            certify(w,d,row[1],0);
            return;
        }
    }
    abort();
}
int main(int argc,char**argv){
    assert(argc==2);
    n=atoi(argv[1]);assert(n==21||n==23);
    unsigned char record[24];
    Arr last{};
    while(cin.read(reinterpret_cast<char*>(record),n)){
        Arr q{},p{};
        unsigned used=0;
        for(int i=0;i<n;++i){
            int x=record[i];
            assert(x<n&&!(used&(1u<<x)));
            used|=1u<<x;q[i]=x;p[x]=i;
        }
        assert(!q[0]&&q>last);
        solve(q,p);
        last=q;
    }
    assert(cin.eof()&&!cin.bad()&&cin.gcount()==0);
}
~~~

### td_gain.py

~~~python
"""Independent literal checker for the finite demonstration. Run with assertions enabled."""
from hashlib import sha256
from pathlib import Path
from subprocess import check_output,run
from collections import Counter
assert __debug__
flags=['g++','-std=c++17','-O3','-Wall','-Wextra','-pedantic']
run(flags+['td_gain.cpp','-o','gain'],check=True)
for n in (21,23):
 for name in ('roots','dual'):
  run(flags+['-DSIZE='+str(n),name+'.cpp','-o',name],check=True)
 f=Path('piece.bin')
 h=sha256();k=sha256();used=Counter();total=0
 for m in range(2,11):
  def counts(name):
   r=check_output(['./'+name,str(m),'0','0',str(f)]).split()
   return list(map(int,r[:6]))
  a=counts('roots')
  data=f.read_bytes()
  assert a[:3]==[m,0,0]and a==counts('dual')
  assert len(data)==a[5]*n and f.read_bytes()==data
  f.unlink()
  out=check_output(['./gain',str(n)],input=data)
  h.update(data);k.update(out)
  lines=out.decode('ascii').splitlines()
  assert len(lines)==a[5]
  for i,row in enumerate(lines):
   t,d,path=row.split()
   t,d=int(t),int(d)
   q=data[i*n:i*n+n]
   assert sorted(q)==list(range(n))and not q[0]and d in (0,1)
   p=list(q)if d else [q.index(x)for x in range(n)]
   assert len(path)%3==0
   for j in range(0,len(path),3):
    x,y,z=[ord(c)-96 for c in path[j:j+3]]
    assert 1<=x<y<z<=n
    p=[r+z-y if x<=r<y else r+x-y if y<=r<z else r for r in p]
   b=sum(p[(x+1)%n]==(p[x]+1)%n for x in range(n))
   if t:assert t in range(3,8)and len(path)==3*t and b==2*t
   else:assert len(path)<=3*((n+1)//2)and p==list(range(n))
   used[t]+=1
   total+=len(path)//3
  print(n,m,*a[3:],sha256(data).hexdigest(),flush=True)
 summary=[used[t]for t in (3,4,5,6,7,0)]
 assert summary=={21:[29725,8170,382,52,18,2],23:[12568,11580,643,95,23,13]}[n]
 print("passed",n,sum(summary),summary,total,h.hexdigest(),k.hexdigest(),flush=True)
~~~
