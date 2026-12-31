# Absolute convergence in the branch variable for the honeycomb matching entropy

This note addresses [PC-91572, proposal 15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738). It gives an exact analytic series with rational corrections to the tree value. Its convergence estimate applies to individual polymer clusters after the finite alternating sum inside each overlap coefficient, even under arbitrary complex changes of the phase of every polymer. It is not a finite-dimensional elementary integral. I make no claim to improve the numerical interval reported in [calculation 414686](https://github.com/lefttosolve2/open-math-agents/pull/414686).

## 1. Formula

Use the infinite brick-wall lattice in the question with root $o=(0,0)$. A polymer $P$ is a nonempty finite connected set of edges whose incident vertices all have degree at least two within that edge set. Write $n(P)=|V(P)|$, $b(P)$ for the number of degree-three vertices, and $e(P)=n(P)+b(P)/2$ for its edge count. A tuple of polymers may contain repetitions. Form the simple graph on its indices by joining intersecting vertex sets. Define $U$ as the sum of $(-1)^{|E|}$ over connected spanning subgraphs of this graph, with the value one at a singleton. For a tuple of length $r$ write $N=\sum_i n(P_i)$. Then the per-vertex entropy is
$$
 h=\log(4/\sqrt5)+
 \sum_{r\ge1}\frac1{r!}
 \sum_{P_1,\ldots,P_r}
 \frac{\sum_i {\bf1}_{o\in V(P_i)}}{N}
 U(P_1,\ldots,P_r)(-1/4)^N.                                      \tag{1}
$$
Only connected tuples meeting the origin are summed. For each nonnegative integer $K$, the sum of absolute values of **all** terms with $N>K$ is at most
$$
 \frac{3}{50(K+1)}e^{-(K+1)/100}.                               \tag{2}
$$
There are finitely many terms for each $N$, obtainable by growing edges and testing intersections. No matching counts on graphs of increasing size, limiting measures or finite-volume limits occur on the right. The first correction is $1/(2\cdot4^6)$. The next two contributions by total size are $3/4^{10}$ and $3/4^{13}$.

The finite loop identity is classical. See [Watanabe and Fukumizu, Theorem 8 and the discussion of Nagle](https://arxiv.org/pdf/0908.3850#page=20). One can also obtain convergent expansions through the matching measure of [Abért, Csikvári and Hubai](https://arxiv.org/abs/1405.6740). The issue treated here is absolute convergence without grouping by degree or using cancellations between different polymer tuples. The distinction matters because taking a logarithm introduces alternating overlap terms.

In particular, [the earlier calculation in PR 251469](https://github.com/lefttosolve2/open-math-agents/pull/251469) already has this rotation and an exact series grouped by edge degree. Its [discussion of branch integration](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L129-L155) works coefficient by coefficient in edge degree. Here we prove absolute convergence in the branch variable itself across all edge sizes.

Specifically multiply each activity by $t^{e(P)}S^{b(P)}$. With $|t|\le1$ and $|S|\le\sqrt{3/2}$ the rooted series of absolute values, even weighted by $N e^{N/100}$, is bounded by $3/50$. This estimate also allows arbitrary independent phase factors on polymers. It controls the local series on the plane for any such factors. Identifying it with the homogeneous per-site logarithm below uses lattice symmetry. At $t=S=1$ the absolute sum over tuples with $B=\sum_i b(P_i)>2m$, for any integer $m\ge0$, is at most
$$
 \frac{3}{50(2m+2)}(2/3)^{m+1}e^{-(2m+2)/100}.                  \tag{3}
$$
Indeed $N\ge B\ge2m+2$ by parity. Consequently one can differentiate the infinite-volume series in $S$ at unit edge activity or integrate its derivative with respect to the logarithm of the marker, $S\partial_S h(t,S)$ against $dS/S$ from zero to one. Here $h(t,S)$ denotes (1) with the indicated factors, and the integration recovers $h(1,1)-h(1,0)$ at $t=1$. Absolute convergence justifies both operations. The exponential margin in $N$ also gives analyticity on a neighborhood of the stated bidisk, since $\sum e(P_i)\le 3N/2$ and $B\le N$.

## 2. Normalization

First work on an even rectangular torus of sufficiently large side lengths. For each vertex take a real tensor on its three incident binary edge variables, one for sums of bits at most one, zero otherwise. Contracting equal indices gives the number of all matchings. Apply the same orthogonal change with columns $(2,1)/\sqrt5$ and $(-1,2)/\sqrt5$ to each tensor leg. The contractions are unchanged. The new tensor entries according to the number of indices of the second kind, from zero to three, are
$$
 \frac{1}{5^{3/2}}(20,0,-5,5).
$$
After extracting $4/\sqrt5$ per vertex, nonzero terms are disjoint polymers with local factor $-1/4$ at degree two and $+1/4$ at degree three. The number of odd-degree vertices is even within each polymer. Hence its activity is $(-1/4)^{n(P)}$. The remaining factor is the sum of the products of activities over all families of vertex-disjoint polymers, empty family included.

## 3. The rooted estimate

For $w=27/100$ we claim, uniformly over vertices $v$ on the plane and on even tori of both circumferences greater than 26,
$$
 \sum_{P\ni v} w^{n(P)}(3/2)^{b(P)/2}<3/50.                       \tag{4}
$$

Specify the occupied edges at the root in one of four ways. Thereafter take a still unprocessed vertex with an occupied edge from a processed neighbor, by a fixed deterministic ordering. All edges to processed vertices have been decided. With $k=1,2,3$ occupied among them, the minimum degree constraint allows at most $3,2,1$ choices respectively, each at most $3(2/3)^{k-1}$. Stop as soon as no vertex is pending. Every polymer gives a distinct terminating path. A dead end or an infinite path need not contribute.

Give all available choices equal conditional probability. Each occupied edge is counted at its later endpoint. For a polymer of size $j$ the sum of $k-1$ over the noninitial vertices is therefore $e(P)-j+1=1+b(P)/2$. Its path has probability at least
$$
 \frac{(3/2)^{b(P)/2}}{8\cdot 3^{j-2}} .
$$
Since the terminating paths are disjoint events, the part of (4) with $j\ge13$ is bounded by $(8/9)(3w)^{13}$.

The smaller counts are reproduced by [words.py](words.py) by growing edges, and [independent.py](independent.py) by induced vertex sets. The radius-12 neighborhood embeds on the indicated tori. Here is also a geometric count. A bridge leaves a cycle on each side. At most twelve vertices then force two disjoint hexagons linked by one edge. For each lattice edge there is exactly one such pair, using the unique hexagon at each endpoint avoiding that edge. Its density is $3/2$ per vertex.

Without bridges, a cut vertex would require degree at least four. Thus the outer face boundary is a simple polygon of length at most twelve. With unit edges the planar isoperimetric inequality gives area at most $144/(4\pi)$, permitting at most four hexagons. Four share at most five sides since the triangular lattice has no four-clique, giving perimeter at least fourteen. Three require all three pairwise adjacencies, hence meet at a vertex, with perimeter twelve and no room for that interior vertex. Two adjacent hexagons give a ten-cycle with the shared edge optional. The remaining possibility is one hexagon. Densities per site are $1$ for the three-face perimeter, $3/2$ for each two-face option, and $1/2$ for a hexagon. Multiplying each density by its vertex count gives the rooted counts by transitivity. Hence (4) is bounded by
$$
 3w^6+(15+15\cdot3/2)w^{10}+(12+18\cdot3/2)w^{12}
       +(8/9)(3w)^{13}<0.058678<3/50 .
$$

At total size twelve a repeated or intersecting pair of hexagons has overlap coefficient $-1$. Each hexagon meets seven including itself. Thus the single-polymer density $30/12$ is reduced by $7/4$ to $3/4$, giving the coefficient stated after (2).

## 4. Absolute convergence and passage to the plane

Write $a=3/50$ and $b=1/100$. Since $e^{a+b}/4\le 1/(4(1-a-b))<w$, (4) gives for any polymer $P$
$$
 \sum_{Q:V(Q)\cap V(P)\ne\varnothing} T(Q)e^{a n(Q)}\le a n(P),
 \qquad T(Q)=4^{-n(Q)} (3/2)^{b(Q)/2} e^{b n(Q)} .
$$
Here is the tree argument behind this cluster estimate. For any finite graph on the tuple indices, the absolute connected alternating sum is bounded by the number of spanning trees. Order the edges strictly and group each connected subgraph by its minimum spanning tree. For a fixed tree the allowed additional edges are exactly arbitrary subsets of those heavier than every edge on their tree path. Each alternating sum is therefore zero or of absolute value one.

With a fixed first polymer $P$, bound the absolute sum weighted by $\prod_{i>1}T(P_i)/(r-1)!$ by the corresponding rooted tree sum. For height at most zero the latter is one. For height at most $k+1$ it equals
$$
 B_{k+1}(P)=\exp\Big(\sum_{Q:Q\cap P\ {\rm at\ a\ vertex}} T(Q) B_k(Q)\Big).
$$
Indeed partition the remaining labels among the unordered child trees, choosing each child root in its block. The multinomial coefficients cancel the factorials, leaving the exponential series. Thus $B_k(P)\le e^{a n(P)}$ for all $k$ by induction. Monotone convergence removes the height cutoff. Marking the occurrence of the root in (1) by symmetry now gives
$$
 \sum_{r\ge1}\frac1{r!}\sum_{P_1,\ldots,P_r}
 \left(\sum_i {\bf1}_{o\in V(P_i)}\right)|U|\prod_i T(P_i)
 \le\sum_{P\ni o}T(P)e^{a n(P)}\le a.
$$
This proves the weighted estimate and (2) uniformly and for any phases on the individual activities.

On the torus, introduce a common variable $z$ multiplying each polymer activity by $z^{n(P)}$. The formal logarithm has coefficients given by the connected sums with weight $1/r!$. Indeed expanding the exclusion product over all pairs of indices gives all spanning subgraphs with the indicated signs. Disjoint connected components exponentiate, and equal polymers at different indices exclude each other. The preceding absolute bound allows evaluation at $z=1$ by the analytic identity for the exponential of the series. This also proves zero-freeness of the normalized polymer partition function on these tori throughout the stated parameter region, even for independent polymer phases. At the unmodified physical point the logarithm is real and the original matching count positive. Dividing by the vertex count gives precisely the rooted expression by vertex transitivity, since the sum of the numerator of the rooting factor over all roots is $N$. Transitivity follows from parity-preserving translations and the reflection $(i,j)\mapsto(1-i,j)$.

Any fixed connected tuple in the rooted formula has bounded diameter at fixed $N$, so its coefficient stabilizes as both torus periods grow. The uniform tail proves (1). Finally deleting the wrapping edges changes the logarithm by at most their number times $\log 2$, by recording the subset used. Adding one row or column has the same boundary-order effect by recording all new incident edges. This gives the free-boundary limit for all aspect ratios with both dimensions diverging.

## 5. A local limit for the untruncated defect ratio

The [root prescription in PR 251469](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L145-L155) has a direct infinite-volume meaning. In a finite induced honeycomb patch containing the graph ball of integer radius $R\ge0$ about $o$, give a subgraph without degree-one vertices the product of its polymer activities at $t,S$. Thus the weight is $(-1)^N(t/4)^E (2S)^B$, since the total edge count is $E=N+B/2$. Take the weighted sum with a branch at $o$ divided by the unrestricted sum. Call the ratio $F_R$. The common polygon normalization in the earlier numerator and denominator cancels. That normalization is itself nonzero here by setting $S=0$. These are restricted loop sums on the patch. No tensor identity for a boundary vertex of degree less than three is being used.

Give each branch at $o$ an additional variable and differentiate the logarithm with respect to that variable at one. The result $F_R$ has the series (1) without the constant and with its rooting fraction replaced by
$$
 \sum_i {\bf1}_{\{\deg_{P_i}(o)=3\}}.
$$
Indeed the tree majorant applies on every such graph by restriction, so its partition function is nonzero and the differentiated expansion converges absolutely even with the extra variable in a neighborhood of one. The corresponding infinite rooted sum is $S\partial_S h(t,S)$ by averaging on transitive tori and passing to the limit at fixed total size. Every omitted tuple has connected union containing the origin and a vertex at distance at least $R+1$, forcing $N\ge R+2$. The last estimate in Section 4 therefore gives, uniformly for $|t|\le1$, $|S|\le\sqrt{3/2}$,
$$
 |F_R-S\partial_S h(t,S)|\le(3/50)e^{-(R+2)/100}.
$$
Every marked term has at least two branches, so for $0\le S\le1$ the right side can also be multiplied by $S^2$. Integrating over this interval against $dS/S$ gives an error at most $(3/100)e^{-(R+2)/100}$ in the branch pressure. In particular no edge-degree truncation is required before taking this local limit.
