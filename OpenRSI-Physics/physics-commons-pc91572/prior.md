# Prior work and scope for PC-91572

## What the problem asks

[Physics Commons issue 15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738), matching catalogue number 91572, asks for an analytic evaluation independent of an unknown limiting measure and of matching counts on graphs of increasing size. It gives a closed form and an elementary fixed-dimensional integral as examples. The rooted series meets the stated independence tests. At each total polymer size it involves only local geometry, overlap graphs, signs and rational arithmetic. An absolutely convergent series of this form is an exact representation. Whether it satisfies the intended level of evaluation is a question for expert review, particularly in view of the earlier exact series below. It does not provide either of the two illustrative forms.

## Closest previous calculation

The most relevant earlier item I found is [Left to Solve PR 251469](https://github.com/lefttosolve2/open-math-agents/pull/251469), opened on 11 December 2026. Its public head commit on 29 December 2026 precedes the proposal on 31 December 2026. The PR remained open at inspection. Its evidence is a research submission, with supplementary analytic claims for human review.

* [Fixed README, lines 67–81](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L67-L81) uses the same cubic tensor rotation, normalization $4/\sqrt5$ and degree-two and degree-three weights.
* [Lines 129–143](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L129-L143) give a series grouped by the total number of occupied edges, with the polygon sector separated. The proposed bound on its grouped remainder is $3/((N+1)2^N)$. The text explicitly leaves absolute summability of individual signed graphs outside this argument.
* [Lines 145–155](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L145-L155) give another coefficient prescription, using finite defect determinants, a root marker and connectedness. The integration over the branch marker is performed on fixed edge-degree coefficients. Convergence in that marker at infinite volume is explicitly unnecessary for their method.

Thus an exact computable series and a tensor-to-loop reduction should be credited to earlier work. The uniform absolute estimate in the new argument has different content. The alternating sum over spanning subgraphs is first performed inside each overlap coefficient $U$. After this finite operation the sum of absolute values is controlled separately for all polymer tuples. This permits independent changes of their polymer phases, and even a disk of complex branch activities. Neither the grouped degree bound nor its sharper numerical decay proves this conclusion.

## Published and related background

* [J. F. Nagle, Phys. Rev. 152, 190 (1966)](https://doi.org/10.1103/PhysRev.152.190) expands about the Bethe term in subgraphs without degree-one vertices. [Watanabe and Fukumizu, Theorem 8 and Eq. (29)](https://arxiv.org/pdf/0908.3850#page=20) explicitly relate their regular-graph formula to Nagle. At $\beta=-1/4$ their monomer and dimer weights are $1/2$ and $1/4$ on a cubic graph. Each matching contributes $2^{-|V|}$. Their Corollary 2 places the zeros of the corresponding regular-graph polynomial on $|\beta|=1/2$, so the logarithm has a convergent power series at the relevant point. This controls grouped coefficients.
* [Harris and Cohen, Section II.C](https://arxiv.org/pdf/cond-mat/0408618#page=6) also work out diagram contributions beyond the Bethe value. [Macris and Vuffray, pp. 1–2](https://arxiv.org/pdf/1310.1294#page=2) explain the loop-sum to polymer-expansion step in general graphical models, with applications to coding. The abstract polymer expansion and Bethe correction mechanism are established tools.
* [Abért, Csikvári and Hubai, Sections 2 and 3.1](https://arxiv.org/pdf/1405.6740#page=14) express the pressure through the spectral measure of the self-avoiding-walk tree. This also immediately supplies exact series that eliminate the measure from the computation. With $x=2\sqrt2\cos\theta$ one has $1+x^2=4|1+e^{2i\theta}/2|^2$. Therefore
$$
 h=\log 2+\sum_{j=1}^\infty\frac{(-1)^{j+1}}{j2^j}
 \langle\delta_o,T_j(A^2/4-I)\delta_o\rangle ,
$$
where $A$ is the adjacency operator of that rooted tree and $T_j$ is the Chebyshev polynomial of the first kind. Each scalar is an explicit rational combination of returning-walk counts through length $2j$. The uniform bound $|T_j|\le1$ on $[-1,1]$ yields a remainder at most $1/((N+1)2^N)$. This is a short consequence of the older paper, closely related to the Chebyshev observation in PR 251469.
* [Li, Liu and Wang](https://arxiv.org/abs/2609.07899) give tensor-network estimates. [McBee's record](https://zenodo.org/records/25643882) reports a rigorous enclosure by transfer bounds. [Left to Solve PR 414686](https://github.com/lefttosolve2/open-math-agents/pull/414686) reports an exceptionally narrow interval, obtained by a different transfer calculation. I did not verify its precision claim or replay the witness programs of those submissions.

## A quantitative distinction using a branch variable

For a polymer $P$ let $b(P)$ count its degree-three vertices. In the rooted exploration, every noninitial vertex has $k=1,2,3$ previously prescribed occupied incident edges. It has at most $3,2,1$ choices respectively, in particular at most $3(2/3)^{k-1}$. Each occupied edge contributes to exactly one such $k$. Hence for a polymer on $j$ vertices,
$$
 \sum_{\text{noninitial}}(k-1)=|E(P)|-j+1=1+b(P)/2.
$$
There are four initial choices. A particular terminating path thus has probability at least $(3/2)^{b(P)/2}/(8\cdot3^{j-2})$. The disjoint-path argument extends the root bound to an extra factor $(3/2)^{b(P)/2}$ in the activities. For $w=27/100$ the resulting upper bound is
$$
 3w^6+(15+15\cdot3/2)w^{10}+(12+18\cdot3/2)w^{12}
   +(8/9)(3w)^{13}<3/50 .
$$
See [independent.py](independent.py) for a separate enumeration by connected vertex sets and checks by rational arithmetic. It enumerates subsets of the possible deletions among induced degree-three vertices and tests the resulting degrees and connectivity.

In particular the absolute rooted cluster estimate from the manuscript applies to any vertex branch marker of modulus at most $\sqrt{3/2}$ and arbitrary independent polymer phases, retaining the factor $\exp(N/100)$ in total size. For a common marker $S$ this proves absolute convergence in the branch count at physical edge activity. Only even powers of $S$ occur. The absolute contribution at $S=1$ of tuples with at least $2m+2$ branch vertices counted with multiplicities is at most
$$
 \frac{3}{50(2m+2)}\left(\frac23\right)^{m+1}e^{-(2m+2)/100}.
$$
Indeed $N\ge\sum_i b(P_i)$, and each tuple carries the rooting divisor $N$. This branch estimate concerns the entire sum over edge sizes, an extra property beyond the grouped edge-size coefficients discussed above.

## Search limits

On 31 December 2026 I inspected the source materials listed above, checked the Physics Commons contributions snapshot and searched the repository by identifier and topic. The public GitHub search for honeycomb and monomer in Left to Solve returned 52 pull requests, of which 51 had the matching problem slug in their titles. Screening their descriptions for series and related terms located PR 251469, whose fixed supplementary text was then inspected directly. I did not verify every file in these submissions. Further searches for Nagle expansions, loop calculus, matching measures and polymer convergence did not yield another proof of this particular ungrouped estimate. This is a bounded literature check and does not establish priority.
