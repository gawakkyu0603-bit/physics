# Finite degree corrections for twisted Kuramoto states and an angular-discrepancy bound

**Yohtaro Soga · Independent researcher · 3 December 2026**

For homogeneous Kuramoto oscillators on simple graphs, a strictly stable nonsynchronous state gives a lower bound on the connectivity needed for synchronization. The attainable degree also depends on the permitted phase configuration. We correct a finite circulant degree formula of Yoneda, Tatsukawa and Teramae by accounting for the self-inverse difference on an even cycle. The correction occurs already at 40 vertices. Allowing arbitrary wiring gains at most one neighbor above the true circulant optimum for the prescribed regular-polygon twist; a 272-vertex construction attains that gain. For prime polygons the two optima coincide. Under the benchmark cap of 4,000 vertices the exact maximum over all wirings at equally populated regular phases is 2614/3823. A separate estimate bounds connectivity in terms of circular-arc discrepancy for arbitrary phase distributions. The unrestricted benchmark incumbent is higher.

## Prescribed twists at every finite order

Let \(N=mk\), with \(m\ge5,\ k\ge1\). Each phase of a regular \(m\)-gon appears \(k\) times. Define \(D\) as the largest minimum degree of a simple undirected graph with such an equilibrium and a Hessian positive definite modulo rotation. Define \(D_c\) with the additional requirement of circulant adjacency on \(\mathbb Z_N\) and the **prescribed twisted state** \(\theta_j=2\pi p j/N\) with \(\gcd(N,p)=k\). This does not optimize over non-twist equilibria of circulant graphs. We may take \(p=k\). In general write \(p=kq\). Choose a unit modulo \(N\) inverse to \(q\) modulo \(m\), imposing residue 1 at each prime dividing \(k\) but not \(m\) by the Chinese remainder theorem. The induced group automorphism relabels the twist and preserves the family of circulants.

Use \(c_j=\cos(2\pi j/m)\), \(v_j=c_j^2-c_j\), \(S_j=\sum_{s=1}^{j}v_s\), and let \(b\) be the first positive \(j\) with \(S_j\ge0\). Put
\[
 x=-S_{b-1}/v_b,\quad r=\lceil kx\rceil-1,\quad C=k(2b-1)-1,\quad B=C+2r .
\]
Yoneda, Tatsukawa and Teramae (YTT) give \(B\) as the numerator of Theorem 1, Eq. (17), using their \(p=k,\ \widetilde N=m\). It is their achievable construction with paired boundary offsets. Their Problem 1 permits a self-inverse shift under Eqs. (13)–(15). Including this shift sometimes raises the maximum. [YTT, preprint, Eqs. (13)–(17)](https://arxiv.org/pdf/2104.05954#page=4) · [Journal article](https://doi.org/10.1063/5.0054271)

**Theorem.** The corrected exact optimum for the prescribed circulant twist is
\[
D_c=B+\mathbf1_{\{m\ {\rm even},\ k\ {\rm odd},\ v_b(kx-r)>1\}}.
\tag{A}
\]
For arbitrary adjacency,
\[
D_c\le D\le C+\lceil2kx\rceil-1\le B+1,\qquad
D=D_c=B\quad\text{if }m\text{ is an odd prime}.
\tag{B}
\]
The one-neighbor difference between \(D\) and \(D_c\) can occur. In particular \(D(8,34)=180\) and \(D_c(8,34)=179\). The unrestricted-size supremum over regular polygons with equal multiplicities remains the YTT value \(0.6838758207\ldots\). For \(m=2,3,4\) the strict Hessian test precludes a nonsynchronous state for every graph.

**Upper bound for any graph.** The strict trace argument with the two test vectors \((\cos\theta_i),(\sin\theta_i)\) gives \(\sum_{ij}(A+I)_{ij}v(\theta_i-\theta_j)<0\), where \(v(t)=\cos^2t-\cos t\). For \(m=2,3,4\) every available cost is nonnegative. For \(m\ge5\), \(S_1<0\). The sum of all \(m\) angular costs is \(m/2\); the sum from 1 through \((m-1)/2\) is \(m/4\) for odd \(m\), and that from 1 through \(m/2-1\) is \(m/4-1\) for even \(m\). Thus \(m/4<b<m/2\), \(v_b>0\), \(0<x\le1\). Write \(J=A+I\). Entrywise \(J_{ij}(1-v/v_b)\le(1-v/v_b)_+\). The positive terms have angular index \(|j|<b\). There are exactly \(k\) potential ordered pairs per angular offset in each row. Summing and using the strict cost inequality gives
\[
\delta+1\le N^{-1}\sum_{ij}J_{ij}<k(2b-1-2S_{b-1}/v_b)=C+1+2kx .
\]
Taking the greatest allowed integer proves the upper bound in (B). Its excess over \(B\) is \(1+\lceil2z\rceil-2\lceil z\rceil\), \(z=kx\). This equals zero for \(0<\{z\}\le1/2\) and one otherwise, including integer \(z\). [Ling, Xu and Bandeira, p. 1893](https://doi.org/10.1137/18M1217644) · [Kassabov, Strogatz and Townsend, Eq. (5)](https://arxiv.org/pdf/2105.11406#page=3)

**Attainability of \(B\).** On \(\mathbb Z_N\) include the nonzero shifts with angular residue \(|j|<b\), along with \(r\) pairs of inverse shifts at residues \(+b,-b\), from the \(k\) available pairs. The degree is \(B\). In Fourier modes \(k,N-k\) the full Hessian eigenvalue of this circulant equals minus the sum of angular costs over retained shifts. This cost is \(2kS_{b-1}+2rv_b=-2v_b(kx-r)<0\). For every other nonconstant Fourier mode \(h\), the full complete-graph eigenvalue is zero: this follows by discrete character orthogonality from the sum of \(\cos(2\pi kj/N)[1-\cos(2\pi hj/N)]\) over all shifts. Every omitted shift has negative cosine. Consequently removal gives a positive eigenvalue provided some omitted shift \(j\) satisfies \(hj\not\equiv0\pmod N\). In fact the omitted shifts generate \(\mathbb Z_N\), regardless of how the boundary pairs were chosen. The total cost of all shifts is \(N/2\), and the retained cost is strictly negative. Hence the sum of costs on omitted shifts exceeds \(N/2\). If they lay in a proper subgroup \(H\), this would be impossible, since \(0<v(t)\le1-\cos t\) on every omitted negative-cosine shift, and \(\sum_{j\in H}(1-\cos(2\pi k j/N))\le |H|\le N/2\) by character orthogonality on \(H\). Therefore every nontrivial frequency is nonconstant on at least one omitted shift. Inverse symmetry makes this twisted state an exact equilibrium. This gives the constructive part of YTT's formula independently.

**When the singleton increases the circulant degree.** Fill all same-phase shifts. This preserves strict stability and cannot lower the degree. If \(N\) is odd there is no self-inverse nonzero shift. If \(N\) is even and \(k\) even, the self-inverse shift \(N/2\) is already among the same-phase shifts. In either case every variation in the remaining degree comes in pairs. Hence the general upper bound \(B+1\) descends to \(B\) by parity. In the remaining case \(m\) is even and \(k\) odd. The shift \(N/2\) changes phase by \(\pi\), has cost 2, and costs a single neighbor in degree. A degree \(B+1\) solution must contain it. After removing it, the least total cost of the other \(B\) shifts is \(-2v_b(kx-r)\): the construction in the preceding paragraph includes all available individual shifts with cost below \(v_b\) and fills the required remainder with cost \(v_b\). All omitted costs are at least \(v_b\). Thus adding the singleton is impossible unless \(v_b(kx-r)>1\).

Conversely, when that strict inequality holds, add the singleton to this minimum-cost construction. The two critical modes still have positive eigenvalues. All remaining omitted shifts have strictly negative cosine. The generating-subgroup argument in the previous paragraph again applies since the retained cost remains negative, and gives strict positivity of every noncritical mode. This proves (A) including the strict threshold.

**Odd primes.** At any one vertex let \(h_s\) be the difference between neighbor counts at the two offsets \(\pm s\), \(1\le s\le(m-1)/2\). Equilibrium makes \(\sum_s h_s\sin(2\pi s/m)=0\). A primitive \(m\)-th root thus annihilates \(P(X)=\sum_s h_s(X^s-X^{m-s})\). For prime \(m\) its minimal polynomial is \(1+\cdots+X^{m-1}\), the same maximal degree as \(P\) but with constant coefficient one while \(P(0)=0\). Hence \(P=0\) and all \(h_s=0\). After completing same-phase cliques, every vertex degree is congruent to \(k-1\pmod2\), the parity of \(B\). This improves the arbitrary-graph bound \(B+1\) to \(B\), proving (B). More generally \((\delta+1)/N<(2b-1+2x)/m\), exactly the function \(\alpha_m/m\) YTT maximize in Theorem 2. Their circulant constructions approach that supremum as \(k\to\infty\), so the possible one-edge correction leaves the published asymptotic theorem intact. [YTT, Theorem 2, Eqs. (35)–(44)](https://arxiv.org/pdf/2104.05954#page=6)

**Two exact examples.** For \(m=8\), \(b=3\), \(x=3-2\sqrt2\). On \(N=40,\ p=k=5\), retain all nonzero shifts congruent to \(0,\pm1,\pm2\) modulo 8, and also shift 20. Its degree 25 exceeds the numerator 24 given by YTT Eq. (17). In the \(k,N-k\) Fourier modes the eigenvalue is \(5\sqrt2-7>0\). The accompanying integer-interval program checks that all 39 nonconstant eigenvalues exceed \(0.071\). The original symmetry constraint \(x_j=x_{N-j}\) permits \(x_{20}=1\).

For \(m=8,k=34\), put the vertices in eight cliques of size 34. Join cyclic distances 1 and 2 completely. At distance 3 install a 5-regular bipartite graph by shifts \(0,\ldots,4\) in the forward direction, and at distance 4 join each vertex to the one with the same private index. The degree is \(33+4(34)+2(5)+1=180\). Balanced opposite angular counts imply exact equilibrium. The seven mean-cell Hessian modes are obtained by the cyclic Laplacian with coefficients \(2k,2k,2r,1\) at angular distances \(1,2,3,4\), respectively. The orthogonal complement has spectral floor \(k+2k\cos(\pi/4)+4r\cos(3\pi/4)-2\). Here \(r=5\). The interval program gives respectively \(>0.01\) and \(>65\). Formula (A) gives \(D_c=179\) since \(k\) is even, while (B) gives \(D\le180\), so this difference of one is sharp. The comparison concerns **circulant wiring with the prescribed standard twist**; it makes no exclusion about non-twist equilibria on circulant graphs or the abstract automorphism group of the example.

The 40- and 272-vertex examples were also verified locally by the unmodified official checker, each at A/L0 with score 0 because their connectivities \(25/39\) and \(180/271\) are below the scoring baseline. The 3,824-vertex finite-cap witness separately scored 9.199.

## Finite optimum for 4,000 vertices

**Theorem.** Suppose a homogeneous Kuramoto equilibrium on a graph of order \(3\le n\le4000\) has a Hessian positive definite modulo the constant direction. Suppose the set of its phases is a rotated regular polygon with \(m\ge2\) vertices and each phase appears exactly \(k=n/m\) times. Then
\[
 \frac{\delta(G)}{n-1}\le\frac{2614}{3823}=0.6837562123986398\ldots.
\]
The right side is attained, and attaining it requires \(m=16,k=239\). This is a statement about the possible pair of parameters. Several different graphs can realize the parameters. The assumptions allow the class sizes to be one and do not assume a shift, a rotation, or a graph automorphism.

The all-orders inequality (B) already supplies the required parent bound. For an independently verifiable finite computation fix any integer \(m/4<b\le m/2\) and use the dual parameter \(\lambda=(c_b^2-c_b)^{-1}\). Writing \(q=2b-1\) and \(K(t)=\sin(qt)/\sin t\), summation of the elementary cosine functions gives
\[
 U_{m,b}=\{q+\lambda[K(\pi/m)-(q+K(2\pi/m))/2]\}/m,\qquad
 \delta\le\lceil N U_{m,b}\rceil-2 .
\]
At \(m=19\) complete the phase cliques and use prime-polygon parity from (B).

`certify_envelope.py` evaluates a finite choice of \(b\)'s for each \(5\le m\le4000\) using outward-rounded integer arithmetic. It covers all **25,472** pairs \((m,k)\) with \(5\le m\le mk\le4000\). A choice of \(b\) need not minimize the variational expression to give a rigorous upper bound. Machin's identity encloses \(\pi\) by two rational arctangent sums. Every sine argument reduces to \([0,\pi/2]\), the alternating Taylor error is bounded by the next term, and no library trigonometric call is used. Exact rational divisions and rounding give \(\delta/(n-1)\le2614/3823\) in all cases, with only the pair \((16,239)\) reaching that upper bound.

## Attainment at exact phases

Take 16 cliques indexed cyclically, each of order 239. Give clique \(i\) the phase \(2\pi i/16\). Between cliques at cyclic distance 1, 2, 3, or 4 include all edges. Between cliques \(i\) and \(i+5\) insert a 232-regular bipartite graph, using the shifts \(0,\dots,231\) of \(\mathbb Z/239\). The reverse direction uses the transpose. Other pairs of cliques are unconnected. The graph is simple and regular of degree \(238+8\cdot239+2\cdot232=2614\). Every directed angular lag has as many neighbors as its negative, so these **exact angles** form an equilibrium.

The symmetric Hessian decomposes orthogonally into vectors constant on each cell and their orthogonal complement of vectors summing to zero in each cell, by biregularity. On cell-constant vectors the 15 nontrivial eigenvalues are
\[
 2\sum_{j=1}^5 a_j\cos(2\pi j/16)\,[1-\cos(2\pi j f/16)],\qquad 1\le f\le15,
\]
where \(a=(239,239,239,239,232)\). The integer-interval certificate verifies that each exceeds \(0.01779\). On the complementary subspace the full joined cliques give no off-diagonal terms. Writing \(c_j=\cos(2\pi j/16)\), the diagonal acts by \(239+2\cdot239\sum_{j=1}^4c_j+2\cdot232c_5\), including the clique Laplacian. The two remaining off-diagonal operators together have norm at most \(2\cdot232|c_5|\) by their absolute row and column sums. The resulting lower bound \(239+2\cdot239\sum_{j=1}^4c_j+4\cdot232c_5\) exceeds 846. Consequently the equilibrium is strictly stable at the claimed exact regular polygon, independently of the official checker's certification of a nearby equilibrium.


## General phase distributions

This statement allows any distribution of angles and any simple graph. Let \(\nu\) be the normalized empirical phase distribution and \(u=d\theta/(2\pi)\). Define \(D_{\rm arc}=\sup_I|\nu(I)-u(I)|\) over all half-open circular arcs. If the Hessian at a nonsynchronous equilibrium is positive modulo rotation, then
\[
\frac{\delta+1}{N}<
A_0+\frac{14\pi\sqrt3}{15}D_{\rm arc}^2,\qquad
A_0=\frac29+\frac{5\sqrt3}{6\pi}.
\tag{D}
\]
In particular, \(\delta/(N-1)\ge2760/3987\) implies \(D_{\rm arc}>0.04565723\). The coefficient in (D) is a proven upper bound, without a claim of optimality for phase distributions realizable by graphs.

**Proof.** In the entrywise trace comparison in (B) use the positive-part kernel \(f(t)=[1+(4/3)\cos t(1-\cos t)]_+\). It gives \((\delta+1)/N<\iint f(x-y)\,d\nu(x)d\nu(y)\). Write \(\rho=\nu-u\). Convolution of \(f\) with \(u\) is constant, so both mixed terms vanish in the difference from the uniform kernel energy. The mean of \(f\) is \(A_0\), obtained by integrating \((1+4\cos t-2\cos2t)/3\) from \(0\) to \(a=2\pi/3\) and dividing by \(\pi\); outside \(|t|\le a\) on the centered period the kernel vanishes.

Choose a periodic function \(F\) whose distributional derivative is the signed measure \(\rho\). A primitive is the difference of the cumulative angular masses, extended periodically. The difference between any two values of this right-continuous primitive is the mass of a half-open arc, with the other orientation covered by the complementary arc. Hence \(\operatorname{Var}_u(F)\le D_{\rm arc}^2/4\) by centering at its midrange. With coefficients \(\widehat f_j=(2\pi)^{-1}\int f(t)e^{-ijt}dt\) and \(\widehat\rho_j=\int e^{-ijt}d\rho(t)\), one has \(\widehat\rho_j=2\pi i j\widehat F_j\). Since \(f\) is continuous with piecewise smooth derivative of bounded variation, its Fourier coefficients are absolutely summable. Its double integral against \(\rho\) equals \(\sum_{j\ne0}\widehat f_j|\widehat\rho_j|^2\), including for atomic \(\nu\). Parseval bounds this sum above by
\[
4\pi^2\sup_{j\ge1}(j^2\widehat f_j)\operatorname{Var}_u(F).
\]

To evaluate the **one-sided** supremum put \(s_j=\sin(ja)/j\), \(s_0=a\), and \(d=\sqrt3/(6\pi)\). Integrating the cosine products gives \(3\pi\widehat f_j=s_j+2s_{j-1}+2s_{j+1}-s_{j-2}-s_{j+2}\). The first two multipliers \(j^2\widehat f_j\) are \(4/9-d\) and \(5d-8/9\). For \(j\ge3\) that is a multiple of 3, the signed sum divided by \(\sqrt3/2\) is \(-2/(j-1)+2/(j+1)-1/(j-2)+1/(j+2)<0\). For the other residues the multiplier equals
\[
\begin{cases}
d[4-2/(j+1)+4/(j-2)] & j\equiv1\pmod3,\ j\ge4,\\
d[4+2/(j-1)-4/(j+2)] & j\equiv2\pmod3,\ j\ge5.
\end{cases}
\]
The first expression decreases with \(j\); the second is at most \(4d\). The largest multiplier is \(14\sqrt3/(15\pi)\) at \(j=4\). This gives (D). The explicit density \(d\nu=(1+\varepsilon\cos4t)\,du\), \(|\varepsilon|\le1\), has \(D_{\rm arc}=|\varepsilon|/(4\pi)\) and centered kernel energy \(7\pi\sqrt3 D_{\rm arc}^2/15\), showing that this kernel estimate cannot have an error \(o(D_{\rm arc}^2)\) for arbitrary measures. This example asserts no realizability by equilibrium phases.

O’Keeffe’s pre-freeze Sec. III groups arbitrary stable graphs into phase templates and formulates their density optimization at fixed phases and masses as a semidefinite problem. The closed finite comparisons above use integer degree rounding, the equilibrium equation and the self-inverse circulant shift. [O’Keeffe, Sec. III, v1](https://arxiv.org/pdf/2610.21271v1#page=3)

The general Hessian weight used here is already present in Ling, Xu and Bandeira. Kassabov, Strogatz and Townsend use this weight to bound angular Fourier moments in an unrestricted synchronization theorem. Their result and the high-density constructions concern different observables from the explicit arc-discrepancy condition (D). [Ling, Xu and Bandeira](https://doi.org/10.1137/18M1217644) · [Kassabov, Strogatz and Townsend, Eq. (5)](https://arxiv.org/pdf/2105.11406#page=3)

## Benchmark scope and attribution

The pre-freeze irregular-phase construction of O’Keeffe gives an asymptotic lower bound \(0.6929077\ldots\) with a nonuniform distribution of phase locations and populations. Canale's construction uses two interleaved squares at a non-octagonal relative angle. Both can exceed our restricted optimum. The finite benchmark incumbent is \(2760/3987\approx0.6922498\). The existing public Commons issue reports Canale reproduction \(2743/3991\), also above our value. The proposed mathematical contribution is the exact finite maximum for a prescribed class of phase distributions on all graph topologies. Its attaining graph is a lower-density control for the unrestricted benchmark. We have identified no previous statement of this finite, arbitrary-topology extremum in the papers checked. [O’Keeffe, pre-freeze v1](https://arxiv.org/abs/2610.21271v1) · [Canale](https://arxiv.org/abs/2209.06362) · [Commons #65](https://github.com/OpenRSI-Foundation/physics-commons/issues/65)

OpenAI Codex assisted Yohtaro Soga with literature search, derivations, verification programs, independent adversarial mathematical assessments and drafting. The assessment included a separate Arb finite enumeration, an independent Fourier computation and direct checks of the exceptional graphs. The local tests used the unmodified official checker. Its score concerns the supplied graph. The finite maxima and discrepancy inequality have separate mathematical proofs. Text and data are distributed under CC BY 4.0 and the accompanying software under Apache-2.0.
