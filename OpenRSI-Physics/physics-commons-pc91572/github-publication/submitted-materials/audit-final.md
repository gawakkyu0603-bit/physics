# Final review of the branch expansion for PC-91572

I found no mathematical obstruction to the strengthened series, its uniform bounds or the local limit in Section 5. I read the size cutoff $K$ and graph radius $R$ as nonnegative integers. This review covers the following SHA-256 prefixes.

| File | Prefix |
|---|---|
| proof.md | CC130701B70C |
| words.py | 50269E873798 |
| independent.py | 1DF5EFE946A9 |
| prior.md | 71B83D46FB19 |

## Scope and prior result

I checked the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738), [Watanabe and Fukumizu, (27), Theorems 6 and 8, Corollary 2](https://arxiv.org/pdf/0908.3850#page=17), [Abért, Csikvári and Hubai, Sections 2 and 3.1](https://arxiv.org/pdf/1405.6740#page=14) and the [fixed earlier calculation, lines 67–155](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L67-L155). The earlier calculation already supplies the rotation, a grouped edge series and coefficientwise branch integration. For a cubic graph $\beta=-1/4$ gives monomer and dimer weights $1/2,1/4$, so each matching contributes $2^{-|V|}$. The known circle bound concerns the one-variable polynomial. The Chebyshev expansion in prior.md has the right normalization because $x^2/4-1=\cos(2\theta)$ at $x=2\sqrt2\cos\theta$.

The additional result controls the sum of absolute values over polymer tuples **after** the alternating sum defining each $U$. The grouped edge estimate alone cannot justify this exchange or a disk of complex branch values. The new estimate also controls the earlier local ratio at fixed edge activity before any truncation. The formula meets the explicit independence tests in the question. It is an analytic series and leaves an elementary closed form or fixed-dimensional elementary integral open. I did not establish historical priority.

## Weighted estimate and cluster argument

Every occupied edge has one later endpoint. Hence the product of local choice counts is at most
$$
 4\cdot3^{j-1}(2/3)^{1+b(P)/2}
 =8\cdot3^{j-2}(2/3)^{b(P)/2}.
$$
This includes the last vertex, which cannot acquire another occupied edge. No second last-step improvement is assumed. I tested two alternative exploration orders, selecting the pending vertex with the smallest or largest prescribed occupied degree, breaking ties lexicographically. All 511 successful paths through size 14 in each run satisfied the probability bound by exact integer comparison and yielded the same counts.

The geometry covers both bridges and simple outer boundaries. A bridge forces two disjoint hexagons at this size bound. In the absence of bridges, a cut vertex needs at least four incident edges. The isoperimetric bound excludes five faces and the missing four-clique in the dual excludes four. The perimeter of three mutually adjacent faces already uses twelve vertices. The two-face shared edge is optional. These cases reproduce the five nonzero counts. Both supplied programs ran separately under Python with the flags `-I -B` and returned the same weighted upper estimate
$$
 \frac{1466929083691507086058473}{25000000000000000000000000}<0.058678.
$$

The spanning-tree majorant includes coincident polymers. Marking one label changes $1/r!$ to $1/(r-1)!$. The sum over all root incidences cancels the denominator $N$, leaving $1/|V|$ after averaging. The weighted estimate controls the absolute terms at unit markers multiplied by $Ne^{N/100}(3/2)^{B/2}$. For $B>2m$, evenness gives $N\ge B\ge2m+2$, so division gives exactly (3). Increasing the two marker radii by a common factor $e^{1/400}$ costs at most $e^{N/160}$, within the margin. The analytic logarithm is fixed at zero activities. Independent phase factors preserve the bound. The per-site identification by transitivity requires homogeneous activities.

## Local ratio

The unrestricted denominator and the polygon normalization are nonzero by restriction of the same expansion to subgraphs of the plane. A root marker of modulus up to $e^{1/200}$ costs at most $e^{N/200}$. Differentiating the finite logarithm counts each occurrence of a branch at the root, including repeated tuple labels. Averaging this count on tori gives $B$ upon summing over all roots. This proves the limiting identification with $S\partial_S h$.

An induced patch retains every tuple supported inside it with unchanged coefficient. An omitted marked tuple reaches distance at least $R+1$, so its connected union contains at least $R+2$ vertices, also a lower bound on $N$. Only one missing tail occurs. The root branch count is bounded by the root incidence count, giving the claimed uniform error. Every marked term contains $S^B$ with $B\ge2$. The real interval estimate gains $S^2$ and integration against $dS/S$ gives the factor $1/2$.

## Additional exact tests

* I compared all edge coefficients through degree 18 at $S=1$ with the earlier matching-root formula. For the self-avoiding walk tree I computed the return generating series recursively as $R_v=(1-z\sum_{u\text{ child}}R_u)^{-1}$, truncating one degree lower at each child. The coefficient of $z^{18}$ at the root was $472072258519041$. Writing $\mu$ for evaluation on these even moments, the coefficient at degree $j$ was $(-1)^{j+1}/(2j4^j)-\mu(T_j(1-x^2/4))/(j2^j)$. For the polymer calculation I extended the enumeration to size 18. In addition to singletons, the pairs contributed $-7/(4\cdot4^{12})$ at degree 12, $-15/4^{16}$ at both 16 and 17 and $-12/4^{18}$ at 18. Each two-face support meets ten hexagons and each three-face perimeter meets twelve. For three hexagons with the first fixed, there are 31 ordered triangle cases and 54 path cases including repetitions. Their contribution at degree 18 is $(2\cdot31+54)/(12\cdot4^{18})$. All 18 coefficients agreed exactly.
* I computed the marked ratio on the radius-three ball and on the $2\times7$ free patch rooted at $(1,3)$. I enumerated every edge subset of these graphs with 21 and 16 edges respectively, rejecting degree one. In variables $x=t/4$, $y=2S$ each allowed subset contributes $(-1)^N x^E y^B$. Formal division of the marked numerator by the unrestricted sum gave the same coefficients at every $(E,B)$ through $E=24$ as enumerating multisets of up to four connected polymers, summing connected spanning subgraphs for $U$, marking all root branches and dividing by the multiplicity factorials. The two tests used 14 and 13 distinct polymers respectively.
