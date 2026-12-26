# Independent computational review of the Heawood–Pappus pressure crossing

**Verdict.** I found no gap in the affirmative answer to [PC-91003, proposal #8979](https://github.com/OpenRSI-Foundation/physics-commons/issues/8979). The argument covers all finite sizes, includes disconnected networks and controls both branches of the clipped energy. The classification of equality and the stated short interval of Pappus optimality also pass the checks below. The proof is computer-assisted. This is a separate AI-assisted mathematical audit, with no claim of formal verification or editorial acceptance.

## Scope and prior work

I checked the proposal against Zhang and Cui's [fixed note](https://github.com/DelicateNorman/cubic-fermion-pressure/blob/cb7af95a1487210488ca6ddcfadc8d6bc72e3918/proof.tex). Section 3 of that note states the bound through $0.6666693$. Sections 4–7 introduce the matrix $R$, the quantities $r,V,T$, the description of the six neighbors, the outside slots and the minimization over partitions. Their pointwise inequality has a correction that cancels in the trace. The proposed solution retains this incidence description and changes the spectral comparison. In particular its small-$r$ test bounds $T+2(9r-V)$ directly at each point. I found no use of the prior finite scan as a size cutoff.

The ordinary energy result in [van Dam, Haemers and Koolen, Theorem 1](https://arxiv.org/pdf/1210.8273#page=2) gives the value $H$ at zero chemical potential. [Arizmendi and Fernandez Hidalgo](https://arxiv.org/pdf/2102.13237) give a polynomial approach to graph energy using the second and fourth moments. These comparisons establish the context of the argument. This review does not adjudicate priority across the literature.

## Why different bounds may be used at different points

One singular value $\sigma$, including zero, contributes $\mu+\max(\mu,\sigma)$ to the sum over its two energies when $\mu\ge0$. With $2n$ sites this gives
$$
2\mathcal P_G(\mu)-\mu=\frac1n\sum_p E_p\max(\mu,\sqrt{x}).
$$
Each $E_p$ is a positive probability functional on the spectrum of $X$. The sign required for a pointwise estimate can therefore be checked before averaging. No single polynomial needs to be chosen for the whole graph.

Writing $Y=X-2I$, the diagonals of $XR$ and $YR$ both equal $r$ because $R_{pp}=0$. Also $V=(R^2)_{pp}$ and $T=(RBB^{\mathsf T}R)_{pp}$. From $R=Y(9I-X)$ one obtains
$$
E_pD=12,\qquad E_pDy=r,\qquad
E_pDy^2=9r-V,\qquad E_pDy^3=7(9r-V)-T.
$$
These identities require no transitivity assumption. In particular $E_p D(x-3)^2=7r-V+12$ is a nonnegative integer. Using $E_px=3$ and $b=\sqrt3$ gives
$$
E_pL+12G=1+2m/3+12((b-1)/18-m/27)
=(3+6b+2m)/9=H.
$$

## Independent scalar checks

I reran the supplied verifier under Python 3.14.11 and reproduced all five rows and the reported coefficient minimum. I also evaluated the constants using rational enclosures obtained by integer square roots at scale $10^{18}$. The simplified identities
$$
G=(b-1)/18-m/27,\qquad d=m/81-1/108
$$
give the intervals in the solution. In the quotient after removing $(s-b)^2$, the three nonconstant coefficients in descending order reduce to $9d$, $(27+18b)d$ and $9G+54(1+b)d$. The stated coarse bounds suffice because
$$
0.687242-9(0.046)-27(0.007)=0.084242>0.084,\qquad
486(4.733)^2<150000(0.084).
$$
The remainder on the constant branch is valid since $36/150000<0.010$. The comparison at $x=0,9$ follows directly from the chord. For the second polynomial the lower correction $-6526$ in units of $10^{-6}$ suffices on the entire interval, so the constant branch is also covered.

For the square-root branch of the second polynomial I interpolated $P$ exactly at integers $0,\ldots,9$. Its coefficients, starting with the constant, are
$$
(2061726,-2312758,316386,105462,93042,31014,-25110,-8370,1674,558).
$$
I used the Sturm sequence starting with $P,P'$ and taking negative Euclidean remainders, rescaled by positive factors. Its signs at $0$ and $3$ were respectively
$$
(+,-,-,+,+,-,-,+,+,+),\qquad (+,+,+,+,-,-,-,+,-,+).
$$
Both have four variations. With $P(0)>0$, this proves strict positivity throughout $[0,3]$. Separately, Newton interpolation at $z=0,\ldots,9$ of each transformed degree-nine polynomial recovered all 300 coefficients. Their minimum was $2255730468750$, attained for $h=14$ at degree nine.

## Independent exhaustive search of the local records

I started with all $2^{12}$ subsets of possible edges between distinct distinguished pairs. For each subset I formed all triangles present in it and tried every subset of those triangles as lines. I rejected repeated edges, assigned every remaining edge to a two-neighbor line, and rejected vertices on more than two of these additional lines. This counted 2,038 records over all $r$, including the two labeled records at $r=0$. This generation order permits triangles whose three edges come from three separate lines.

For $0<r<12$ I inserted each individual slot into every compatible existing group and into a fresh group. Groups were ordered by first occurrence. I visited every complete partition without cost pruning or memoization. Slots with the same singleton label remained distinct. Any physical outside point has at most three occupied slots, with disjoint labels because pairs cannot repeat. Ignoring completion constraints enlarges the search and can only lower its minimum.

For a separate evaluation of the cost, I retained the exact line squares through the root, inside the six and on two-neighbor lines. On singleton lines I used $z^2\ge -z$ for integer $z$. Their combined lower contribution is the sum of $d_j-e_i/2$ over singleton slots of label $i$ placed at outside point $j$. On wholly outside lines I used $(\sum d_j)^2\ge\sum d_j^2$, charging $(3-|J|)d_j^2$ to a group $J$. Adding $18r-2V$ gives the same relaxed lower bound on $T+2K$ as the manuscript's calculation with $\phi$. This evaluation avoids the global regrouping of the linear terms.

| $r$ | Records | Complete partitions | Minimum bound $M$ | $62M-2040-470r$ |
|---:|---:|---:|---:|---:|
| 2 | 0 | 0 | — | — |
| 4 | 24 | 72 | 66 | 172 |
| 6 | 40 | 808 | 84 | 348 |
| 8 | 168 | 13,272 | 104 | 648 |
| 10 | 264 | 483,336 | 112 | 204 |

The minima over 497,488 partitions across 496 records agree with the manuscript. The last column is a lower bound on $10^6$ times the score deficit at a point. In particular the smallest certified deficit here exceeds $1/150000$. In the supplied subset recursion, every admissible group containing the first remaining slot has that slot as its least index. Indexing the group lists by the least member therefore omits no option.

## Equality and a test with partial saturation

The case $r=0$ gives a saturated clique of seven points. The four other lines give a Latin square of order two and hence the Fano incidence graph. In every other connected component a point with $r>12$ has a strict deficit from $d<0$. At $r=12$ a positive integer remainder suffices. A vanishing remainder forces the local spectral support into $\{0,3,9\}$. Connectedness of the incidence graph implies connectedness of the point graph, so the spectral projection at 9 is the constant projection. The diagonal identity $54/n=6$ forces $n=9$.

I specifically tested whether a single exceptional point could incorrectly force global equality. With nine points the complement of the point graph is 2-regular. For a fixed labeling of each cycle type, I recursively covered the least remaining edge by each possible triangle and removed its three edges. For types $(9),(3,6),(4,5),(3,3,3)$ this yielded respectively $2,6,0,12$ decompositions. I checked all four rooted moment identities by integer matrix multiplication for each decomposition and for the seven-point reference network.

The $(3,6)$ case shows why the distinction matters. For example, the lines
$$
035,\ 047,\ 068,\ 136,\ 148,\ 157,\ 237,\ 246,\ 258
$$
use the digits as individual point labels. The first three points have $(r,E_pD(x-3)^2)=(12,0)$ and the other six have $(10,14)$. The proof correctly requires **all** points to be exceptional to conclude Pappus. Then $C^2+3C=6\mathbf1\mathbf1^{\mathsf T}$ forces identical neighborhoods for nonadjacent vertices. Each class consists of a point and its two nonneighbors. The three classes give a Latin square of order three, unique up to relabeling.

Finally a connected competitor different from the two reference graphs either has a certified deficit at every point or has nine points with at least one certified deficit. The uniform score gap $1/1350000$ follows. Below $m$, monotonicity preserves that gap and the Pappus score declines by $2(m-\mu)/9$ relative to $H$. The 1-Lipschitz estimate preserves a strict gap from $H$ for the other competitors over the stated right interval since $1/1500000<1/1350000$. Site-weighted averaging gives the disconnected equality cases. The pressure slopes follow from $(1+0)/2=1/2$ and $(1+2/9)/2=11/18$. This argument gives a sufficient right interval and leaves its maximal length open.

## Author response

The final arithmetic checks explicitly require the quotient margin, denominator bound, least coefficient, counts, minima and pressure gap in addition to the original positivity tests. The proof covers disconnected graphs by size-weighted averaging.
