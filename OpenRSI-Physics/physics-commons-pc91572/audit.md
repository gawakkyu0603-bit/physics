# Independent technical review of PC-91572

I found no mathematical gap in the rooted series or its absolute tail bound. I reviewed [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738), the manuscript with SHA-256 prefix 8D8CF143661A and the enumeration program with prefix EE7A5B7D58C1.

## Prior results and scope

The finite normalization agrees with [Nagle's expansion](https://doi.org/10.1103/PhysRev.152.190) as described in [Watanabe and Fukumizu, (27), Theorems 6 and 8 and (29)](https://arxiv.org/pdf/0908.3850#page=17). At $\beta=-1/4$ their cubic graph has vertex weight $1/2$ and dimer weight $1/4$. Every matching has the same product $2^{-|V|}$. Their polynomial $\theta$ is therefore $(\sqrt5/4)^{|V|}M$. A support on $n$ vertices with $d$ vertices of degree three contributes $4^{-n-d/2}(-1)^n2^d=(-1/4)^n$.

[Abért, Csikvári and Hubai, Sections 2 and 3.1](https://arxiv.org/pdf/1405.6740#page=4) also allow convergent approximation by moments of the self-avoiding walk tree. The result reviewed here proves an absolute estimate for individual polymer tuples, with the alternating spanning-subgraph sum taken inside each coefficient $U$. It applies even when different polymer activities have independently changed phases. The finite subgraph expansion and the general connected-cluster identity are prior tools. This review makes no claim of exhaustive historical priority.

The formula is an exact convergent series. Each fixed degree needs only finitely many lattice edge subsets and connected-subgraph sums on intersection graphs. There is no unknown probability measure or matching count of unbounded order in the evaluation. The examples of a closed form or a fixed-dimensional elementary integral in the proposal remain stronger possible targets.

## Small supports and the final exploration step

I reran the supplied checker and independently grew connected **vertex sets** from the origin. At each size I took the union of all one-neighbor extensions and deduplicated by vertex set. There were 25,265 sets at size 10 and 235,014 at size 12. For each induced subgraph of minimum degree at least two, the only removable edges form a matching between degree-three vertices. I tried each such deletion and required connectivity. This bounded check gave the following counts.

| Vertices | Induced supports passing the degree test | Polymers with all degrees two | Polymers with two vertices of degree three |
|---|---:|---:|---:|
| 6 | 3 | 3 | 0 |
| 10 | 15 | 15 | 15 |
| 12 | 30 | 12 | 18 |

All other sizes through 12 gave zero. There is also a geometric check. A bridge forces a cycle on each side, hence exactly two hexagons joined by one edge at this size bound. Each possible bridge fixes the two faces, one at either endpoint excluding the bridge. They are disjoint. Without a bridge a subcubic connected graph of minimum degree two has no cut vertex. Its outer boundary is a simple cycle. In the unit-edge embedding the area it encloses is at most $144/(4\pi)$, less than five hexagon areas. Four hexagons have at most five shared edges since the triangular dual lattice has no clique of size four. This would give perimeter at least 14. Three hexagons must share three edges, giving an outer 12-cycle and leaving no room to include the central vertex. Two adjacent faces give a 10-cycle with the shared edge optional. Counting per vertex gives face density $1/2$, adjacent-pair density $3/2$, three-face meeting density one and possible-bridge density $3/2$. Multiplying by the number of vertices in a polymer reproduces the table.

The terminal vertex already has at least two occupied incident edges because any new occupied edge to an unprocessed vertex would keep the exploration alive. Thus it has at most one undecided edge and at most two local choices. Every other noninitial vertex has at most three choices. The bound $1/(8\cdot3^{j-2})$ is a lower bound on each successful path probability. The paths are disjoint even when failed or infinite explorations have positive probability. Weighting this inequality by $(8/9)(3w)^j$ gives the claimed tail. The total upper estimate is below $0.058661$.

## Cluster and boundary checks

In the minimum-spanning-tree grouping, a nontree edge can be added precisely when it is heavier than every edge of its fundamental tree path. The optional edges can be added together, giving the alternating cancellation and the tree majorant. Rooting the tree fixes one tuple label and leaves the factor $1/(r-1)!$. Splitting the other labels into child subtrees gives the exponential recurrence even with repeated polymers. The uniform bound on each marked polymer follows by summing the one-vertex estimate over its vertices. The nonnegative tree majorants permit removal of the height cutoff. For integer $K\ge0$, the factors $1/N$ and $e^{-N/100}$ then give the stated absolute remainder.

On an even torus the parity-preserving translations and the indicated reflection act transitively. The sum of root incidences over all roots is $N$ including multiplicities. As a check, the degree 12 contribution from single polymers has coefficient $30/12$. For a marked hexagon there are seven incompatible hexagons including itself. The pair contribution has coefficient $-3\cdot7/12$ after marking cancels the factorial. The net contribution is $3/4^{13}$.

The convergent connected series exponentiates to the normalized partition function near zero and hence throughout the disk of convergence. It selects the real logarithm at unit activity. A cluster of total size $N$ meeting the origin lies in its radius-$N$ ball, so each fixed coefficient stabilizes. Wrapping edges and one additional row or column cost at most a boundary-order number of binary decisions. Dividing by area handles every sequence with both side lengths diverging.

For a direct normalization check I counted matchings by deletion of one vertex or a matched pair, reproducing the three free counts 18, 148 and 2679. On periodic rectangles I also contracted column transfer matrices with local degree entries $(1,1,0,0)$ and $(4,0,-1,1)$. For incoming and outgoing horizontal bit sums $a,b$ at a vertically paired pair, the column factor for local vector $L$ is $L_a L_b+L_{a+1}L_{b+1}$. Alternating the vertical pairings and taking the trace gave matching counts 11208, 1158280, 121442320 and 1245921312 on $4\times4$, $4\times6$, $4\times8$ and $6\times6$ respectively. They agreed with direct deletion. In all four cases the second trace equaled $5^{|V|/2}$ times the first, as required by the tensor normalization.
