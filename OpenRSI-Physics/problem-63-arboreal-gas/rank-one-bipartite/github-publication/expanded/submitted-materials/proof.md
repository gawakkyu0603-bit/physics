# Coefficientwise negative edge correlation for rank-one weighted forests on four-by-n complete bipartite graphs

Yohtaro Soga, Independent researcher

## Result

Consider all acyclic edge subsets of the complete bipartite graph $K_{4,n}$, including the empty subset. Each forest has probability proportional to the product of its edge weights. Label the four vertices on the first side by rows and the other vertices by columns. Fix any distinct edges $e,f$. On all other (ordinary) edges impose $w_{ij}=a_i t_j$, with independent positive parameters for each row and each column. Give $e,f$ any positive weights.

**Theorem.** For every $n\ge2$, the inclusion indicators of $e,f$ have strictly negative covariance. After removing the two marked weights from the four mark-conditioned partition functions, the corresponding Rayleigh difference has nonnegative integer coefficients in all the row and column parameters. A positive lower bound is given below. The theorem includes disjoint marked edges and arbitrarily many columns.

D. Titov's earlier [Physics Commons Issue #377](https://github.com/OpenRSI-Foundation/physics-commons/issues/377) proves a column-inhomogeneous result up to width six; the ordinary edges in each column share its activity and the marked edges can have arbitrary positive weights. We use Titov's active-column reduction and retain the individual row degrees throughout the signed computation. At width four this permits a common vector of four arbitrary row factors in every column. At equal row factors our rectangle lower bounds reduce to Titov's bounds. The approaches share their homogeneous and column-only special cases. Existing results also cover incident pairs at arbitrary edge weights and unbounded complete bipartite graphs at common fugacity. The restricted disjoint-edge theorem and the refined polynomial certificate are the substantive claims here. The unrestricted weighted problem and the search for a positively correlated example remain open. Detailed comparisons and sources appear in `sources.md`.

## Rayleigh difference

Let $Z_0,Z_e,Z_f,Z_{ef}$ be the sums over forests with the indicated *exact* intersection with the two marked edges, omitting their weights. Thus the normalization equals

$$
 Z=Z_0+w_eZ_e+w_fZ_f+w_ew_fZ_{ef}.
$$

Writing $I_g$ for the indicator of edge $g$, direct expansion gives

$$
 \Delta=Z_eZ_f-Z_0Z_{ef},\qquad
 \operatorname{Cov}(I_e,I_f)=-\frac{w_e w_f}{Z^2}\Delta .
$$

We count ordered pairs of forests. Their sign is positive when the first forest contains exactly $e$ and the second exactly $f$. Their sign is negative when the first contains neither and the second contains both. Ordinary edge occurrences contribute one factor $a_i t_j$ in each copy in which they appear.

## From arbitrary size to a finite calculation

Mark the set $J$ of columns containing $e$ or $f$, of size one or two. For an ordinary column $j\notin J$, let $S,T$ be the row subsets attached to $j$ in the two copies. Call $j$ active if $\max(|S|,|T|)\ge2$. Each inactive column can be inserted freely without merging any row components. Summing all its choices gives the independent factor

$$
 B_j^2=\Big(1+t_j\sum_{i=1}^4 a_i\Big)^2 .
$$

Process active columns first, in any fixed order, and marked columns last. For one forest the state is the partition of the four rows into connected components of the partial graph, restricted to the rows. Inserting a new column touching $S$ creates a cycle exactly when two touched rows were already in the same block. Otherwise it merges the touched blocks and decreases the block count by $\max(0,|S|-1)$. This criterion includes empty and singleton attachments; there is a unique forest edge choice for each such subset. Row-free components do not affect subsequent insertions. This proves by induction that a sequence accepted by the rule specifies one forest, and every forest is counted once.

In a legal pair, every active insertion decreases the combined number of blocks by at least one. Initially there are eight blocks and always at least two. Thus the number of active columns is at most six. For an active column define $d_j=|S|+|T|$, necessarily between 2 and 8. For each marked column $c$ record its number $\alpha_c$ of ordinary edge occurrences across the copies. Record also the vector $r=(r_1,r_2,r_3,r_4)$ of ordinary edge occurrences in the four rows, excluding the inactive columns. These numbers obey

$$
 \sum_i r_i=\sum_{j\in U}d_j+\sum_{c\in J}\alpha_c ,
$$

where $U$ is the set of active ordinary columns. The signed integer coefficient for given $d,\alpha,r$ is invariant under permuting the active columns together with their degrees. This follows by relabelling the two forests, leaving all marked columns and row labels fixed. Denote this coefficient by $C_{\mathrm{sort}(d),\alpha,r}$. Each $d$ on a labelled $U$ is still used once in reconstructing the full polynomial:

$$
 \Delta=\sum_{U\subseteq [n]\setminus J, |U|\le6}
 \prod_{j\notin U\cup J}B_j^2
 \sum_{d:U\to\{2,\ldots,8\}}\ \sum_{\alpha,r}
 C_{\mathrm{sort}(d),\alpha,r}
 \prod_{i=1}^4a_i^{r_i}\prod_{c\in J}t_c^{\alpha_c}\prod_{j\in U}t_j^{d_j}.
$$

The empty degree sequence is included. No factorial appears because sorting is used only for looking up a coefficient. The expression is valid when some row or column parameters coincide or vanish by polynomial substitution.

## Exact finite certificate

The standard-library program `rank_one.py` exhausts the signed coefficients above. It starts with an ordered pair of discrete partitions. At each active column it considers every pair of legal masks, groups transitions by total degree and destination, and propagates the multiplicity and row degrees. Only nondecreasing sequences of degrees are needed. At each prefix, including the empty one, it separately attaches the marked columns in each copy for each required mark pattern. The product of the two counts is taken with sign $+$ for $(e,f)$ and sign $-$ for $(0,ef)$. No condition is imposed on the final partition.

For a fixed degree sequence the code stores the first three row exponents and the one or two marked-column exponents as digits in base 17. The fourth row exponent is determined by the displayed degree sum. There are at most eight processed columns, so each row has at most 16 occurrences across the two copies. Each marked column has at most eight ordinary occurrences. All intermediate codes are sums of contributions from partial graphs with the same bounds. Consequently integer addition is carry-free and the keys distinguish all monomials under consideration.

Row and column relabellings reduce the marked positions to three types. Direct integer enumeration gives 75 reachable degree sequences (including the empty sequence). Counts below run over all these sequences, with each nonzero signed coefficient counted once for its sequence, marked column degrees and row degrees.

| Marked positions | Positive coefficients | Negative coefficients | Minimum positive | Maximum |
| --- | ---: | ---: | ---: | ---: |
| In the same column | 7,744 | 0 | 1 | 18,144,000 |
| In the same row | 14,026 | 0 | 1 | 376,320 |
| In different rows and columns | 8,468 | 0 | 1 | 60,480 |

The code explores a degree only when there is a legal move from a reachable state; other profiles have zero coefficient. The recurrence therefore certifies coefficientwise nonnegativity on every active slice. Each remaining factor in the reconstruction has nonnegative coefficients, proving the full polynomial assertion. The companion script reads a weighted $K_{4,4}$ control and checks it by directly enumerating edge subsets, independently of this transfer.

## Strictness, explicit bounds and the dilute limit

Let $\mathcal R(e,f)$ consist of the four-cycles containing both marked edges. For a rectangle $R\in\mathcal R(e,f)$, let $J_R$ be its two columns and $P_R$ the product of the weights of its two ordinary edges. The proof gives the stronger inequality

$$
 \Delta\ \ge\ \sum_{R\in\mathcal R(e,f)}P_R
                    \prod_{j\notin J_R}B_j^2 .
$$

To see which positive slices supply the bound, consider first distinct marked columns. Use $U=\varnothing$ and choose one ordinary occurrence in each marked column. For marks in the same row $i$, the rectangle terms sum to $t_ct_d\sum_{h\ne i} a_h^2$. For marks in different rows $i,k$ the unique rectangle contributes $a_i a_k t_ct_d$. For two marks in the same column $c$, in rows $i,k$, take $U=\{j\}$ for each $j\ne c$, $d_j=2$, and no ordinary edge in column $c$. The rectangle for this $j$ contributes $a_i a_k t_j^2$. In each case the other columns give the displayed inactive factors.

Indeed, with two ordinary occurrences, assign fixed ordinary subsets in the two copies. If acyclicity is ignored, the two mark patterns cancel for this fixed allocation, and assigning the marks does not change whether an ordinary column is active. Each positive-pattern copy has at most three edges and is a forest. In the negative pattern only the second copy can contain a cycle. It does so precisely when both ordinary edges complete a rectangle together with its two marked edges. Thus each such rectangle contributes $+1$ once, even if several rectangles later supply the same monomial. All other active-slice coefficients are nonnegative by the certificate. Every pair lies on at least one rectangle when $n\ge2$, proving strictness at positive weights.

More simply, $\Delta\ge\sum_R P_R>0$. Under simultaneous rescaling of all ordinary weights by $s$, with marked weights fixed, this latter bound has the exact leading coefficient:

$$
 \Delta(s)=s^2\sum_{R\in\mathcal R(e,f)}P_R+O(s^3)\qquad(s\downarrow0),
$$

where the $P_R$ use the unscaled ordinary weights. Degrees zero and one cancel for the same reason; at degree two the four-cycle allocation is the only possible cycle. The leading coefficient statement holds for any simple bipartite graph. The global bound uses the sign certificate for the present family.
