# Explicit tail bound for every size at least 84

Use the notation and formulas (1)–(2) of [the main proof](proof.md). The following estimates replace the unspecified threshold in its asymptotic argument.

## 1. A cycle of length at least 41

For every $M\ge41$ and every nontrivial partition $\nu=(a,b,c)$ of $M$ with at most three rows, we claim

$$
 a_M(\nu)\le A/M,\qquad A=5/4.
$$

Write $k=b+c$, $T=T(\nu)$ and $z=f_\nu/T$. For $k=1$ transitivity gives zero. For $k=2$ use the three orbit counts in section 3 of the main proof. Both fractions are at most $1/(M-3)\le A/M$. It suffices for $k\ge3$ to bound the sum $S$ of absolute normalized characters of all nonidentity powers by $1/4$.

If $k\le M/3$, equation (2) gives

$$
 z\ge \frac{3}{8(k/2+1)}.
$$

Indeed $b\le a/2$ and $c\le a/4$. The final factor $(b-c+1)/(b+1)$ is at least $1/(k/2+1)$ since $b\ge k/2$ and the factor increases with $b$ at fixed $k$.

For $3\le k\le5$ one thus has $z\ge1/10$. In (1) the outside count $t=h_2+h_3$ belongs to $[k-2,k]$ with at most two terms for each value. For a single such term, the total number of fixed words over nonidentity powers is bounded above by

$$
\begin{array}{c|ccccc}
 t&1&2&3&4&5\\\hline
 \text{bound}&0&M/2&2M/3&M^2/4&4M/5 .
\end{array}
$$

The cycle length $d\ge2$ must divide $t$, and there are at most $\varphi(d)$ such powers. For prime $t$ just one outside cycle is possible. For $t=4$, length two gives at most $2\binom{M/2}2$ assignments and length four at most $2M/4$, totaling $M^2/4$. A term requiring a cycle length that does not divide $M$ contributes zero. Hence for $k=3$, $S\le10(7M/3)/\binom M3$, and for $k=4,5$, $S\le10(M^2/2+4M)/\binom M4$. Both bounds are below $1/4$ at $M=41$ and decrease thereafter.

For $k\ge6$, every valid shifted triple $h$ in (1) satisfies $T(h)\le T$. Its first count is at least $a$ and its last count at most $c$, so it is obtained by transferring units from later to earlier positions. For instance, if the middle count decreases, its deficit and that of the last count both go to the first. If it increases, the last count supplies both increases. Each transfer from a weakly smaller count to a larger one can only decrease the multinomial. Thus the fixed-word bound $T(h)^{1/d}$ from section 4 gives

$$
 S\le 6z^{-1}\big(T^{-1/2}+2T^{-2/3}+M T^{-3/4}\big).
$$

The three terms distinguish orders two, three and at least four. Use the following bounds.

| Range | Lower bound for $T$ | Upper bound for $z^{-1}$ |
|---|---:|---:|
| $6\le k\le M/3$ | $\binom M6$ | $(8/3)(M/6+1)$ |
| $k>M/3,\ c\le M/5$ | $\binom M{14}$ | $(M+2)^2/2$ |
| $k>M/3,\ c>M/5$ | $256\binom M{14}$ | $(3M/5+2)^3/2$ |

In the last two rows $k,a\ge14$ so $\binom Mk\ge\binom M{14}$. In the second row $a\ge2M/5$, so $(a-c+2)/(a+2)\ge1/2$ and $(a+1)(b+1)\le(M+2)^2/4$. In the last row $\binom kc\ge2^c\ge256$, $a\le3M/5$, and the numerator in (2) after removing $T$ is at least two.

Each resulting bound on $S$ decreases for $M\ge41$. Indeed $\binom M r/M^r$ increases for fixed $r$ and each polynomial factor grows at most as its degree, including the extra $M$ in the last term. At $41$ the three lower bounds on $T$ exceed $2^{22},2^{35},2^{43}$ and the three upper bounds on $z^{-1}$ are below $21,925,10000$, respectively. Rounding down each exponent in the denominators, for the corresponding pairs $(u,w)=(22,21),(35,925),(43,10000)$ we get

$$
 6w\big(2^{-\lfloor u/2\rfloor}+2\cdot2^{-\lfloor 2u/3\rfloor}
 +41\cdot2^{-\lfloor3u/4\rfloor}\big)<1/4 .
$$

This proves the cycle claim.

## 2. The product and the mixture for $N\ge84$

Every block length belongs to $[N/2-1,N/2+1]$. Put $q=43/84$ and $L=N/2-1$. The marginal branching probabilities $P_j$ of section 5, for $k=b+c\ge3$, satisfy $P_j\le3/20$. Indeed, the power there is at most $q^k$, and the prefactor is

$$
 \left[(1-b/(a+1))(1-c/(a+2))\right]^{-1}
 \le (1-k/(a+1))^{-1}\qquad(k\le N/3).
$$

For $3\le k\le6$ this gives at most $(79/73)q^3<3/20$ for $P_j$. For $7\le k\le N/3$ use $2q^7<3/20$. For $k>N/3$ the crude bound $(N+2)^2q^{N/3}$ is below $3/20$ at $84$ and decreases.

For the simultaneous event, the dimension of $S_m\times S_n$ invariants equals the multiplicity in the permutation module of $m$-element subsets by Frobenius reciprocity. Equivalently, an intertwiner out of this transitive permutation module is specified by the image of a fixed subset, which can be any vector fixed by its stabilizer. This binary word module has no three-row constituent by Schur–Weyl duality on $(\mathbb C^2)^{\otimes N}$. For $\lambda=(N-k,k,0)$ formula (1) applied to the subgroup projector gives the difference between its numbers of orbits on $k$- and $(k-1)$-subsets. For $s\le N/2$ its orbit count on $s$-subsets is $1+\min(s,m,n)$, by counting the number in the first block. The difference is at most one. Equation (2) now gives

$$
 P_{mn}\le\frac{N+1}{\binom N3}
$$

because for these two-row shapes $f_\lambda=\binom Nk(N-2k+1)/(N-k+1)$, with $3\le k\le N/2$.

The sum of the mixing probabilities of the two-block branches is at most one. The mixing probability of the full-cycle branch is exactly $1/N$, and its invariant fraction is at most $A/N$. The mixed acceptance on any sector with $k\ge3$, multiplied by $N$, is bounded by

$$
 \frac{N(N+1)}{\binom N3}
 +\frac{3AN}{10L}+\frac{NA^2}{L^2}+\frac AN .
$$

All four terms decrease for $N\ge84$. Their sum there is $43888147/46879728<1$. Together with the exact three-sector calculation in section 3, this proves equality to $1/N$ for the worst error of the construction for every $N\ge84$.
