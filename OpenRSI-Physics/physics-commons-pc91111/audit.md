# Independent audit of the diagonal-pair lower bound for PC-91111

**27 December 2026, 06:21–06:29 UTC.** The revised lower bound (1), two-sided estimate (7) and equivalence in Section 4 passed the checks below. I found no counterexample to these statements. The upper asymptotic for the all-plus selection in [Issue 9576](https://github.com/OpenRSI-Foundation/physics-commons/issues/9576) remains open. The isolated-row calculation concerns a different initial condition.

## Scope and independent computation

I compared the problem statement and the [proposers' pinned note](https://github.com/DelicateNorman/contrarian-heat/blob/57d027aa85b6d32ffb8a067435569fbf1ee8a08d/proof.md) with the local proof. The earlier value of the fixed-background diagonal pair and the stationary energy balance are already in that note. The new step checked here is the lower bound for an arbitrarily evolving exterior and its combination across overlapping blocks. This audit does not certify priority or recheck the earlier expansion at higher orders.

I ran both commands with Python and NumPy.

~~~sh
python -B check.py
python -B audit.py
~~~

The reviewed files have these SHA-256 digests.

~~~text
2aa667dd26b0f8fb09299afeffd691173533c22652c88382695eeeb14246ab39  proof.md
93627edbba5144654ff1eb692940efe8461b4718ddb618bb72a5f8e9f84ed627  check.py
cf6efbc4b570857166c14d0408bae8c6294a9359932f7e402182f89fdf823f99  audit.py
~~~

The independent program uses the physical grid in row order, with bit one denoting a plus spin. It counts agreeing internal edges by incrementing both endpoints, intersects the attainable gain interval with the five candidate gains and uses paired array slices to compute flip differences. The final verification takes ordinary Python integers and enumerates individual exterior spins incident on each updating site. It computes the payoff after and before a flip directly. For a lower bound the sum of the separate minima is valid even if choices at different sites are correlated. An analogous statement with maxima applies to the upper bound. No independence across exterior assignments or times is needed. Independent here refers to the implementation and derivations. I used the specified matrix and iteration and read the accompanying proof and code.

Both programs give the same digest of the integer table in canonical order. I also compared all 65,536 entries directly after reindexing, with zero mismatches.

~~~text
049f1230366a5d0b2da2b6e606a26e6340d3366043beb75ffd3801ce12d080f1
~~~

| Quantity | Smallest | Largest | Number at minimum |
|---|---:|---:|---:|
| $G_U$, uniform ring | 0 | 0 | 32 |
| $G_U$, mixed ring | 55,914 | 474,966 | 4 |

The integer table has range $[-22920000,7324474]$ and sum $-342658830064$. In the main program, at the start of each update $|U|\le 10^9$ is checked. Each site's summand has absolute value at most $4\cdot10^9+12B$. The accumulated sum and the update are well inside the signed 64-bit range. Division by 32 rounds down, also for negative values. The final replay is sufficient by itself once the table is known. Its validity has no dependence on an asymptotic convergence of the iteration.

## Generator and packing

A flip changes the energy by $s_i\sum_{j\sim i}s_j=-\tau_i g_i$. Multiplication by the flip rate gives $-\tau_i r_i$, including zero on ties. After stationary averaging the two type totals are equal. This gives the weights in (2) globally. Dividing the certificate by $2B$ gives those same weights pointwise and uses the tie rate $1/2$. The mixed-ring margin $55914/(2B)$ exceeds $1/80$. An exterior flip never changes the block function. The extension to the other diagonal follows by reflection.

A shared endpoint forces the other endpoint into the first block. A distinct present pair therefore uses two fresh sites. For a displacement to give an overlap it has a representative in $[-3,3]^2$. Requiring both endpoints to be outside eliminates the union of two $4$ by $4$ squares of displacements with overlap $3$ by $3$. This leaves 26 possibilities per orientation before checking that the new block admits the original pair. I tested all anchors and both orientations modulo every $L$ from 6 to 18 with one reference pair. For $L=6$ there were 26 possible competitors before testing both directions and 24 after. For $7\le L\le18$ the counts were 52 and 50. The displacement argument gives the required upper bound for arbitrary $L$.

The revised text specifies independent uniform priorities and handles the zero-probability conditioning at $p=0,1$. Conditional on a present candidate the other pair requires two independent fresh contrarians, giving $\mathbb E[N]\le52p^2$ under that conditioning. Independence among competitors is unnecessary. Convexity supplies the lower bound for the expected retention probability. The priorities are independent of the spin process given the types, so the stationary drift still integrates to zero after selection. The mixed-ring term uses the deterministic retention probability bound $1/53$, giving the denominator 4240. No contrarian counted by $R$ is in a retained block. Its weighted gain is at least three when strictly positive.

## Upper comparison and limit order

With a uniform ring, the nine count states give the stated center identity. For the upper comparison the contribution of the correction $-H_Q/2$ has sign $+\sum_{i\in Q}\tau_i r_i/2$. This cancels the aligner contribution when the corrected drift is moved to the reward side, leaving exactly twice the contrarian reward. With a surrogate ring set by a majority of three ring spins, a single flip of a uniform ring has zero effect on the surrogate. At any mixed configuration the seven-site dependence, rate bound one and range length 17 give the stated absolute estimate without assumptions about correlations with the exterior.

The independent calculation used three corners and the potential $W+3$. If $a,b$ count the center spins of the two types opposite to the surrogate sign, the number of agreeing edges incident to the center is $ab+(2-a)(2-b)+2(4-a-b)$. Half this count adds to $V/B$ to give $W+3$. Bounding each exterior contribution in both directions over all 65,536 states yielded
$$
 -152720000 \le 2B(T+\mathcal L W-h)\le189120000.
$$
Both extrema on uniform rings are zero. These checks for one choice of corners agree with the analytic estimate for all choices. Overlapping blocks can be summed in the upper bound because the counted contrarians are disjoint.

For small positive $p$ both baseline terms in (7), divided by $p^2$, differ from $288/209$ by $O(p)$ uniformly in $L$. Consequently $(M+R)/p^2$ is bounded by 4240 times the normalized absolute discrepancy plus $O(p)$. In the other direction the discrepancy is bounded by $135(M+R)/p^2+O(p)$. This proves the equivalence in the prescribed order of limits. Neither direction supplies decay of $M$ or $R$.

## Attempt to invalidate the isolated-row example

For $L\ge6$ both fixed stripes have thickness at least two, so every site outside row zero keeps at least three agreeing neighbors. The vertical sum in row zero vanishes. An intermediate proposed strengthening to $7/9$ dropped the term $C_{1,2}$ and failed a direct statewise check. The revised calculation restores it. With the variables of Section 5, stationarity gives $4u=w-v+x-k$, hence $17x=w-3v-k$. The corrected lower bound is $11/17$.

I tested this without solving for a stationary law. Let $X,Z,U,V,W,K'$ denote the pointwise sums of a product and its reflection for the six correlations $x,z,u,v,w,k$ in that order. A direct generator identity is
$$
 272r_0+2\mathcal L(40X+7Z+10U)
 =136+10W-10K'+4V\ge88.
$$
The independent program recomputes the left side by actually flipping the spins of each row of lengths 6 through 11. All 4,032 configurations passed. Only the seven sites at offsets $-3$ through 3 enter this identity. The length-six check includes the identification of the outermost offsets. Taking expectations and using the global balance gives $2\pi r_0\ge11/17$. Starting instead from all plus leaves all aligners fixed for this single-defect field. The example therefore identifies a limitation of a uniform isolation argument, while leaving the all-plus question unresolved.

## Author response

The file reviewed as proof.md is distributed as solution.md. The revised example includes the missing adjacent correlation. The bound 11/17 in Section 5 applies only to the indicated choice of a different start. The catalogue spells out the same tie transition as the proposal, with a fresh fair coin.
