The submitted solution.md and check.py are bath/proof.md and bath/check.py in this review. The second calculation is in independent.py. Audit hashes refer to inputs before relative links were adjusted.

# Independent review of the two-bundle limit in PC-91142

**Verdict.** I find the proof sufficient for every fixed $c>0$ in the posted problem. Its new estimate is $\theta_m=O(\log\log m/\log m)$ for the strict, unsaturated, two-way trigger probability in §21 of the proposal. I found no outstanding mathematical correction. This review uses the one-bundle estimates of Zhang and Cui and checks the passages where the proof needs them.

## Scope and sources

The [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/10119) and its [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/10119#issuecomment-8118121241) specify the normalization, coupling and test. I compared the [pinned proposal](https://github.com/DelicateNorman/fracture-twins/blob/946125712fa194b039d9edd9e20a8135bc14cf21/proof.md) to the local copy after normalizing line endings and stripping exterior whitespace. The texts agree. The [proposed proof](solution.md) uses the tilted rank estimates, reduction to independent blocks and spectral test from that source. The proof of the vanishing trigger probability uses the common intersection and weighted count developed here.

| Reviewed file | SHA-256 |
|---|---|
| prior.md | 9A9E225D5915600CB1994E3AEC07855DCB6C65D989A8286CF8C13A5C4EE789E5 |
| bath/proof.md | D55D1FC591B9FDD8E80F88C93375DDF872A9579383272CD2D32CB953F242C78B |
| bath/check.py | 62B0C08752C11AF8557E95269F89D11DC2961563124E1C46E179E9FE70AFC462 |
| bath/log.md | 37F708542C66F30807562A1CDCD820E5051A8964080699FF8349B2D463BCFC94 |
| independent/check.py | 707DC0184BB1CCA9EF4AE22EA501D28CF7103DB9FE1757635139363C82E07FFA |

On 2026-12-27 at 10:50 UTC I repeated GitHub repository searches with “PC-91142”, “fiber bundles”, “10119” and “fracture-twins”. The only indexed match across those searches was the question. I also checked literature on local load sharing, threshold perturbations and noise sensitivity. [Kloster, Hansen and Hemmer](https://arxiv.org/abs/cond-mat/9703170) discuss burst statistics, [Wu and Leath](https://arxiv.org/abs/cond-mat/9811044) give recursion methods for one sample with several boundary conditions, and [Bartha and Pete](https://arxiv.org/abs/1509.08454) study noise in bootstrap percolation. I found no earlier solution to this joint law in the sources searched. Indexing delays and other sources limit this comparison.

## 1. One-sample inputs

I checked the following points in §§5–13 of the proposal, including uniformity under the tilt. Write $g=m-3$ and $M=g+1$. For an interval of $n\le M$ the largest tested rank is at most $n+1<m$, so $s_n(a)=m^n p_n(a)$ is independent of $m$ in that range. The adjacent survivor mass is $1-(2+a+i+j)/m$ for $i+j\le g$, zero above. No cutoff occurs in the series calculation up to degree $M$ because any separating survivor uses one degree. With $D=z\partial_z$ and $S=\sum s_i(a)(z/m)^i$, the determinant in the proposal is
$$
 1-z(1-(2+a)/m)S+2zDS/m+(z/m)^2((DS)^2-SD^2S).
$$
Its coefficient comparison with $(1-z)S$ gives (7) there. The quadratic term is the negative symmetrized square $-(i-j)^2/2$ in the convolution. This verifies the sign needed for $q_n\le 2^n$ at $a=0$. Appending an eligible endpoint after the old segment has failed gives monotonicity of $q_n=s_n/n!$ for all the tilts used.

For $|a|\le1/4$, the two smallest indices in the paired convolution give (8) of the proposal. The other terms are uniformly $O(n^{-2})$ in $v_n=q_n/q_{n-1}$ by the binomial estimate there. The positive trial ratio $1+n^{-1/2}+(5/4+a)/n$ leaves an $O(n^{-2})$ residual. The leading reciprocal term gives Lipschitz factor at most $1-1/(2\sqrt n)$ for large $n$ since $v_{n-1}\ge1$. The remaining reciprocal product costs $O(n^{-1})$. Thus a uniform $O(n^{-3/2})$ error in the ratio follows by induction, and the summable log correction gives continuity of the positive prefactor in (9).

At lengths above $M$ the signed kernel needs its cutoff restored. Truncating $S$ at $g$, the two dominant terms in the determinant minus $(1-z)S$ are $p_{g+1}(a)z^{g+1}$ and $-(g/m)^2p_g(a)z^{g+2}$. Their sum at one is $(1+O(m^{-1/2}))p_g(a)/\sqrt m$. The absolute weight of the other terms is $O(p_g(a)/m)$ by the estimates for pairs with $i+j\ge g$ after removing the two extremes. Division by $S$ preserves this remainder bound since the nonconstant coefficients have sum $O(1/m)$. A run of signed cutoff errors costs $O(p_g(a)/m)$ with an additional factor $O(1/m)$ for each subsequent edge, which requires a positive gap. The unmodified list pieces have coefficients bounded by one. This gives the stated $O(l p_g(a)/m)$ cutoff error. Keeping the separate linear weights $l-g$ and $l-g-1$ of the two main terms costs at most another $O(p_g(a))$. Both errors are relative $O(m^{-1/2})$ over $2m\le l\le m^2$. This range contains $4m,L,2L$ for large $m$. Hence the interval law and its ratio under $a\log m\to t$ apply.

The tilt in §1 of the reviewed proof uses $z=e^{t/h}-1\ge0$. Before normalizing, the weight at rank $m$ dominates its tilted value. After normalizing, every cumulative mass below $m$ is at most its tilted value. These give the claimed two inequalities in the required directions and $(1+z/m)^L\to1$. The first two moments of $\exp(W/h)$ converge to $e$ and $e^2$. Therefore $W/h\to1$ in probability. Bounded exponential moments give uniform integrability of every fixed power.

## 2. Large intervals

For (3), assume $a\le b$. For $n=a+b+e\le M$, the bound is $(m/n)^e 2^a/\binom{n-e}a$. Its factor $(2a+1)$ after applying the central binomial bound is absorbed by $m$ when $e=0$ and by $n$ when $e=1$. If $n>M$ and $2a\le M-e$ with $b\le M$, then $b\ge M-e-a\ge a$. The sequence $j!m^{-j}$ decreases up to $M$. Replacing the factorial expression for $b$ by that at $M-e-a$, and using $q_b\le q_M$, gives exactly the bound at $M$. When $a>(M-e)/2$ and $b\le M$, Stirling gives
$$
 \frac{\log p_j}{m}=\frac jm\left(\log(j/m)-1\right)+o(1)
$$
uniformly at $j=a,b,M$. The first two values are eventually below $-0.8$, and the last above $-1.1$. For $b\ge M$, growth gives $p_n\ge p_b$. The first run reaching $k$ merges two shorter runs with one site, so its length lies between $k$ and $2k-1$. It fails internally, with all ranks at most $2k$. Thus the bound $Lk(4k/m)^k$ is conservative. With $k=\lceil50\log m\rceil$ all the bounds imply (3), even after allowing for the prefactor $m$.

Two disjoint internally failed intervals may touch. In this case both can be deleted internally in succession and their union supplies the parent with $e=0$. This case was raised during review and is explicit in the checked version. With a separating site, delete both intervals first. The next deletions need never respect artificial anchors. A first merger exists because the full word fails. Just before the merger the two failed runs have intact neighbors. Those neighbors stayed intact throughout each run's formation. Hence both runs have valid internal deletion histories, as does their parent after adding the separating site.

For a fixed interval $I$ let $F_I$ denote internal failure. On $F_I$, the full event equals the event $G_I$ of success on deleting the exterior with $I$ already removed. Postponing all exterior deletions is legal because the endpoint anchors only make interior deletion harder. Thus
$$
 \Pr(F_A F_B F_I\mid f=1)
 =\frac{\Pr(F_A F_B F_I)\Pr(G_I)}{\Pr(f=1)}
 \le \frac{p_a p_b}{p_n}\Pr(F_I\mid f=1).
$$
Here $A,B$ are the fixed children. Only independence of the unconditioned exterior and disjoint rank sets was used. The random discovery order of a merger creates no sampling bias in the union bound over at most $2L^3$ fixed parents and splits.

## 3. Weights and reconstruction

Suppose $i<j$ are weak. A survivor $r$ strictly between them after releasing $j$ would also have survived before that release. Since $i,r$ remain intact, no change could reach the load at $i$ from either side. Strict mutual increase thus implies an internally failed run through $j$ immediately to the right of $i$, and another through $i$ on the left of $j$ in the opposite experiment. Each has length at least $d=j-i$. Their intersection lies in the open interval $(i,j)$. In a good word with $d\ge k$ this traps the common site $x$.

Now orient the unordered pair so $j$ is farther from $x$, using a fixed convention in a tie. With $i$ held and $j$ free, the terminal load $b_i$ depends only on the exterior of site $i$. It is at least $d+2$ and strictly below $m$. Hence every replacement in $1,\dots,b_i$ permits deletion of $i$ after exhaustion. The remaining deletions can then finish, since the same state can be reached in the original fully failed word. All replacement words are good by monotonicity. A specified image and specified roles $(i,j)$ determine a unique possible parent word and hence the exact weight $1/b_i$. Retaining the image with rank one at $i$ introduces no extra multiplicity.

In fact the common point reconstruction works for every distance. Each large internally failed interval of the image also failed internally before the change. Thus the old common point is still a common point. The image fails, so a first crossing of length $k$ gives a common witness of length at most $2k-1$. With the leftmost choice, $x-2k\le x'\le x$. The reviewed proof only needs $|x'-x|\le2k$ for distant pairs. When $d\ge8k$, writing $R=|j-x'|$ gives $4R/5\le d\le4R$. At most two possible positions of $i$ occur at each distance. The resulting harmonic sum is bounded uniformly, whereas the distances below $8k$ cost $O(\log(2k))$. Summing over image words and each retained weak $j$, doubling for ordered pairs and allowing $2L^5m^{-15}$ for bad words proves (4). The conditional experiment weights the words in proportion to $W(W-1)$, so the quotient of the two expectations in (5) has the correct sampling law.

## 4. Spectral conclusion and ring

For a nonempty section the deletion schedule attaining success at $(1,1)$ can be postponed at the two marked sites. The first deletion requires one of $x\le a$ or $y\le b$, after which the respective remaining conditions are $y\le B$ or $x\le A$. These conditions suffice since after both marked deletions the same exterior can be cleared. Taking mixed adjacent differences of the union of two rectangles gives up to three nonzero entries with magnitude one. For $A,B<m$ there are exactly three if and only if both increases are strict. Every nonempty saturated section succeeds at $(m,1)$ or $(1,m)$. Therefore the total saturated mass is at most $2(L/m)p\,\mathbb E[W\mid f=1]$, which is $o(ph^2)$. The repeated index contribution uses $\lambda_i^2\le4\lambda_i$. The upper bound on the second moment and convergence of the first give the required mean-square convergence.

For fixed $c>0$ eventually the displacement is below one rank width. Conditional on the old rank, the shifted threshold crosses each available adjacent boundary with probability $c/h$. Reflection at the outer boundaries only changes a diagonal holding probability. The product operator then has spectrum $\prod_i(1-c\lambda_i/h)$, with logarithm $-cX+O_c(X/h)$ uniformly for large $m$. These products are bounded by one and converge in probability to $e^{-c}$.

At a block cut, a first internally failed run reaching $m-2$ extends fewer than $2m$ sites each way, so a $4m$ window suffices. A missed run wholly within the remainder fits a $2L$ window. Any such run forces the corresponding anchored window to fail. The angular placement on the ring matters only for the cut count. By (1) the sum of the cut errors is $O(m/L)+o(1)$ for each marginal, hence it vanishes for the union. The last-survivor convention on the ring is compatible with sequential monotonicity and a run of length $M$ already forces full failure. This yields the claimed joint survival law.

## 5. Independent finite checks

From the twins142 directory run `python -B bath/check.py` and `python -B independent/check.py` with assertions enabled. I reproduced the author's counts and all ratio checks. My separate script uses the recursion
$$
 F(w)=\bigvee_i\bigl(w_i\le |w|+1,\quad F(w_{<i}),\quad F(w_{>i})\bigr)
$$
with conjunction within each term and $F(\varnothing)$ true. Site $i$ is deleted last. This allows exact section truth tables without simulating any particular choice of eligible site. I checked that every internally failed substring at the same location has the same number of successful exterior completions. I also checked the existence of a parent split in bad words, section identities, mixed-difference energies and promotion of the nearer site.

| $m$ | length | $k$ | full words | bad full words | unordered weak sections | strict | good strict images with multiplicity |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 6 | 2 | 3852 | 2564 | 3827 | 44 | 132 |
| 5 | 7 | 2 | 61970 | 33964 | 62571 | 3359 | 10404 |
| 7 | 5 | 2 | 2930 | 864 | 1600 | 1194 | 1798 |
| 6 | 6 | 3 | 21476 | 2116 | 15089 | 3287 | 13001 |

Long words with a single internal ignition site and two weak endpoints were checked at $(d,k)=(25,3),(42,5),(81,8)$. They gave 27, 44 and 83 valid images respectively. These are finite consistency checks at deliberately small cutoffs. The asymptotic claim follows from the estimates above.
