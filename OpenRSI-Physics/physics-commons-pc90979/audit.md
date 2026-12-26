# Independent technical review of the PC-90979 partial result

26 December 2026 UTC · AI-assisted mathematical review and independent finite tests. The reviewed copy of `solution.md` has SHA-256 `ebbe2f5401306e23c4ee74e4a5f5b1ee7e938db5360d3e739c2b4c0edec38605`. I also read `check.py` and `log.md` and reran the checks.

**Recommendation.** Suitable for submission as a **partial result**. I found no blocking defect in Theorem A, the bounded-deletion corollary or Theorem B. A gives a new regime relative to the proposal, with arbitrarily many independent magnetic cycles per component. B improves the sufficient width and exponent under the specified phase law. The unrestricted all-width question remains open in this argument. This review gives neither a formal verification nor an organizer decision.

## What the claims cover

The local catalogue entry numbered 90979, the [live problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-090979/) and [issue 8774](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774) agree on the reciprocal conjugate edges, the two-dimensional independent square disorder, the deterministic drive and the degree cap of eight. The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/8774#issuecomment-8097865125) accepts the **problem**. The page lists expert review. In the [submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-solution.yml), identify the open subcases, select “partial result”, credit the proposal and distinguish the author's numerical checks from an official checker.

Keep the degree cap explicit even for cactus graphs. Fix $W,h,d$ independently of graph size, and choose deletion sets from the graph alone. For each fixed $z$ the principal determinants have nonzero top monomials. Almost-sure invertibility need not hold simultaneously for all $z$. The norm bound $\|H\|\le 8+W/\sqrt2$ disposes of $|z|>9+W$.

A ring on $\ell$ original vertices with one fresh triangle vertex per edge has $3\ell$ edges, $2\ell$ vertices and a single block of rank $\ell+1$. Removing one original vertex works. In contrast, deleting $d$ sites from a two-row ladder with $n$ columns leaves a run of at least $(n-d)/(d+1)$ intact columns. A run of length $m\ge2$ contains a biconnected ladder of rank $m-1$. This degree-three family escapes every fixed pair $h,d$. It illustrates the unresolved gap at weak disorder.

## Proof audit

1. **One block.** [Zhang and Cui, fixed text](https://github.com/DelicateNorman/flux-singular/blob/cc4150ca1c835bd38377df63eda2d7716cd5dbe5/proof.md), §§3–7, supply the principal-minor average, opposite-minor inequality, phase concentration and count conversion. Arbitrary deterministic diagonal shifts preserve the fresh scalar integral and transpose symmetry. The determinant polynomial has nonnegative coefficients, individual degrees at most two and positive definite Hermitian part in the defining matrix on the right half-plane. [Gurvits, Theorem 2.4, p. 8](https://arxiv.org/pdf/0711.3496v2#page=8) gives at least $2^{1-r}$ times capacity for the square-free coefficient. Taking a square root before averaging avoids any divergent second moment. With at most four root differences in one resampling, Hölder gives the stated bound at $1/8$. Conditional centering removes the first Taylor term, leaving $12(8s)^2/(1-8|s|)\le1536s^2$. The same argument applies to the bordered determinants after conditioning on branches. A path monomial survives before gauge fixing. A zero effective hopping at a specially chosen realization, as in the proposal's triangle example, has probability zero.

2. **Planar propagation.** Convolution with any translated square has the same multiplier magnitude. Near preservation of the $L^2$ norm forces Fourier mass into an arbitrarily small disk, hence spatial $L^2$ mass out of any fixed disk. Inversion sends $|x|\ge1$ into $|y|\le L$ uniformly for $0<|\lambda|\le L$. This precludes near equality at both convolutions, including along $\lambda\to0$. The upper cutoff matters. Under unitary dilation $D_R f(x)=R^{-1}f(x/R)$, $U_{R^2}D_R=D_R U_1$ and a centered square of fixed width becomes an approximate identity of width $W/R$. Thus no contraction bounded away from one holds over all $\lambda$ by this argument.

   The weighted pushforward contributes one square root of the area Jacobian. The weighted law can have infinite total mass, but each propagated density is locally integrable by its $L^2$ bound. Tonelli applies. The last Cauchy–Schwarz splits the endpoint power into $3/2$ against this density and $1/2$ against the ordinary law. The former weight is integrable inside the unit disk and square integrable outside. The last independent site controls the latter. The pairs $j=2,4,\ldots\le n-2$ leave the final convolution unused, including the empty-pair cases.

3. **Chains and dependence.** Average the articulation variables first with all block data fixed. The estimate is uniform in the induced shifts, even when those shifts depend on the same blocks as the hoppings. After this step the endpoints separate. Only independence **across** blocks is needed for the internal exponential moments and the good-edge count. Cauchy–Schwarz handles dependence within each block. The normalized logarithmic rate in (9) has derivative $\log(\rho)/8<0$ at zero. The moment used for products at the ends satisfies $2s\le1/16$. The final two-by-two determinant costs one further factor of two in the exponent. The resulting count exponent is $s/4$, potentially very small.

4. **Branching.** The incidence tree with all sites retained as nodes includes bridges. Pruning unmarked leaves and protecting neighbors of branching blocks leaves exactly the three term types described in §5. All site randomness at a port is excluded from every term. Allocating both rows and columns and grouping permutations gives products of minors with a fixed sorting sign per assignment, even if supports overlap. The assignment count is exponential in the number of retained sites. Conditioning on the resulting sum leaves all retained diagonals fresh for the denominator. The disconnected case factors when component row and column counts agree and vanishes otherwise. Deleting extra marked sites cannot increase the cycle rank of any surviving block. This validates reuse of (1) on the exterior with no exponent loss.

5. **Strong disorder.** Averaging the pivot over $V_i$ before incident phases is essential. Only after that bound is applied can one cancel the cross terms using the deleted matrix. Concavity at $p/2$ has the required direction both for incident-phase averaging and for the trace bound. The path count starts with eight choices and subsequently has at most seven. A fixed-phase assertion at the improved threshold would require a separate argument. Even one site at $z=0$ excludes the endpoint $p=2$ for the inverse moment.

## Independent controls

* Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1 reproduced all 1,158 checks. The complete text agreed with the saved output after newline normalization.
* I enumerated all 772 connected labeled simple graphs on one through five vertices and all 23,170 nonempty marked sets. I grouped edges by the equivalence relation generated by common simple cycles, constructed the incidence tree, pruned unmarked leaves and removed the retained nodes. Every resulting region had the asserted port and path structure. The retention and incidence bounds held. In 1,726 cases the construction retained extra sites.
* For a seven-site sum with supports $(0123),(04),(1),(15),(26),(1),(3),(3),(0)$, I used independent Gaussian-integer entries with each coordinate sampled uniformly from $-2,\ldots,2$ in row-major order, real part first per support, NumPy default generator seed 90779. Grouping the 7,937 balanced assignments reproduced all 3,431 nonempty square minors. I rounded numerical determinants to Gaussian integers after checking residuals below $10^{-6}$.
* For a complete nine-site graph I tested all $4^8$ assignments of fourth roots of unity to the incident edges at one vertex. With a fixed eight-site cavity at $W=16.25,z=0$ the two mean-square expressions agreed to $3\times10^{-16}$. The Jensen and subadditivity comparison gave $1.58259<2.20045$. This finite law tests second-moment cancellation. The proof for Haar phases uses the same covariance identity.

**Exact rounding check.** Set $p=31/20$. The substitution $x=\tan t$ gives an integral of $(1+x^2)^{-31/40}$ over $[0,1]$. Expand in $(1-x^2)/2$ and integrate termwise. Then

$$
d_p=\frac{160}{9}2^{-49/40}S,\qquad S=\sum_{j\ge0}a_j,\qquad
a_0=1,\qquad \frac{a_{j+1}}{a_j}=\frac{40j+31}{40(2j+3)}<\frac12 .
$$

With $S_{80}=\sum_{j=0}^{80}a_j$ the remainder is less than $a_{80}$. Exact rational comparison at both endpoints using $W_*^{62}=2^{-49}(1120S/9)^{40}$ gives

$$
16.24370038405629<W_*<16.24370038405630.
$$

Use the exact strict condition $W>W_*$ or the safe sufficient example $W\ge16.244$. The rounded-down decimal $16.24370$ works as an approximation only. No optimality or transition is established.

## Prior work and limits of the search

The proposal's §§9–10 already give a power for bounded rank per component, a linear bound for real-gauge hopping, and a fixed-phase linear bound for $W>14\sqrt{\pi}$. Its §§12–13 give a rare-event lower bound compatible with a small positive power. The added work is uniform transmission control along arbitrary strings of blocks, assembly at branching sites, the deletion extension, and the phase-averaged row estimate. [Bucaj, Corollary 4.8](https://files.ele-math.com/articles/oam-12-67.pdf#page=24) gives the real Jacobi precedent for paired contraction. The draft supplies its own complex argument.

[Karan and Ghosh, §II and §III](https://arxiv.org/html/2612.28707v1) study the corresponding class A law on selected hyperbolic lattices via level statistics and participation ratios. [Gebert and Müller, Theorems 1.9 and 2.1](https://arxiv.org/pdf/1208.1947#page=4) record positivity hypotheses absent at general drives. The obstacle to using [Elgart and Schmidt, §4.2](https://arxiv.org/pdf/1306.3459#page=17) directly is substantive. For the proposal's §11 Hermitian background the smaller absolute eigenvalue is at most $1/(2L)$ on the entire unit disk as $L$ grows. This tests the unrestricted local quantifier only. [Elgart, Shamis and Sodin, Theorem 1.1](https://ems.press/content/serial-article-files/31961?nt=1#page=5) give strong-disorder fractional moments for block systems with a different range of exponents.

Repository searches across titles, bodies and comments for “90979”, “PC-090979”, “random magnetic flux” with “singular”, and “Kunz” with “Souillard” found only the proposal or no match. Web and arXiv queries covered non-Hermitian Anderson disorder, magnetic flux, singular-value Wegner estimates, cactus graphs and complex Kunz–Souillard transfer. I inspected the relevant passages of the sources linked above. The searches identified no competing proof of these specific extensions. This is a limited comparison, with no claim of absolute priority.

## Revision record

The final version gives the exact threshold expression together with the conservative sufficient condition W >= 16.244. The analytic arguments are unchanged.
