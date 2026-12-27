The manuscript proof.md is distributed as solution.md with its reviewed hash.

# Independent review of the local-force results

Reviewed on 2026-12-27 UTC against [PC-91121, Issue 9367](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367), including the [quotient revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8109222786) and the [Gevrey revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111682735). The reviewed proof.md has SHA-256 503B4658C01C0997334CDFA82F4E7F624A7C29EAB6ACC645C289C5F0BB3F1011.

**Assessment.** I found no necessary correction to the three partial results. The kinetic conclusion depends on the additional alternating-difference hypothesis. Bounded feature dimension and the stated regularity do not by themselves give this hypothesis. The third theorem controls the energetic cost of moving atoms in a bounded ball and leaves the global trapping question open.

## Stability and sampling

Let $\mu$ be normalized volume on the labeled product torus. The translated product of squared bumps has an invariant average $h$ with Fisher integral $O(N)$ by convexity. All bounded-radius counts on its support are bounded by the fixed grid spacing and bump radius, so its energy and squared force norm are $O(N)$. For $f^2=h Z e^{\beta V}$ the Dirichlet integral under the target law is bounded by
$$
 \tfrac12\int |\nabla h|^2/h\,d\mu
 +\tfrac12\beta^2\int h|\nabla V|^2\,d\mu.
$$
The entropy equals $\int h\log h\,d\mu+\log Z+\beta\int h V\,d\mu$. Translation averaging is essential here to apply the quotient LSI. Its diffusive factor gives $\log Z=O(N^{5/3})$ from above. A fixed cloud with strictly negative quadratic pair sum would instead give $\log Z\ge cN^2-O(N\log N)$ by replication, even with arbitrary bounded site terms. This uses the target rule being fixed across sizes. Periodic copies recover the ordered periodic pair sum including the diagonal because the cell is larger than twice the cutoff. Dropping the diagonal costs only $O(N)$.

For the sampling lemma one can draw a labeled lift first. Although a fixed tiling depends on that lift, realizing an isolated list is a statement about relative coordinates and is unchanged by common translation. The high-probability conclusion therefore descends to the quotient. The count of occupied cubes is used only to infer that some color has enough good batches. For a given color, the labels assigned to each batch and the complete exterior positions determine which batches are good. Conditioning on those data keeps the interior Gibbs density factored. An exterior site sees at most one batch, and a site in a batch cannot draw on another batch even through a chain of allowed messages. Conditioning additionally on the occupied cube count would be problematic and is explicitly avoided.

After choosing the mesh exponent, the conditional placement cost has negative logarithm bounded by $C m(\log m+P\log\log N)$ plus $C m^2$, the latter replaced by $Cm$ in the absence of a target pair term. In each stated range a sufficiently small constant in $m$ makes the total at most $(\log N)/4$. The resulting failure probability from independent batches beats the grid union bound. Importantly this event concerns only positions. It works simultaneously for all subsequent choices of the surrogate, with no independence assumption on the fitted rule.

## Gevrey propagation and occupancy

For a derivative of order $l$ of a composed map, the inner positive orders $l_i$ satisfy $\sum l_i=l$. Consequently $\prod (C(m+1)l_i)^{C l_i}\le (C(m+1)l)^{Cl}$. The additional factors from the outer Gevrey estimate, partitions, products and sums are absorbed by increasing the exponent constant a fixed number of times. The globally bounded update derivatives on the unbounded message argument are important. Euclidean offsets are valid for the local lists at large $N$, and the total gradient of an invariant energy is horizontal. The Taylor estimate then uses $k\asymp(\log N)^4$. The factor $m h k^2/d$ tends to zero for the chosen exponent difference, including the larger zero-pair range. A coordinate-line Markov bound suffices in this growing dimension.

The energy comparison of coincident and two-group lists uses forces along a path of length $O(m^2)$, which the stronger Taylor bound absorbs. A sum of bounded site terms can compensate at most $O(m)$ against a pair multiplicity of order $m^2$. This proves the bound on the explicit pair discrepancy.

For the largest-occupancy estimate the upper bound on the insertion energy is needed for the denominator even for unusual exterior positions. With $k$ labels removed, each old site has probability at most $Ck/N$ of having an insertion within its fixed dependency radius under uniform reinsertion. Markov's inequality gives the denominator estimate uniformly in the exterior. On the numerator event the maximum occupancy itself bounds the number of affected old sites by $O(k)$. This yields the factorial tail after summing over labels and cubes. Along a stationary path on $[0,N^a]$ the largest individual displacement over any mesh interval of length $N^{-b_1}$ is bounded by
$$
 N^{-b_1/2}\left(\int_0^{N^a}|v(t)|^2\,dt\right)^{1/2}.
$$
The expected square is $O(N^{a+1-b_1})$. A polynomial mesh union bound for enlarged balls therefore suffices. A uniformly translated lift stays uniform along the common translation coordinate by equivariance.

## Dynamics and conditioning on the training draw

For the modified quadratic norm the cross terms can be checked directly using $B^*=-\Pi T$. One obtains $AS=-\gamma A$ and $\langle Af,-Tg\rangle=\langle BAg,g\rangle$. For $z=(1+D)^{-1}w$ the remaining term tests $g$ against the centered form $-(vv^t-\beta^{-1}I):\nabla^2z$. Its squared Gaussian norm is $2\beta^{-2}\|\nabla^2z\|^2_{\rm HS}$. Integrating twice gives the weighted Hessian identity in Section 6. If $h_N=\lambda_N/(1+\lambda_N)$, the mixed error is at most $\delta h_N\|u\|^2/2+\delta P_N^2\|g\|^2/(2h_N)$. Choosing $\delta\le\min(1/2,\gamma/(2+P_N^2/h_N))$ at equality gives an inverse-polynomial rate. The controlled Hessian assumption supplies polynomial growth globally.

Conditional on its endpoint velocity, the integrated stationary free velocity has positive conditional variance in every quotient direction. In one coordinate this follows from strict Cauchy–Schwarz for the constant integrand and the terminal point under the Ornstein–Uhlenbeck covariance, or by their distinct stochastic-integral kernels. Projection of the wrapped product Gaussian bounds its quotient density by the product bound. If the free terminal density relative to $\nu$ is $p$ and the path likelihood is $Z_1$, the restored terminal density has squared norm at most $\|p\|_\infty\mathbb E_{\rm free} Z_1^2$ by conditioning. This gives the required exponential of a polynomial even from a point start.

Möbius inversion under the extra order assumption gives an all-atom squared drift bound $N[(m+1)(2N)^m e^{-(\log N)^3}]^2$ until exit. The relative entropy cost factor $\beta/(4\gamma)$ is correct for the velocity noise. The fixed occupancy threshold multiplier can be chosen after the polynomial duration is determined. The target trajectory conditional on the sample is generally nonstationary. Its unconditional initial position, obtained from the empirical distribution of the independent target draws, has exactly the target law. Markov's inequality therefore gives small conditional exit probability in probability over the draws. The stopped path comparison then transfers this conclusion to the actual surrogate by uniqueness up to the first exit. This is sufficient for the requested high-probability relaxation conclusion under the additional hypothesis.
