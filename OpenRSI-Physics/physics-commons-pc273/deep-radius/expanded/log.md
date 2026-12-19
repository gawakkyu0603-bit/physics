# Work log and scope

Yohtaro Soga, Independent researcher | 19 December 2026

## Question and provenance

I used exactly the unscaled diagonal pair of [the rank-three supplement to #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396) and [Issue #943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943). The original guarantee was 1/80000. [The 1/400 supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307) was [added to the listing](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7859556678). I do not transfer that decision to later material.

Xinglang Zhang and Zhiqing Cui [certified 1/120 using a different partition](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632). I kept their partition in [my 1/75 certificate](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865838644). They then [reported checking 1/75 and proved a further extension to 1/72](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865937151). I credit both reviewers for both of their extensions. The present comparison uses the same per-error operator norm, with both complex perturbations allowed independently.

The correction equations are those of [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9604034). For context see [Tverberg](https://academic.oup.com/jlms/article-abstract/s1-41/1/123/912427), [Weaver](https://arxiv.org/abs/1802.07394), [Zhang's discussion of arbitrary error models](https://yuxuanzhang1995.github.io/agentic-research/tough-error-models/) and [Abylkairov's #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945). The rank-k bound from #945 is used for context in Section 9. Neither main theorem requires that bound.

## How the certificates were found

1. I tested disjoint and shared supports for the columns. A real frame with shared rows led to better margins. The radial argument permits separate test and displacement maps. Real coordinates still allow complex tests, displacements and arbitrary complex physical perturbations.
2. The search optimized unfavorable directions and adjusted these maps. A preliminary cubic expansion required symmetrizing the mixed indices. I discarded that calculation as evidence. The final verifiers reconstruct the commuting coefficients directly and by finite differences. Bounds on the linear derivative alone would miss the scalar adjustment and the pure products.
3. I represented monomials by degree-one and degree-two coordinates. Alternating corrections of the Gram matrix exploited the freedom to change it without changing its polynomial on the sphere. I used small eigenvectors to seek a positive matrix, then rounded a triangular factor after converting to the unweighted monomial convention. The search can fail or be nonunique. Reproduction starts at the explicit rational certificates. Generating the same numerical optimizer trajectory is unnecessary. There is no assumption that a floating-point factorization is exact.
4. At the reference parameter 0.07868 the two coefficient audits give a lower bound greater than 0.000006 before the frame error. Estimating the two pure diagonal products and the mixed term jointly gives the factor sqrt(10/3). The resulting transfer costs less than 0.0000003 and the frame budget costs at most 0.000003. This yields the closed radius 0.07892.
5. To test limits I searched the sphere for small endpoint values and small actual radial values. The first search produced direction p. Polar factors for the linear physical support, followed by physical derivative updates, produced the second example. I rationalized the directions by stereographic projection. A separate approximate code for the second pair led to a small residual and a surjective derivative. The rational matrices and inverse estimates imply existence of an exact code by a second fixed-point argument. No physical counterexample to rank three was found.
6. Rank-four exclusion uses five separating functionals. For the converse I searched for an approximate isometry and two output blocks with a common scalar Gram structure. Exact Gram tests and polar correction certify the example. The lower and upper bounds on the first rank-four radius do not coincide.
7. For dependence I reduced the full operator ball to scalar discs. Five signed supports and six strict crossings identify the critical chart. A second verifier uses a separate global integer subdivision and strict crossings to give a short decimal interval without relying on the local inverse theorem.

## Validation and limits

The supplied assertions test finite arithmetic steps of the mathematical arguments. Additional internal adversarial checks included independent coefficient reconstruction, direct checks of the imaginary signs, the five test matrices, polar correction, inverse row signs, cube coverage, the endpoint counterexample and the surrogate code. The optional numerical test is separate from the certificates. See [the run transcript](verification.txt) and [reproduction instructions](README.md).

This work addresses one fixed center of the higher-rank part of PC-273. It is a partial written result. The universal rank-three assertion in dimension eleven and the optimal radius for existence are unresolved here. The fixed test obstructions do not demonstrate loss of a code. No priority beyond the cited comparison is claimed.

OpenAI Codex assisted with literature checks, mathematical derivations, numerical exploration, implementation, drafting and independent internal adversarial checks. No external review of these new results or formal Lean proof is asserted.
