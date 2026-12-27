# Independent mathematical audit of PC-91072

This internal review by a separate OpenAI Codex agent covers the fixed-covariance problem in [proposal #9480](https://github.com/OpenRSI-Foundation/physics-commons/issues/9480). I checked the statement, discussion, [prior manuscript](https://github.com/DelicateNorman/cone-persistence/blob/acea1c7d2d63011416a204aac5a5ff029e456682/proof.md), guide and selected prior trace. Searches in Physics Commons for both identifier formats and the weak-drift and vanishing-drift phrases yielded no other solution to this question. A literature search returned the [Hoang and Raschel conjecture and quarter-plane result](https://arxiv.org/abs/2612.30979) and the [centered theory of Denisov and Wachtel](https://arxiv.org/abs/2112.10244). I checked the latter's Theorem 2 for the limiting harmonic function and the moment hypotheses. This screening cannot establish absolute priority.

## Scope and Brownian comparison

The leading coefficient, the bridge, the moving weight and the strict-moment result belong to the cited earlier work. The question here is the endpoint under uniform integrability, including arbitrary approach to the wall. A bound uniform only on compact subsets of the drift directions would fail to address it.

I checked the factors after whitening and the exact exponent in the moving-weight ratio. A fixed covariance allows the centered comparison event to use the exact cone homogeneity. For large scaled drift near a wall, a bridge ending distance D inside the cone can be compared to a bridge in a tangent ball of fixed radius. Uniformity follows by dilation away from the apex. A short displacement along the fixed interior vector puts the other endpoint a fixed distance inside that ball, uniformly over supporting normals. The inward derivative of the ball kernel then gives a factor proportional to D. Replacing the scaled drift by a multiple of D alone would generally lose this linear estimate.

The forward cylinder used for interior heat estimates moves along the drift and stays inside by cone order. The terminal fourth moment uses the weight at a comparable later time. With bounded scaled drift, the two distance regimes in the short displacement estimate cost at most the power q of the offset.

## Tail and stopping checks

The stopped truncated sum includes the exit step. Its indicator at step i is predictable because the event that the walk has survived through i minus one suffices. Taylor's inequality, Doob's inequality and absorption give the stated stopped moment bound. At p = 2 the truncated high moment saves a logarithm, exactly compensating the logarithm from the expected stopping time.

For a large step in an earlier block the pre-jump moment can use the running supremum, while the future centered increment is independent of the past after dropping its killing constraint. A direct interchange of the time sum and step integral gives a geometric series with positive growth exponent (max(2,p) minus q)/2. The possible additional logarithm occurs at p = 2. The prior rare-jump counterexample violates the resulting uniform tail requirement.

As a separate arithmetic check I used exact rational exponents p = i/8 for i from 8 to 128. For each I verified the offset-power simplification and max(2,p) minus q at least 3/4. On the coarser geometric scales n = 2^(16k) I checked the sum of 2^(8k(max(2,p) minus q)) for k less than each cutoff from 1 to 80, including the factor 1+k at p = 2. In 9,680 tests the sum never exceeded the next term. The proof for dyadic scales uses the geometric bound with a constant.

## Boundary losses

Reverse survival at a fixed terminal point is bounded above using a projection with nonpositive reversed drift. The preliminary power 7/8 uses a one-dimensional functional central limit theorem with unit variance and uniform Lindeberg tails. The weighted estimate also works at starting height zero by continuity of the Brownian minimum distribution. One can sum over the first and last blocks independently, since the middle block pays a uniform maximal-atom bound for the unique required displacement. The Fourier argument only uses affine independence and survives periodicity. The cell count applies to a translated ball even arbitrarily far from the vertex because the entire convex cone boundary is a graph of bounded slope in an interior direction.

I checked the shell interpolation. Raising the clearance factor with exponent 15/8 to the power 14/15 gives exponent 7/4. An arbitrarily high moment on the truncated event absorbs the dimension and derivative weights in the shell sum. The displacement power 3/4 then gives a combined exponent 5/2, sufficient for summability over time scales. In particular a Brownian crossing followed by a return before sampling contributes order at most n to the power −5/4 per step in the normalized units.

## End-to-end comparison

I checked the assembled manuscript against all four parts. My requested clarification about the terminal Brownian scale appears in the manuscript. The local Taylor estimate handles lattice points arbitrarily close to an absorbing face by setting the polynomial to zero below one inverse square root of the block size. In the layers above this threshold, the first and second derivative sums have positive thickness exponents 3/2 and 1/2. In the far layers the third derivative has exponent −1/2 and its sum is controlled by the nearest of those layers. On a discarded step the subtraction still uses the raw polynomial, preserving cancellation against the Gaussian. The missing path contribution is treated separately at its first discarded step.

For the large scaled drift regime I used the bound by the nearest half-space at the drift, adding the bounded first absolute moment of the centered terminal fluctuation. For bounded scaled drift I checked the shorter displacement estimate on a stopped path ending at the actual first exit, including overshoots. Neither case requires a lower angular bound.

The finite-horizon maximum is controlled first by splitting off large steps, large offsets and the boundary layer, and then by absorbing a uniformly small tail of the dyadic errors. The comparison holds for any terminal time within a block. This justifies uniform convergence before taking the centered limit. At fixed time, finite-path atom convergence is available because the lattice after whitening is fixed. The moment hypotheses control its complement.

## Verdict

I reran check.py, including the final version with the corrected description of the geometric scales. Its output agrees with check-output.txt after newline normalization. The checks comprise 240 boundary sums, 280 geometric comparisons and 320 half-space cases. In the planar half-space with covariance one half times the identity, whitening and angular normalization give the coefficient four times the starting height, consistent with the exact recurrence. These finite checks illustrate the analytical proof.

I found no remaining mathematical blocker to a full solution under the stated assumptions. The conclusion concerns fixed covariance and uniform integrability as specified in the proposal. It does not establish the same critical-moment conclusion for varying covariances. Formal editorial judgment and independent external review remain separate.
