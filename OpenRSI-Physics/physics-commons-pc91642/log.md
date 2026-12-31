# Local research record for PC-91642

Times are UTC, 31 December 2026. The proofs concern [the smooth algebraic vortex patch conjecture](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). The results here are partial.

- 15:49. Read the original question, the accepted [submission #16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181) and its [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md). Its transitivity criteria, separating extremes and example are prior results. Its control case has an invariant pairing of the sheets.
- 15:49–15:52. Examined the pair involution, projected sheet sums and poles of continued Cauchy integrals. A quotient of two functions on a finite cover gives the slope of the normalized plane curve. If the Cauchy germs acquire nonzero additive monodromy, the same quotient comes from one change of germs. This removes the need for any symmetry of the sheets. Checked [Pakovich, Roytvarf and Yomdin, §4](https://arxiv.org/pdf/math/0312353) on continuation of Cauchy-type integrals, and [Riemann surface notes, §§13–15](https://www.mat.univie.ac.at/~armin/lect/Riemann_surfaces.pdf) on compact curves. The proof uses a local jump argument. It does not assume that all the original Cauchy germs are algebraic.
- 15:52–15:55. Wrote proof.md with the slope bounds, three infinity configurations and examples. Changed a preliminary singular example to the degree-eight equation to retain the opposite-pair symmetry. The smooth plane case uses only polar degree and the behavior at infinity. The general normalization test counts affine differential orders and may lose strength at cusps.
- 15:55–15:59. For the equality case with two nonisotropic ends, the quotient of a continued coefficient by the derivative of the other coordinate with respect to log parameter, meaning $t\,dw/dt$, is constant. Used the two rational intermediate fields and a one-sided inverse to obtain Theorem C in equality.md. The finite Laurent result described by [Hmidi](https://arxiv.org/abs/2609.07895) assumes an exterior conformal parametrization. The parametrizations used here need not have that property.
- 15:59–16:02. Ran the exact finite diagnostics in check.py and added the separate imprimitive equality family in example.md. The latter has no common derivative zero, an explicit quadratic intermediate map for the first projection and incompatible involutions for the two projections.

## Verification

Run **python -I -B check.py** with the Python standard library. Compare with check-output.txt. The script checks initial forms and exact polynomial greatest common divisors, smooth numerical profiles for degrees 3 through 150, sample local divisor orders with rational exponents, and the shear and imprimitive examples. Profiles are numerical possibilities for the degree estimates, without a claim of geometric realizability. Finite diagnostics do not establish the general analytic assertions. Neither the slope test nor the equality case answers PC-91642 for all singular models.


## Exterior and rational-level arguments

31 December 2026 UTC. The companion residue tests have a [separate work record](residue-log.md).

- 15:51 to 15:58. Applied the exterior Cauchy transform directly on the lift of the unbounded side. Compared the largest inverse-sheet exponent with the one shifted by differentiation. For a polynomial level the ratios at each projected value coincide. The origin needs the area term in the exterior expansion.
- 16:01 to 16:04. Used continuation of the interior and exterior germs separately to propagate an equality of limits to all sheets. In the rational case the divergent inverse germs share a common singular expansion up to scale. The area residue restricts the remaining ratio of local degrees to an integer greater than one.
- 16:05 to 16:07. Compared residues before and after any interior loop. Their invariance fixes a leading coefficient. The strict equality condition on the unit circle then fixes the sheet. This removes the remaining exception for levels away from the value at infinity. The final version addresses possible fractional powers in bounded terms. The finite rational checks sample the coefficient comparisons. The analytic proof does not rely on sampling.

The independent reviews refer to the individual manuscripts by their hashes. The drafts named vortex642b/proof.md and example.md in reviews are proof.md and example.md here. Internal review is distinct from assessment by the organizers.
