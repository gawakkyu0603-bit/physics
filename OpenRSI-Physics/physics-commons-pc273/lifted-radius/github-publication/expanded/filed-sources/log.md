# Scope, attribution and work log

Yohtaro Soga, Independent researcher | 19 December 2026

## Starting point

The pair comes from [the early supplement to #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396). The standalone thread is [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943). Its initial closed radius was 1/80000, followed by [1/400](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307). The further sequence was [Zhang and Cui's 1/120 in #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), [my 1/75](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865838644), [their 1/72](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865937151), [my 0.07892](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866835552) and [their 0.07944](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866963552). The last contribution introduced the diagonal absorption argument used here. These are attributions to the individual contributions. Any earlier organizer decision pertains to its own submission.

The eight comparison files in `reference/` are unmodified copies from my earlier [archived source](https://github.com/gawakkyu0603-bit/physics/tree/1cbf94dd919166d0887d281200d320338982a316/OpenRSI-Physics/physics-commons-pc273/deep-radius/expanded). The new certificate uses the same physical center, X and scalar offsets. The real-linear test and displacement maps, quadratic lift, parameters and Gram factors are new.

## How the data were found

1. First bound the potential of transferring the old scalar estimate. A joint numerical-range optimization and exact matrix tests give the comparison in [transfer_limits.md](transfer_limits.md). The three narrow intervals there keep the reference floor and the loss allowance fixed.
2. Search for an improved signed quartic lower bound. Combine the quadratic trace with the mixed physical contribution, then choose a quadratic representation of the cubic scalar adjustment. The completely symmetric part is fixed. Components with zero symmetrization were adjusted at candidate low directions.
3. Vary the displacement and test maps by linearized updates at low directions of the sphere. Optimize the scalar multipliers over sampled directions, add any worse directions, and repeat. A second cubic quantity can be lifted on the same input index. Completing a single square with these two lifts and using the trace-dependent denominator improves the first successful bound of 0.0935 to 0.09441 with unchanged maps.
4. Seek positive Gram matrices by projecting away changes in the represented polynomial on the unit sphere and correcting negative eigenspaces. Round Cholesky factors after subtracting the target floor. The rational frame and factors suffice to check the result. Both coefficient calculations include every monomial.
5. For rank four, couple several code vectors by linear restrictions on physical rows. Refine the scalar simplex along edges and seek strict separating forms in each region. Refine the first pair of multipliers while keeping the normals unchanged. The upper example uses nearby isometries with a scalar triangular output pattern.
6. Seek a negative field by varying the real direction and the two perturbed outputs. Approximate the sphere point by rational stereographic coordinates. Verify the negative sign, then find an approximate code at these same physical errors and certify a nearby exact one with a right inverse. For the conditional upper bound use invertible mixing, normalization by a positive congruence and a rank-one limiting construction.

## Independent internal scrutiny

Separate internal reviews examined the transfer thresholds, the lift and mixed terms, the rank-four exclusions, and the conditional upper bound. A final pass checked the combined paper. The two implementations use different representations of complex multiplication, quartic coefficients and error bounds. The second independently evaluates the witnesses and checks the derivative using exact central differences. Internal review prompted explicit operator norms for the residuals and right inverse, tighter scalar multipliers and an explicit separation of polynomial, field and code thresholds.

OpenAI Codex assisted with research, calculations, implementation, criticism and drafting. Python, NumPy and SciPy were used for exploration. Verification needs only Python and NumPy. The package reproduces the arithmetic proof from its finite data. The exploratory search trajectory, an optimizer and a formal proof assistant are unnecessary for this verification.

## Limitations

The rank-four example gives an unconditional upper bound for the maximum-dimension-three property. It still admits a three-dimensional code. No failing pair for three-dimensional existence is supplied. The related [general result in #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945) gives a sufficient threshold of 13 for the relevant general case with five operators and rank three. Local improvements at this center do not settle the general threshold. No priority claim beyond the linked public record is made.
