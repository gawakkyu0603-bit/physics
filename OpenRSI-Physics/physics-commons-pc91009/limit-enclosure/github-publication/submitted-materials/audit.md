# Independent review of the PC-91009 supplement

27 December 2026 UTC. I found no required correction. The revised interval encloses the limiting variational value. It gives no bound on the difference between the limit and an individual $4^L D_L$.

| Input | SHA-256 |
|---|---|
| proof.md | 1383CD6DBDECDF4648DF45F5D61ECCDC68748C37373C795B8D40E2CCB79923C6 |
| check.py | 5DF3ED74A055DD5E7E446D0A3A6AC7839A27D69E7E1C642E9D2C37E922947DBD |
| Underlying PC-91009 solution.md | 02227E693DF16FA47236F52EBAC33BEE3875E445AD86B1731C306D8ED718C9D6 |

## Analytic scope

I checked the definitions against the [original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001). The auxiliary $n=3$ enforces mean density and is not an extra measured tide. The measure iteration, support, transform, variation bound and uniform high-frequency test agree with §§2–4 of [Zhang and Cui's source](https://github.com/DelicateNorman/tidal-envelope-inference/blob/ff0f82435c6cf0ea3935fcf36efb35ccdd2c3657/proof.tex), Git blob 85537ae9aa031b007f2bd914fdf61cc27555da05. The existence of the variational limit and a terminating approximation were already in [the submitted solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878). The main quantitative addition is the centered-cell comparison.

* **Cost and compactness.** The contraction constructing the physical density has norm bound equal to the mass of the trial input. Its unnormalized central value is one. Expanding the integral equation for the surface value gives one factor $1-e^{-3(s_{i+1}-s_i)}$ per ordered gap. These are exactly the determinant pivots of the exponential covariance. Repeated points produce zero in the determinant and a harmless contribution to the trace cycles. For a mass bound below one the cycle tail estimate is uniform. Convexity on a common atomic support and tight approximation justify the average measure in the upper bound. Compactification can add an atom only at the infinite end, where the direct oscillatory amplitude has limiting value zero. Continuous cutoffs give the stated lower semicontinuity after discarding this atom.
* **Upper bound.** The mass estimate and two parts of the variation bound sum with the boundary term to $9$. The test at the separated atom is $(4^LP(1/4)+4^{-L}P(4))/2$, so the average of the positive direct inputs gives the factor 4 in (5). The choice of a weakly limiting measure before choosing the polynomial avoids any interchange of a family of limsups. The truncation in (6) removes the singular part through functions small on its null support. The denominator uses the full probability measure $\omega$. The factor $1+z$ enforces the vanishing needed at the infinite end.
* **Exact correction.** In (8) each gap has weighted mass at most $e^{\gamma l}/\gamma$, and the ordered integrations give the factorial even after marking one difference and summing its positions. The signs in the Laplace equation follow from $F'=Y_n F$ and $F''=nF'-qF$. Differentiating the Wronskian gives the negative sign in §3.1, which disappears on evaluating at the lower integration limit. The two diagonal blocks in §3.2 are invertible by the finite Volterra power bound and the tail norm bound separately. For the double kernel in §3.3 the first interval has lower endpoint $s$ and fixed upper endpoint $v$. The other has upper endpoint $w-s$. Thus both distributional derivatives enter negatively. With $h=-H'$ the integrated kernel is $H(0)J_0+\int HJ_s'$. Its norm and its difference after varying either delay factor retain the same small primitive bound. This proves a small Lipschitz constant for the contraction even for a large fixed background. The corrected difference satisfies a single identity in the weighted space, so it works simultaneously at all frequencies.
* **Lower bound and computability.** The odd harmonics have summable Laurent coefficients after removing the leading oscillation. The projection onto modes strictly below $L+2$ leaves no measured polynomial in the difference because the degree after subtracting the normalization is at most $L+1$. The remaining first harmonic gives $4(5/3)4^{-2}=5/12$ after scaling, consistent with the geometric mean $5B_0(a)/6$. The order of shrinking, approximating, taking the degree limit and increasing $u_1$ preserves the contrast slack. In §6 the uniform grids use a probability coordinate, and the lower cost and upper cost estimates on the last cell go in the correct directions. The strict relaxed trials approximate each finite upper optimum by radial shrinking. The strict upper-cost trials approach the true supremum via continuous positive inputs and small tails. Interleaving the tests avoids dependence on a decision at equality.

## Cell estimates and replay

The derivative in (17) is the sum of rooted nonnegative cycles. The mass bound controls its tail by a geometric series. The tangent inequality uses $G$ with a minus sign and the integral of $g$ against the reference with a plus sign. In the old computation the lower diagonal correction concerns length one only. The rank-one update and both reverse derivatives in §7 agree with differentiation of the pivot product.

For §8, $(\pi/2)^2(1+(1-9/25)/8)<3$ gives the second derivative constant in (20). The centered linear deviation has zero mean before applying the depth map. Its second derivative error is at most $3 r_i^2/24$. In (21) use $3/8+9 e^{3/4}/24<5/4$. For (22), distinct occurrences of the same cell are independent in the product measure and the length-one loop has no deviation. The edge estimate is an upper bound on the decreasing exponential. The union bound for visits to the last cell sums to $w_n/(1-m)$ after the cycle factors. For (23), identical adjacent atoms give the nondifferentiable contribution. The probability bound applies separately to both incidences, even when the two positions coincide. The possible double counting is in the safe direction. Since $g\ge1$, discarding the last log term in a lower bound is valid.

In check.py the midpoint is represented by its distance from one in units of $1/(2N^3)$. Thus the tangent in the exact ratio calculation uses half that distance times $\pi$, as needed in (19). The last cell is used in the cost and the derivative of the original trial, then omitted from the inflated list. In the shorter pivot evaluation the last outgoing ratio only updates a value never used. The checks of both masses, the pivot signs, and the lower rounding of the scaling factor suffice. The float iteration contributes only rounded positive integers.

I reran both checkers with Python and python-flint 0.9.0. The submitted 16,384-cell calculation gave lower and upper values approximately $0.2985891295481558$ and $0.2986528140248886$. The revised checker passed all dense rational tests and gave $0.29859978600439066$ and $0.29859978699831439$ at the default 131,065 cells, including the exact comparisons with the two decimal endpoints in (1).

## Independent interval calculation

As a separate check I used a two-sided elimination with 176-bit Arb arithmetic, $N=140000$ and 139,993 cells. The integer density guess from check.py was rounded again to units of $10^{-10}$, by replacing each integer $j$ by $\lfloor(j+5)/10\rfloor$. I recomputed every cell and all verification arithmetic separately. If $u=1-y$ and $t=\sin(\pi u/2)$, then
$$
 e^{-3(s(y)-d)}=\left(\frac{5t}{\sqrt{9+16t^2}}\right)^3 .
$$
Consecutive ratios give $a_i$. Start with $h^L_1=0$ and propagate
$$
 h^L_{i+1}=\frac{a_i(h^L_i+w_i)}
                         {1-(1-a_i)(h^L_i+w_i)} .
$$
Propagate $h^R$ in reverse order from zero at the other end.

For justification take a centered Gaussian chain with variance one and neighboring correlations $\sqrt{a_i}$. It has covariance $K$. The cost is twice the logarithm of the integral of $\exp(\sum_i w_i X_i^2/2)$ against this law by the Gaussian determinant formula. Integrating one variable conditionally on its neighbor passes the quadratic coefficient $h^L_{i+1}$ above because the conditional variance is $1-a_i$. Given $X_i$, the two halves are independent. After weighting, the variance at $i$ is the derivative of the cost and equals
$$
 g_i=(1-w_i-h^L_i-h^R_i)^{-1}.
$$
Adding weight $i$ after its right-hand neighbors increases the cost by $\log((1-h^R_i)/(1-h^R_i-w_i))$. I computed this sum for the original and inflated trials and checked positivity of the denominators. For the original trial the left and right cost enclosures overlapped. Using (24) gave the strict enclosure
$$
 0.29859978609019<C<0.29859978696180 .
$$
This separate calculation confirms the claimed nine-place bracket. The proof of convergence relies on §§1–6, independently of these finite runs.
