# Independent technical audit of the PC-91565 draft

Reviewed 2026-12-31, 16:11–16:13 JST. The audit was performed by a separate AI agent. It is a mathematical cross-check within the same project and model family, with no external peer-review status.

- The reviewed manuscript SHA-256 was `a7866c06803108ae8c8570691304d48bb8d0f5e076b292613213866be53065fc`.
- The reviewed checker SHA-256 was `cd1a4666f9f5332dd6bed777effe2e37419e83ed4a32820714da0e541d6b706d`.
- I checked the locally supplied text of [proposal #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720) and its [pinned analytic note](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md), especially §§1–5, against the argument. This review concerns the proof and its arithmetic. I did not audit the chronology of scientific priority.

**Finding.** I found no gap that invalidates the lower bound $(d^3 F)'\ge(11/12)Q_1 Q_2$ for all strict separations and positive charges. The proof settles the mathematical exclusion in the stated conservative model if accepted. The key near-contact estimate is a quadratic-form inequality and requires no inverse at contact.

## Checks against potential failures

1. **Normalization and differentiation.** With fixed monopoles and $p=\sqrt d\,q_+$ the two positive-degree sources are $Q_2f(r),Q_1f(s)$ respectively. The axis convention makes the translation coefficients positive. For $\rho=(a+b)/d<1$ the contact row and column sums have product one. The positive-degree bound $\|L\|\le\rho^3$ follows by entrywise majorization. Factoring out $\rho^n$ on positive degree $n$ also gives exponential tails locally. Differentiation gives $H\dot p=(L-I)Dp/2$, hence the claimed $\dot p$, and $\ddot W=-\langle Dp,(2H^{-1}-I)Dp\rangle/2$. The mechanical derivative is $W-\ddot W$ at fixed charges.
2. **Schur complement and remainder.** For $M=(I-L)(I+L)^{-1}$, the upper block of $M^{-1}$ is $(I+B)(I-B)^{-1}$ by the even powers. Its inverse gives the minimum over the entire free second block. This is a relaxation of the actual second block and yields the required lower bound. The factor $1/2$ uses $0\le B<I$. Completion of the square leaves $Y+K^*X=-Q_1 f(s)$. With the reverse orientation also proved, the smaller of the two squared remainders is bounded by $Q_1Q_2\,rs/\sqrt{2+rs}\le Q_1Q_2/6$. This gives $11/12$ after the factor two. There is no need for separate comparability of charges or radii.
3. **Contact and signs.** For $n,m\ge1$ the coefficient of the return matrix is $-(D_nD_m-2)<0$, including diagonal terms. Taking absolute values before increasing the return kernel is essential. The draft does this. Restoring the intermediate monopole increases every entry. The outside monopole stays zero in the input. The inverse used in the Schur step belongs only to the strict separation. Approximation by truncation is valid in the graph norm of $D$ because the return kernel is bounded. These arguments still apply for arbitrarily small positive ratio of radii.
4. **Laguerre step.** The bivariate generating function from the contact row formula is $[1-zw+t(1-z)(1-w)]^{-1}$. Integration of the Laguerre generating functions gives exactly that denominator with weight $\exp(-(1+t)u)$. Consequently $P\ge0$ in form sense, so $2\|X\|^2$ suffices. The difference-series integral for the $e^{-u}/u$ norm is $-\log(1-zw)$ after subtracting the two degree-zero terms. Orthogonality gives the harmonic numbers. The scalar upper bound for $t\ge3$ is strictly below $1/2$, since replacing $\pi^2$ by $10$ at $t=3$ would give equality. Both angular orientations are covered as $1/\beta$ varies up to infinity.
5. **Small-$t$ row bound.** The full row sum with $h_m=1/(m+1)$ before removing $m=0$ is $2D_n-(D_n+2)I_n$. Removing the zero term contributes $+(2n-1)xy^n$ to $R_n$. The correction at degree one is exactly $cy^2[7\mathbf1_{n=1}-(6n+1)P_{n1}]$. In the tail estimate, $(2n+3)/[(n+1)(n+2)]\ge1/n$ for $n\ge2$, $(2n+3)/[(n+1)x]\le12$, and $c(6n+1)(1+n)\le2n^2$ in the asserted range. The sole division by $xy$ is safe for $0<t\le3$. The overlap at $n=44$ is harmless.

## Independent finite check

Ran `python -I ../check_spheres.py` and `python -I audit_spheres.py` on Python 3.14.11. Both found all 1,254 coefficients positive with minimum $1177/30720$ at $(1,6)$. Comparing the full lists yielded equality on all 44 rows.

The independent script expands $(1-u)^n$ directly. Its integral contribution for each $k\ge1$ before division by $y$ is
$$
 \sum_{j=0}^n (-1)^j\binom nj \frac{x^{j+1}y^k}{j+k+1}.
$$
It substitutes $y=3z/(4+4z)$ and multiplies by $(4+4z)^N$. The coefficient of $z^j$ is $4^N\binom Nj b_j$, which avoids using the draft's power-to-Bernstein conversion. The tail at $n=44$ equals $10518338006223151578401961/19342813113834066795298816<1$ and the ratio bound equals $273375/340736<1$.

**Minor suggestions.** The reviewed Python checker uses an assertion on `__debug__` which disappears together with the other assertions when optimization is enabled. Replace it with an explicit runtime guard or explicit arithmetic failure checks. The unused timer import can be removed. The ordinary interpreter run above had assertions enabled. Neither point changes the rational result.
