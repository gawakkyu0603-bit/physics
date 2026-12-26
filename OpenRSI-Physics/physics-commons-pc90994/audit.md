# Independent review of the one-sided exclusion for capillary cascades

**Assessment.** I found no blocking error in the computer-assisted proof of the stated necessary condition. For a nonconstant real continuous stationary profile of mean one with half-turn symmetry, the argument gives

$$
1<\frac{519}{239}(1-m+2e)+\frac{53}{20}e,
\qquad m=\min F,\quad e=|\langle F e^{-2i\phi}\rangle|.
$$

It excludes every such profile with $m\ge0.891$, and every such profile with $m\ge0.54$ if $e=0$. **The existence question remains open in this analysis.** A profile with a lower minimum would still have to satisfy the full angular equation and the positive-flux condition.

## Scope and comparison with the proposed problem

I checked the statement against the [original issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933) and the [fixed research note by Zhang and Cui](https://github.com/DelicateNorman/capillary-lobe/blob/b89daa1432619808dc60649cb269888f5d6256ec/proof.md). The issue requires strict positivity and $C^1$ regularity. It allows any reflection parity. The stronger regularity and the sign of the flux are unnecessary for this exclusion.

Sections 2–4 and 6 of the note supply the geometry, angular operator and polarized coefficients. Sections 14, 15 and 18 already separate the second harmonic, use analytic bounds for Gaussian quadrature and describe a check from the weak equation. In the manuscript, index $j$ means harmonic $2j$ of the note, and $\lambda_j$ has the opposite sign from its linear multiplier at $2j$.

The half-turn part of Theorem 2 in the note covers $\|F-1\|_\infty\le0.04$, hence $m\ge0.96$. Its exclusion region is strictly contained in the one reviewed here. For example, $1+0.08\cos(2\phi)$ lies outside the old region and inside the new one. This example illustrates the comparison of hypotheses. The added steps are the modified test, cancellation of a specific cubic interaction, and the use of mass above the minimum to estimate the remaining signed cubic term. The directional branch, the bound without half-turn symmetry and the cyclic-average result in Section 19 of the note concern different claims. I did not independently validate that branch or survey all other literature.

## Checks of the analytic argument

**Measure and weak equation.** With $x=t^4$, the identities $\cos A=x+y\cos C$, $\cos B=y+x\cos C$ and $1-\cos B=x^2\sin^2 C/(1+\cos B)$ give the bracket in the formula for $W$ as $V_0/x$. Its limit is $5/6$. The product $x^{-11/4}x^2\,dx/4$ becomes $dt$ and $y^{-11/4}\sqrt y=r^{-9/2}$. This accounts for the endpoint and the normalization. Moving each test back to the base angle gives the two additional gain weights $ux^{17/4}=a$ and $vy^{17/4}=b$. The loss at separation $C$ has weight $u+v=1$.

**Function space.** Bounded $W$ on a finite interval makes the quadratic map continuous in the uniform norm. Smooth tests therefore extend to continuous tests. The zero mean of the output holds identically by the constant test. Fejér approximation of the high-frequency remainder preserves its missing modes. Uniform convergence controls the cubic products, while bounded Fourier multipliers and Cauchy–Schwarz control the quadratic and adjacent-mode sums. No absolute summability of a general continuous profile's Fourier series is required.

**Signs and multiplicities.** Expansion of the three squares gives the triple coefficient $-(1+a+b)$. After translation and sign averaging, reversing an edge interchanges the squared and unsquared factors. The three edge coefficients are $\alpha_1+\alpha_2=1$, $\alpha_0+\alpha_2=a$, and $\alpha_0+\alpha_1=b$. The order-two coefficient about the constant state is consequently $E(z)$. Since $a+b\le1$, only the weight on the edge opposite the base can be negative. For $z+d\ge0$, the factor $2$ in the estimate of this edge comes from $(z_1-z_2)^2\le2(z_1^2+z_2^2)$.

The four shifts $\pm A,\pm B$ partition the circle of length $\pi$ up to common endpoints. Their density relative to normalized measure on each piece is $\pi W(1-a-b)/(4|D'|)$, including the orientation probability. There is no extra sum of four density bounds at any interior point. The change of variables can first be made away from $t=0$ and then extended by integrability. The factor $z_0+d$ has average $d$. This gives the coefficient $0.28$ without a bound on the maximum of $F$.

**Cancellation.** Rotation makes the first coefficient in half-turn indexing real. The repeated pair $(1,1)$ contributes with a factor $1/2$, while the unequal pair $(1,-2)$ occurs twice in the ordered expansion. Thus $s=-L_{1,1}/(2L_{1,-2})$ cancels the entire term with two copies of the second harmonic. The three test positions for $(1,n,-n-1)$ and their conjugates give the stated adjacent sum. Its row estimate uses $E(z)=2\sum_{n\ge2}\lambda_n|z_n|^2$. Setting $U_1=0$ avoids counting the canceled interaction again.

If $z=0$, the identity forces $e=0$. For $z\ne0$, strictness follows from the positive term $2s\lambda_1e^2$ when $e>0$, and from $E(z)>0.239\|z\|_2^2$ with $d>0$ when $e=0$. Finally $e\le1-m$ and $1+0.28/0.239=519/239$. The resulting thresholds for $1-m$ exceed $0.10911498$ in general and $0.46050096$ at $e=0$.

## Reproduction and independent checks

I reran the supplied **check.py** with assertions enabled on Python 3.14.11, python-flint 0.9.0 and FLINT 3.6.0. The text output matched **check-output.txt**. The bounds below distinguish the interval calculations from a separate numerical comparison.

**Finite modes.** On each enclosing complex square the branch checks keep the relevant powers and inverse trigonometric functions analytic. The disk has radius $4h$ and the segment used for the phase bound lies in that disk. Each term of the three separate sequences has at most two phase factors beyond the power $n$. The common prefactor 32 covers their coefficient sums before combining with $s$. Cauchy's bound for degrees 64 and above is $M4^{-64}/(1-1/4)$. The integral and the positive quadrature weights each cost $2h$ times this bound. The reported sum of errors is below $3.484\times10^{-34}$ per integral. The code also adds the uncertainty on the constant terms before forming $s$ and testing the rows.

The finite enclosures give $L_{1,1}\simeq0.2831608063$, $L_{1,-2}\simeq-0.0338328590$, $\lambda_1>0.00431190$ and $4.18470<s<4.18471$. On rows 2 through 128 the minimum $\lambda_n$ exceeds $0.23995979$ and the maximum of $(|U_n|+|U_{n-1}|)/(2\lambda_n)$ is below $2.573165$. The limiting rows in this finite comparison are 3 and 4 respectively.

For a separate calculation I evaluated the issue's original vertex and the polarized weak equation directly. With $X=e^{2iA},Y=e^{2iB}$, the integrand for $L_{j,k}$ is the real part of

$$
\big[X^jY^{-k}+X^kY^{-j}
-x^{17/4}(Y^{-j}+Y^{-k})-y^{17/4}(X^j+X^k)\big]
\big[1-uX^{-(j+k)}-vY^{j+k}\big]\,d\mu .
$$

I used global 1024- and 2048-point Gauss–Legendre rules in $t$, evaluating the geometry at 384-bit precision before double-precision summation. At 2048 points the largest absolute difference from the supplied interval midpoints for $\lambda_n$, $L_{1,n}+L_{1,-n-1}$ and $L_{n,-n-1}$ over $1\le n\le128$ was below $4.3\times10^{-13}$. This comparison checks signs, normalization and indexing numerically. The certified finite error comes from the disk argument and ball arithmetic.

**Infinite tail and density.** The two signs for each of $j=0,1$ control $|U_n|$ against both adjacent diagonal entries. The tail starts at $n=128$, so it supplies both terms needed at row 129. The middle interval avoids both singular endpoints. The first Taylor coefficient of $f/\theta'$ uses the second derivative of $\theta$, retained by the series of degree two. Outside the middle interval direct modulus bounds avoid division by small derivatives.

The following are conservative lower bounds after subtracting both end contributions and the middle integration-by-parts cost. Here $c_*=2.65$.

| Quantity | Supplied calculation | Separate interval check |
|---|---:|---:|
| $\lambda_n-0.239$ | 0.1880 | 0.1909 |
| $c_*\lambda_n-U_n$ | 0.0465 | 0.0655 |
| $c_*\lambda_n+U_n$ | 1.6703 | 1.6918 |
| $c_*\lambda_{n+1}-U_n$ | 0.0398 | 0.0609 |
| $c_*\lambda_{n+1}+U_n$ | 1.6709 | 1.6925 |

For the separate check I used 4800 cells, the same physical cuts, 144-bit balls and the algebraic phases $(x+yc+iy\sin C)^2$, $(y+xc+ix\sin C)^2$, $(c+i\sin C)^2$. I used conjugates for reciprocal phases on the real interval and the explicit quotient derivative $(f'\theta'-f\theta'')/(\theta')^2$. The constants $d_0,q_0,s$ came from the finite calculation, widened to radii $10^{-10},10^{-10},10^{-12}$ about $1.0416027611,1.94278090525,4.1847011277817$ respectively. On the middle interval the three absolute phase derivatives exceeded $0.6875,0.1071,0.1899$ respectively.

Using $\cos B=y+xc$ in the factored derivative and $1-a-b\le(23/6)t^6$ on the first half of the domain gave upper bounds $0.123204$ and $0.136653$ for the two densities. Both factored derivatives remained strictly positive. The powers of $t$ cancel before interval division at the origin.

**Limits of verification.** Both interval calculations rely on the same arithmetic library. This is a mathematical and computational review without formal proof verification. The estimates give no profile below the thresholds, no flux sign for a hypothetical profile, and no conclusion about time evolution.

## Revision record

The finite and tail calculations were checked separately. The text now specifies that the two constant terms above 0.817 in the tail estimate refer to the two minus signs. No threshold or code changed.
