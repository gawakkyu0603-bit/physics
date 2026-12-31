# Independent review of the phase profile and its extrema

I reviewed [the extension](proof.md), SHA-256 237D017D7858127E5BE95467EAC56CB11E24751470970CE48B22D42FC70B6408, with emphasis on §§4–5. I found no gap requiring a correction in the profile or its extrema.

The [original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798) concerns the limit of the normalized optimum. [Issue 15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974) already settles nonconvergence. Its [fixed proof G](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md) gives the upper limit, a strict gap at the half-period and a positive lower bound. The extension determines the whole limiting profile, including the exact lower limit and the location of the minimum. I used G's compactness and finite inverse results as inputs.

## Analytic checks

1. The normalization by $G_*$ takes the outer constraint to a squared norm with probability weight $\Pi_o/m$. The inner constraint is the stated uniform bound. The damped quotient deals with the two zeros on the outer circle. Multiplication by $-\rho z$ is invertible in the annulus and multiplies the outer squared norm and the objective by the same factor $\rho^2$. It multiplies the inner bound by $\rho\sigma$. Thus the phase shift and the winding shift act on the entire feasible set. The polynomial recovery uses a separate large-$N$ limit for each fixed finite polynomial, as required by G.
2. The pole of $-2z\partial_z g$ has residue $z_0$. In log radius and angle the two boundary values are real with opposite signs. The inner orientation in the residue formula changes the second sign. The reflection diameter in §4 strictly separates the negative real pole from its reflection. Both circular arcs have the required inward derivative ordering by the Hopf lemma. On the positive ray, angular minimality and harmonicity give concavity in log radius. Real analyticity and unequal endpoint values exclude a flat interval. The zero count from the two boundary curves is one, including multiplicity, so no further zero or multiple positive-ray zero is possible.
3. On a circle closer to the inner boundary than the optional zero, the logarithmic mean slope from the negative Green function is $\log r(t)/L$. Thus (8) cancels the inner conjugate period. A loop around the zero contributes one winding. The resulting single-valued function has the required positive value at $z_0$ by symmetry of the Green kernel and $2-m=k$. For an arbitrary competitor, the possible extra pole of the quotient is removed by the simple zero of $Z+t$. With $a=m+t$ in $(0,1)$, (10) implies $(\sqrt Y-1)(\sqrt Y+1-a)\le0$. This certifies global optimality without assumptions on the competitor's zeros.
4. The two open branches are disjoint modulo the period by uniqueness and by their different zero counts. A repeated phase within one branch would make two positive outer modulus squares proportional, forcing identical parameters by nonconstancy of $\Pi_o$. If the increasing branch had width exactly one period, its complement on the phase circle would be a singleton, which cannot accommodate the injective second branch. The second branch runs from $x_-$ to $x_+-\Lambda$, hence decreases. Its endpoints match the first branch by continuity, including the integrable logarithm at $t_-$.
5. Differentiation gives $u'_t=(1-tJ_t)/2$, $l'_t=J_t/2$ and $d g(r(t))=t\,d\log r(t)$. For either parametrization, let $T$ be its continuous inverse on its phase interval. The phase derivative claim follows by taking a primitive of $-T(x)/(k(k-T(x)))$ and composing with the parametrization. The composite has precisely the derivative of (11), so they differ only by a constant. This avoids dividing by a possibly zero phase derivative. At a join both values of $T$ agree and the one-sided phase derivatives match. The sign changes only at $t=0$ on each branch. This verifies the unique maximum and minimum modulo the period and the strict monotonicity between them.

## Numerical cross-check by a different representation

I reran [check.py](check.py) with isolated Python. Its enclosures matched [check_output.txt](check_output.txt). As an independent diagnostic I used the slit differential
$$
 \frac{\pi}{2\mathbf K(a^2)}
 \frac{dz}{\sqrt{z(z-a)(1-az)}},\qquad
 \mathbf K(u)=\int_0^{\pi/2}(1-u\sin^2 v)^{-1/2}\,dv ,
$$
where $a,b$ are the positive slit endpoint and the absolute pole coordinate from [the certificate](certificate.md). The square root is positive at negative real arguments. The differential is imaginary along each boundary and the two lips of the slit give total absolute period $2\pi$ by $z=a\sin^2 v$. Its primitive has a single-valued real part. Setting that part to zero at $-1$ gives the annular depth. Indeed exponentiating the negative primitive gives a map with the two constant boundary moduli and winding of absolute value one, hence degree one by the argument principle. Thus for $s=0,b$ I evaluated
$$
 x(s)=\frac{\pi}{2\mathbf K(a^2)}
 \int_{\sqrt s}^{1}\frac{2\,dv}{\sqrt{(v^2+a)(1+av^2)}} .
$$
Numerical quadrature gave $L=x(0)=4.01891875401057$ and $x(b)=2.432563888944866$. Summing the strip logarithms directly at the first nine pairs of odd multiples of $\pi$ and solving for the vanishing derivative gave depth fraction $0.5174909875252236$, ratio $0.8152200573392675$ and phase multiplier $0.0255648235266335$.

I also sampled both branches at depth fractions $j/200$, $1\le j<200$, with 4096 angular nodes and the strip Poisson kernels periodized over indices $-10$ through $10$. The orientations were opposite throughout. Centered differences in depth fraction with step $10^{-5}$ gave the predicted phase derivative of $\log V$ to within $2\cdot10^{-9}$. These floating-point checks are diagnostics. The continuous conclusions use the argument above.
