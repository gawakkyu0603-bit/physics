# Independent review of spectral concentration in PC-90997

I checked the integrated seven-section manuscript including the final tail argument and the revised checker. Their SHA-256 prefixes at review were `7f29d36b1c3a0ee0` and `ecee183ffe187ecd`, respectively.

**Finding.** I found no blocking error in the partial result. The bounds narrow the possible readout times. The unique maximizer of the continuous relaxation does not settle uniqueness for the lattice problem. In fact the strict gap explains why inferring the latter from the former would fail.

## Dependencies and the adjacent product

I compared the statement in [#8964](https://github.com/OpenRSI-Foundation/physics-commons/issues/8964) with the [fixed source by Zhang and Cui](https://github.com/DelicateNorman/protected-chain-loss/blob/762e2c7df18c0e118078870764ec91f0bd941712/proof.tex). The argument takes their asymptotic reduction, exclusion of slow sequences and outer bandwidth exclusions as inputs. I checked the use of their local symbol, profile argument and cyclic vertex characterization on pp. 4–5, 8 and 10. I did not repeat their enumeration of more than 32 million anchored products.

The distinction between the grid span and the actual readout time is important. The cited result forces their normalized quotient to tend to one even if later perfect transfers are allowed. At optimal cost, losing positive profile mass or splitting it into two separated positive masses would give too little purity. An off-center limit would force the purity to be attained in a strictly smaller band, contradicting minimization since the numerator of the optimal cost is positive.

The cyclic approximation needs a vertex close to the specified optimizer. The squared-distance identity gives one because folding can only increase purity and the cyclic maxima converge by the profile argument. Half-integral frequencies for odd degree cause no problem since their differences are integers. The bound with $\cos(\pi x)>0$ controls both total variation and the limiting $L^2$ functional. The entire-function argument for the zeros uses locally uniform convergence, with pair centers separated by at least two. No complex zeros off the stated lattice can appear in a nonzero limit. For equal zero sets the quotient follows by Hadamard factorization. A nonzero real exponential tilt would give a Laurent series on an annulus, continuous up to an arc of vanishing boundary values. Reflection and uniqueness rule out that tilt.

## Continuous comparison and global localization

The support radius for the product is $x<1/2$ in cycles per grid site, so Parseval on the sampling interval loses no copies. In the weighted formula the sign of the cosine on the entire convolution support matters. The proof treats the short interval above $1/4$ separately using the weight at $1/4$. In the convexity argument I checked the trigonometric identity for the squared kernel, the compensation of the sine's second derivative and the bound on the logarithmic derivative. In the norm estimate (4) the sine cross term vanishes by evenness.

Expanding at $a f_0+b h$, the pure fourth-order term is at most $b^4 M_x$. In particular the coefficient of $m=M_x-j$ before the cubic correction is $1-b^4=a^2(1+b^2)$. The cubic estimate follows by Cauchy–Schwarz and the tangent bound for the square root at $J$. The resulting first parenthesis of (8) is at least one because $2b\sqrt{d_0/J}<a$. The two successive estimates give $b/a<.04$ and then $b/a<.005$, using $R+e<.00096$. If $b=0$, (8) gives $m=0$ directly. At a reference node, completing the square gives $m\le(4/.77)a^2 R^2<6R^2$ for positive $R$. These estimates apply to subsequential limits of coefficients and require no assumption that the supremum is attained. The cap remains geodesically convex and the second derivative bound follows even with $D+.024$ in place of the quadratic coefficient. The midpoint estimate makes a maximizing sequence Cauchy.

## Certificate checks

I reran the checker with python-flint 0.9.0 and recovered the saved output after newline normalization. I checked the factor of one half in the autocorrelation and in the two pieces of the cubic integral. The trace bounds follow from averaging the features over reflection and subtracting the reference direction. The cosine truncation gives the stated signs for the bounds on $\sqrt W$ and $1/W$. The cubic residual error allowance covers the integral and the subtracted reference term. Convexity gives an upper chord, and the positive slope of the chord makes the upper bound on the second derivative of the cost comparison valid. The 440 intervals include both exclusion endpoints. I requested a factor of two in the final cosine test for the integral against $P$, since $\int P$ may exceed one. The revised proof and checker include it.

I independently bounded the trial cost without the cotangent identities. Reflect the products by $j\mapsto-j-1$, keep $q_0$ and the first 128 full residue periods on the positive side. For $1\le k\le180$, write $j=k+182m$. The omitted half-line mass in that residue is at most
$$
 \frac{R(k)R(k+1)}{182(k+127\cdot182)} .
$$
This follows by bounding the reciprocal denominator by $1/j^2$ and integrating the decreasing sequence from $m=127$. The remaining two residues contribute no tail. Dropping omitted square terms and increasing the mass by these tail bounds gave a cost upper bound below $0.883835793$ with 192-bit Arb.

As a separate floating-point diagnostic I used 20-point Gauss–Legendre quadrature for the 441 references, using the actual cosine and splitting the cubic integral at the change of sign of its difference variable. The minimum of the reference alignment estimate was about $.75863$ and the largest residual norm about $.00013004$. These diagnostics serve as cross-checks. The rigorous interval comparisons use the polynomial certificate.

## Strictness

The Euler equation on the even subspace gives the full equation there because its right side is even. Positivity propagates by triple sums and the cosine is strictly positive at all relevant interior sums. The bounded-variation step uses the small $L^1$ error of a smooth approximation to absorb a translated copy of the unknown function. This gives sufficient regularity for the endpoint asymptotics. Equality in the triangle inequality would force a linear phase up to a constant sign. A subsequence of leading sine zeros staying away from half-integers would force opposite signs at neighboring half-integers, violating nonnegativity. Consecutive differences leave the four reciprocal spacings. The $L^1$ perturbation allowance is less than $.01$, whereas the four reference tests have signed margins over $.039$ after normalization. The compact-interval gap then follows from upper semicontinuity of the lattice optimum.

## Tail test

The comparison function in (12) touches the purity from above at a global minimizer of the cost. Broadening by the squared sinc loses at most $(P/2)d+O(h^2)$ in the unnormalized purity, while mass renormalization contributes $2Pd$ to first order. This yields the required upper bound on the truncated second moment. For the reverse comparison I checked the demodulation sign and the two cancellations at $x$ and $x+h$. The exponential coefficient is $-l+O(hl^2)$, matching the first difference of the translated kernel. The bound on the summed remainder follows from rapid decay uniformly over real translations.

Reproducing the edge term with the wider smooth filter before taking absolute values is essential. The two shifted squared sinc functions have no common zero and give a positive inverse-quadratic lower bound. Their samples restore positivity at bandwidth $h$, which is strictly inside the narrowed band. Mass normalization changes the same order of error. The two-scale argument then gives both tail inequalities for each fixed limiting law. For the earlier gamma trial the reflected gamma ratio is of order at most $|j|^{-4/3}$ before the extra sinc factor. Its finite absolute first moment rules out global optimality of that law.

This is an AI-assisted mathematical review and computational cross-check. No proof assistant or external expert adjudication was involved.


## Author response

Section 6 and the checker now allow twice the cosine remainder after integration. The argument on the complex zeros and the tail bounds in the integrated paper were also reviewed.
