# Independent review of the source-radius estimate for PC-91004

**Assessment.** I found no blocking defect in the asymptotic upper bound $C_*<0.432$. The problem asks for the sharp constant, so the claim is a partial result. This is an AI-assisted mathematical and computational review. There is no proof-assistant verification or claim of exhaustive literature coverage.

## Scope and prior argument

I compared the statement with [proposal 8983](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983) and verified the bytes of the proposers' [fixed TeX source](https://github.com/DelicateNorman/maximal-lens-disks/blob/96e0546ff0f12e88aed922b3e943d77d20804354/proof.tex). Their positive-image count and limiting coincidence-set estimate give $1/\sqrt2$. The divergence test, use of the degree of $r'$ and weighted estimate in Sections 4–6 go beyond that upper argument. I did not rerun the proposers' lower construction. The improved bound makes no use of it.

The signed count $1-n$ and total $5n-5$ give $2n-2$ positive images for each source in the disk. Properness and regularity justify changing variables with that multiplicity. The preimage has area at most $4\pi R^2+4\pi/R^2$ by splitting at radius $2R$, so $R$ tends to zero. All the double poles of $r'$ persist for positive masses at distinct sites. Infinity maps to zero, affecting only a null target set in the area formula of degree $2n$.

On the positive region, the Hessian of the time delay has spectrum $1\pm g$. The disk projection has nonnegative derivative as a quadratic form. Taking the trace of their product gives the desired sign even when their eigenvectors differ. The square of the modulus of a holomorphic function has gradient norm twice the product of the modulus and the modulus of its derivative. This gives the factor two in the Cauchy–Schwarz estimate. The compactly supported field vanishes near the poles. Both interfaces have matching field values, hence the weak divergence has no interface measure.

The coincidence-set argument allows mass to escape to infinity. The potential meets the local integrability and measure-Laplacian hypotheses of [Ambrosio, Ponce and Rodiac, Theorem 1.1, (1.3)](https://arxiv.org/pdf/1810.03924). On a fixed disk the mass of the preimage outside the coincidence set is controlled first away from zero residual by convergence in measure, then on arbitrarily small nonzero residuals by continuity of area from above. The tail estimate is uniform for large $n$. Approximating the coincidence set from within by a compact subset is essential. The cutoff cost tends to zero for each fixed cutoff before the area tolerance is sent to zero.

## Checks of the stronger bound

I rederived the weighted pointwise inequality, in particular the following possible sign and scaling errors.

* The mixed derivative term is bounded below by $-2gW|r''||V|$. Its combination with $R^2m|r''|^2$ loses at most $xW^2|V|^2/(R^2m)$. At $s=0$ the remaining term is $x(7+13x+5x^2)/25\ge0$.
* Inside, division by $t=s^2$ gives the three terms of (7). Outside, the negative radial eigenvalue must be paired with the **upper** bound $1+g$. After division by $v^2$ the two directional terms combine to $(1-g)(1-\alpha)/s-2\alpha g$, exactly as in (8). There is no derivative of the discontinuous source weight.
* The bounds for $D_1$ use nonnegative factors. In $D_{2,j}$ the negative term uses the upper endpoint for $g$ and the larger value of $h$. Every quadratic tangent holds on the entire half-line. The maximum of the seven lower bounds therefore remains valid. The square root rounds down and the majorant rounds up. The cell widths in the target of $r'$ are $(2i+1)/N^2$ in the squared radial coordinate.
* The mean source weight is $977/200$. Multiplicities $2n-2$ and $2n$ give the same limiting prefactor after multiplication by $\pi R^2$. The two changes of variables are separate. No joint independence or uniformity in the lens positions is assumed.

## Reproduction and independent check

Running the supplied checker with assertions enabled reproduced the saved output after newline normalization. Its exact bound on $C_*^2$ is $225179981368524800/1207469613523776721$. The square root is about $0.431843895$.

I also certified the advertised threshold with a separate rational calculation using 3,072 intervals in $g$, rounding the majorant upward in multiples of $10^{-10}$. On a cell $p\le g\le q$, set $y=p^2$ and $z=q^2$. For (7) use $A=y(7+13y+5y^2)/25$, $B=k(1-z)$ and lower bound the expression by $e(1-z)+A/t+Bt$. For $A\ge B$ use $t=1$ for the minimum. For $A=0$ the infimum of the last two terms is zero. Otherwise bisect the zero of $Bt^2-A$ on $[0,1]$ 24 times. With final endpoints $a,b$ the two terms together are bounded below by $A/b+Ba$.

For (8) use $D=(1-q)(29/30)h(z)$ and minimize
$$
 (29+s)^2/900+D/s-qh(y)/15 .
$$
Its derivative has the sign of $s^2(29+s)-450D$. If negative at one, bisect its zero on $[1,8]$ 24 times, using the lower endpoint for the quadratic and the upper for the reciprocal. Otherwise the minimum is at one. The upper numerator $zW(y)^2$ divided by the smaller of the two positive lower bounds gives a cell majorant. This method avoids the tangent selection of Section 5.

The resulting integral of the rounded majorant is $208043570250257299/94371840000000000$. This gives the independent bound $C_*^2\le47185920000000000/252962868149742701<(54/125)^2$. This verifies the threshold with some slack. The asymptotic gap to the reported lower construction remains open.


## Author response

The introduction now separates the analytic estimate from the stronger computer-assisted result. The exact value remains open.
