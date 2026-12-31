# Independent review of the finite-length supplements to PC-91571

**Finding.** I found no gap in the five certified closed intervals for [PC-91571](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733). The comparison covers arbitrary balanced measurable masks taking values in $[0,1]$. The result allows reflection and changes on null sets. Neither the location of the transition nor the answer for every positive length follows from these five intervals. This is a computer-assisted proof, conditional on the correctness of the arithmetic implementation. I reviewed the following SHA-256 prefixes.

| File | Prefix |
|---|---|
| finite.md | 2B5BA8119D7D |
| finite.py | E462F4D98787 |
| detached.md | 88F7EFB6FFAE |
| detached.py | 9CE3A0C47D27 |

## Spectral input and global comparison

I checked the [spectral weights](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/proof.md) against the [thermal boundary conditions and modal normalization](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/thermal.md). The factor $\sqrt2$ in the normalized derivative cancels the factor $1/\sqrt2$ from the square root of the weight. The homogeneous correction has endpoint data $1,p$ and the inverse thermal image of the cosine is $-f/(1+\ell^2 k^2)$.

Reflection preserves balance and norm and permits the odd scalar product to be nonnegative. Thus (2) gives $D<1.04$. Since $m_0-m=\mathrm{sgn}(h)\delta$ almost everywhere, both the loss identity and the vanishing correction in (3) hold for relaxed competitors. Orthogonally projecting $Y-U$ gives the stated bound on $E$. Zero loss forces equality almost everywhere because the zero set is finite.

I verified all eight endpoint comparisons in the moderate-loss proof by rational arithmetic. Convexity bounds the difference of squares between endpoints. In the small-loss proof the nearest mass distribution on the real line has first absolute moment $m_i^2/4$. The neighborhoods are disjoint, so summing before Cauchy–Schwarz is legitimate. For $D=1/500$ the remaining comparison reduces to
$$
 2-D-4(0.30)-49D>0,\qquad
 (2-D-4(0.30)-49D)^2>28^2(0.30)D .
$$
Both hold exactly and the comparison only improves as $D$ decreases. These steps give a strict comparison for every different oriented competitor, without a bound on its number of switches.

## Candidate existence and coverage

For two internal cuts the signs of both balance derivatives and the two endpoint brackets yield a single continuous graph across the rectangle. The derivative used to thicken each endpoint test for $w$ includes both the motion of $U$ and that of the evaluation point. Opposite signs imply existence. Subsequent tests allow the full box.

For three internal cuts the signs in $U$ and the balance row are $+,-,+$. The diagonal term of the cut Jacobian is the spatial derivative at fixed $U$ and multiplier, in addition to the signed Gram matrix. The interval inverse encloses a fixed nonsingular inverse of the midpoint matrix. The enclosure for the self-map uses an interval Jacobian over the entire convex box. Brouwer gives existence at each fixed length. Uniqueness of the optimal mask follows from the global comparison, so local uniqueness of this system is unnecessary.

The omitted part of $U$ costs at most the mask length times $T_0$. I checked the exponents of $N-1$ in all three integral-test bounds. In the three-cut cases the omitted frequencies exceed 324 and $1/\ell^2<178$, which keeps the same factor 3. I checked the signs of both terms in the length derivative of the primitive. The Dirichlet comparison for the derivative of $L_p$ bounds the contribution of the full thermal interval. In the three-cut code the point values of $L_p$ use direct interval evaluation.

The cells cover both halves in the first program and the whole arch in the second. The second-derivative bounds control first-order Taylor variation throughout each closed cell. The bound for the even projection is valid since dropping the odd terms only decreases the sum of absolute majorants. The projected norm uses an upper bound on the squared norm before taking its positive part, followed by the full variation bound. Ambiguous signs in the correction cost are covered by its absolute value. The endpoint tests use exact vanishing at the clamp. In the three-cut case a positive derivative at the right clamp yields negative values immediately to its left. No fine-scale oscillation or further zero between sample points is left unchecked.

## Reproduction

I reran both programs with python-flint 0.9.0 and reproduced all five bounds. A second run of the two-cut calculation at 150 bits used $(N,n)=(90,217)$ and $(220,329)$ respectively. For the three-cut calculation I retained the initial 105-bit constants and used 145 bits thereafter with $N=132$ and 247 steps per outer region. All checks passed.

As a separate floating-point diagnostic I used modes $3\le j\le20000$ and the centered coordinate $u=1/2-t$. For even modes I used $\cos(\nu u)/\cos(\nu/2)$ with homogeneous correction $\cosh(u/\ell)/\cosh(1/(2\ell))$. For odd modes I used the corresponding sine and hyperbolic sine ratios. I solved the candidate equations at both endpoints and the center of each thermal interval. All fifteen sets of cuts and thresholds were within the claimed bounds. The estimated drives at the five centers in increasing order were 27.552318, 33.647667, 41.271891, 105.950616 and 482110.989048. The interval proof supplies continuous coverage independently of these diagnostic samples.

The reviewed hashes above precede a Markdown typesetting adjustment to the sign and interior symbols. The calculation files are unchanged.
