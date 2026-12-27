The results for all n >= 5 and the five-site specialization are in solution.md. The hashes below identify the pre-assembly files. The mathematical argument is unchanged. A scope paragraph cites #10640, and the specialization has an appendix heading. The verifier five.py is published as check.py.

# Review of the five-site and general counterexamples, PC-91141

I checked the following revisions against [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/10113).

| File | SHA-256 |
| --- | --- |
| all.md | 5316B094C57F3E8FC6DEBC02722994E99E743B1FB36D7A07C95A7E97CE410765 |
| five.md | BEC6C63B047C7253089EDEC9A70847E557190E57A40330F7BA2320BF7486D9D7 |
| five.py | 1E77972146B29B6ED41A1BC8895F7C89D5822B1F34F4EA134124E2E3F90EB415 |

Both proofs give counterexamples with exactly the required number of positive atoms in each image. I found no necessary correction. The general proof treats every fixed $n\ge5$. The problem only requires a disproof at one fixed $n$. No conclusion for $n=4$ follows here.

## A second derivation of the cancellation

Using the notation of all.md, the numerator in $1-q/u$ factors as
$$
2b(b-y)(2-y)-(b-1)(b-1+y)(1+y)=(b+1)(1-y)(3b-1-y).
$$
Thus
$$
B_1(y)(1-q/u)=\frac{(b+1)(b+y)(3b-1-y)}{2(b-y)(2-y)} .
$$
This increases strictly with $y\in(0,1)$, since each of $(b+y)/(b-y)$ and $(3b-1-y)/(2-y)$ does so. It decreases strictly with $u$. At $u_0$ it exceeds
$$
\frac{(b+1)(3b-1)}4\ge\frac{(a+2)(3a+2)}4
= u_0+1+\frac{a(a-2)}4\ge r(u_0).
$$
Since $r$ increases strictly to infinity while the other side remains finite, there is precisely one root. Substitution gives
$$
\begin{aligned}
2(U-u)(3u+2b-b^2)c_2(y)
={}&a(a-1)(u+1)u(3u+2b-b^2)\\
&-(U-u)(2b^2+(b-1)u)(2b^2-b+3bu).
\end{aligned}
$$
Both prefactors of $c_2$ are positive in the open interval. At $(a,b)=(2,3)$ the right side equals $24(u^3+2u^2-53u-90)$. Multiplying the resulting $c_2$ by $(1-y)(2-y)$ gives exactly the expression in five.md. This derivation also handles the boundary value $a=2$ without rounding or needing any lower bound on $y$ beyond positivity.

## Remaining possible degeneracies

* The denominator in the interpolation weight is $x_j$ times a product of $(j-\ell)(j+\ell-m-t)$. Restoring the missing second factor at $\ell=j$ absorbs $2x_j$. Nonintegrality excludes all coincidences of squares and zeros. Reciprocal denominators have the stated successive ratio. Their odd moments up through order $2m+1$ are zero through $2m-1$ and a nonzero common scale at $2m+1$, by interpolation.
* In the signed list only index 1 is negative, since $2<x<3$. Its total is positive by $A_2=ur$ and $r\ge u+1$. In the product, for $3\le j\le b+1$ the coefficient $A_2B_{j-2}$ strictly dominates $uB_{j-1}$, including $j=b+1$. For $j\ge b+2$ even $A_{j-b}B_b$ alone is positive and no negative summands survive. At $j=1,2$ the two cancellations are at different indices, with the other coefficients strictly positive. Reversal of the positive list agrees with the opposite parameter after normalization. Centering is preserved under convolution of these real signed measures of mass one.
* The two shifted grids are disjoint under both choices of orientation. Their separations modulo one are those of $x,y$ from the integers. This gives a strictly positive lower bound times $h$ for **every** coupling. The shifts lie between zero and $n$, so scaling by $h\le1/n$ respects the closed disk condition.
* The reflected factor preserves the modulus everywhere. The real triple difference is exactly $-2$ times the product of the imaginary triple factors. Each factor has a nonzero leading term at the admissible equal legs with first coordinates $1/2,1/2$. Odd parity and fixed finite support give the uniform remainders claimed over the full baseline region. Hence the order is precisely $2n+2$.

I reran `python -B five.py` and obtained identical pair weights, centered oriented orders $7,5$ and first different equal-leg even triple moment 12. Independently, I evaluated the displayed cubic at both endpoints with integer arithmetic for $a=2,\ldots,1001$ and $b=a+1,a+2$, obtaining strict opposite signs in all 2000 pairs. For $2\le a\le12$ and both $b$, I reconstructed weights directly from reciprocal interpolation denominators at $u=(U+u_0)/2$ with rational arithmetic. I checked all indicated odd moments, all sign conditions independent of the root, and the displayed formula for $c_2(y)$ for the 22 pairs. These finite checks supplement the general argument.
