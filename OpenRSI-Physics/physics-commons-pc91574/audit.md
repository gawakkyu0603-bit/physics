# Independent review of PC-91574

**Verdict.** I found no gap in the sharp limit or its computability argument. The independent characterization and terminating certification searches meet [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731). No practical runtime claim follows. I reviewed proof.md and certification.md on December 31, 2026.

## Main equality

* Keeping the ballistic atom at $y=0$ fixed addresses the discontinuity at the corner $t=1,y=0$. A possible mass at $y=1$ can be approximated from below. The correction by a fixed Vandermonde inverse has zero mass and vanishing total variation. Adding its negative and positive parts on the indicated sides restores equality without requiring a signed channel. A common denominator then enforces exact equality of all $n$ physical sums, including conductance.
* For fixed first phase the infimum in the second phase is over the **open** interval. No continuity at the ballistic corner is needed in the finite-subcover argument. Direct differentiation gives the second derivative of the squared kernel as $-2y/(1-(1-y)t)^3$. The square root preserves concavity. The separating functional in the fixed-phase problem must have a positive last coefficient since matching pairs exist. The constant shift of the polynomial has the correct sign.
* The polynomial degree becomes $2n-2$ on $[-n,n]$, giving type 2. At the origin $1/\sqrt{1+z_n}\ge1/\sqrt{1+u/n^2}-D_n-n^{-3}$, yielding $\limsup n^2z_n\le u+2L$. At $s=1$ the nonzero lower bound rules out a vanishing second scaled phase. Conversely the tail construction with argument $s/2$ and parameter $u/4$ increases the allowed upper parameter by $4(\epsilon/4)$ while reducing the type to 1. The bounded range admits a uniform dilation. The uniform exponential error survives the downward shift and rescaling. This checks the factor $1/2$ and the interchange with the unrestricted phase supremum.
* For the explicit tail estimate, $a^2\ge u\ge108/\delta$ gives $\delta a^6/(36u)\ge 3a^2$. The apparent singularities of the entire integrand at both imaginary poles cancel. For the global estimate the partial fractions extend at $s^2=3$. The polynomial test below confirms the claimed coefficient signs. The earlier $0.38$ lower bound comes from the [proposers' Section 6](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md). Substituting their constants gives approximately $1.06094354-0.67900795>0.38$.

* In the additional Section 5, $2W-1=T_m(z_*)$ follows from the alternating signs and evaluation of the interpolating polynomial. The large-$n$ weights of the fixed odd and even nodes have the displayed factors 8 and 2, respectively. Discarding positive response terms on the first side and positive response losses on the second side has the required inequality directions. I reran check.py and independently evaluated the bounds with the stated rational endpoints for $\pi$. The difference was approximately $1.14700825727-0.75647094076=0.39053731651$, above $781/2000$. The integer root rounding in check.py is conservative on both sides.

## Termination and equality cases

The coefficient bounds in the lower search dominate $e^{2j}/j^j$. Every fixed test eventually has a geometric tail tending to zero. Thus a subsequence of feasible stages would produce an entire sandwich by compactness. Rational tests in both $z$ and the disk variable $\lambda$ recover the modulus bound. A strict violation at a real parameter persists immediately to its right by monotonicity of $V$.

The upper search has two distinct margin requirements. At infinity the sinc-square weight damps a bounded trigonometric sum by $O(s^{-2})$, sufficient for a gap of order $1/|s|$. Near zero the approximate functions agree in value and first derivative, giving errors controlled by $s^2$ times a second derivative error. I checked both divided-difference formulas and the series for $K_R$ and $G$. The composition with $L\sin(s/L)$ preserves the real-axis bound on the approximating polynomial and yields frequencies in the allowed range. Rounding the coefficients with a constant-term adjustment preserves the interpolation at zero. Normal family compactness supplies derivative convergence on each compact interval. Dilation supplies strict slack even for the interval starting at zero. Neither search has to terminate at equality $c=C$. Strict rational brackets suffice.

## Independent arithmetic check

I evaluated the polynomial in the global estimate on an integer grid and recovered its coefficients by rational Lagrange interpolation in each variable. The total degree is at most 12, so 14 nodes in each variable suffice. There were 50 positive coefficients, with minimum 2 and maximum 1936, and none negative. The following code reproduces this check with the Python standard library.

```python
from fractions import Fraction as F
from math import factorial

def polynomial(p,q):
    A,B=p*(p+2),q*(q+2)
    N=(p+1)*(p+q+2)*(A+B)+p*q*A*(p+q+3)
    D=(q+1)*(p+1)*(p+q+2)*(A+B)
    return (4+3*A)*D**2-(4+3*A+4*B)*N**2

def interpolate(values):
    n=len(values)
    result=[F(0)]*n
    for j in range(n):
        coeff=[1]
        for k in range(n):
            if k!=j:
                coeff=[a-b*k for a,b in zip([0]+coeff,coeff+[0])]
        w=F((-1)**(n-1-j),factorial(j)*factorial(n-1-j))
        result=[a+b*w*values[j] for a,b in zip(result,coeff)]
    return result

rows=[interpolate([polynomial(i,j) for j in range(14)]) for i in range(14)]
coeff=[a for row in zip(*rows) for a in interpolate(row) if a]
print(len(coeff),min(coeff),max(coeff))
```
