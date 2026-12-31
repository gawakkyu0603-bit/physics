# Independent review of the energy and sign-change extension

I checked [the extension](proof.md) against [PC-91599](https://github.com/OpenRSI-Foundation/physics-commons/issues/15800), [Zhang and Cui's pinned proof](https://github.com/DelicateNorman/wrinkle-force-relaxation/blob/f67f0819b206e51445d470ae75cdf0c5847b9f56/proof.md) (ZC), and [gitchw's pinned answer to #15973](https://github.com/gitchw/physics-commons-contributions/blob/9734317646d0e34c93fc9709a45b88095133bf95/pc91599/proof.md) (G).

**Verdict.** I found no remaining proof gap in the revised manuscript, SHA-256 `3581E3A992E9FA323A57CEE22B66B5E72A7F201F68987829E79443CDC434D4D0`. The revision resolves the arithmetic issue below. Substituting the original §3 passage in memory recovered the original file hash, confirming the scope of the revision.

## Scope

ZC proves the half-integer asymptotics, the equivalence of central cancellation with the decaying time solution, and occurrence of at least one cancellation. G excludes a second cancellation. Together they already answer the original question negatively and establish occurrence of $3/2$. The extension properly uses these results. It concerns the viscosity dependence of the infimum of initial energy for the upper force level and the attainable numbers of temporal sign changes. A temporal zero of $u(1,t)$ differs from a zero of the asymptotic coefficient as a function of $k$. The distinction is respected throughout. The issue search for the identifier on 2026-12-31 returned the proposal and G. This comparison cannot establish general literature priority.

## Numerical gap identified during review

In the initial draft `228114C6…`, the two displayed estimates at the end of §3 gave only
$$
 \mu^2<36(2E_0+4\mu^2)(67E_0-\mu^2).
$$
They did not imply the claimed bound $9792E_0^2$. For example the positive numbers $\mu=0.015$, $E_0=0.0001125$, $\int y^2=30$, $\int (y')^2=0.18$ satisfy the two estimates but violate $E_0>\mu/100$. This is a counterexample to the arithmetic deduction alone.

The revision uses $(b-1/4)/(a+1)\ge1/6$ since $12k^2-5k^3-2$ has its minimum on the band at an endpoint. The second coefficient divided by $a$ is exactly the first ratio bounded by $5/16$ in G (7). In its polynomial certificate $z=3k-2\ge-1/2$, so $43+58z>0$ and both grouped coefficients of $z^2,z^4$ are positive. Thus the multiplier $36$ is reduced to $15/8$. Keeping $67E_0-\mu^2$ positive and using $4xy\le(x+y)^2$ with $x=E_0/2+\mu^2$ and $y=67E_0-\mu^2$ gives $\mu^2<(273375/32)E_0^2$. This does establish the stated threshold.

## Checks of the other steps

- **Pressure and zero count.** Replacing $k^2$ with $k^2-1$ in the damping product is valid under $\langle UV\rangle=0$. Pointwise Young gives a negative kinetic coefficient bounded by $k^3+2\mu^2 k^2\le 8.08$ relative to $aV^2$. The draft's $8.32$ is safe. Separate upper and lower denominator bounds give (3). The integrated $yy''$ boundary term is $-\mu$ on the first interval and zero between later zeros. Integrating $2|yy'|$ over the final descent from a maximum controls the squared maximum even if the intervening path is nonmonotone. Dissipation and $B\ge\mu$ yield the stated telescoping bound. Integer counts in a nonempty bounded set have a maximum.
- **Cancellation at a finite or infinite endpoint.** Direct differentiation gives $W'=(a-1)y'V-\mu b yV-HyU+\mu b y'U$, exactly the expression used after introducing $J$. The release value $W(0)=\mu(b-1)$ contributes with a minus sign. The integral of $-y'yU^2$ gives $1/2+\int y^2UV$ at a terminal zero. For the infinite endpoint the omitted terminal term vanishes after averaging, as does the $W^2$ term, since $H\ge\mu^2>0$ and the averaged velocity norm is bounded. The terminal $W^2$ at a finite zero is nonnegative with its stated sign.
- **Two-mode construction.** For $0\le x\le1/8$ the ratio $(2-x)/(1-x)$ is between $2$ and $15/7$. Thus $\Delta\ge(4-5/64)r^2$ and $d(B)/\Delta\le5/(64\cdot3)$. The reduced energy satisfies $E(t)-d(B)\ge7\Delta/16-d(B)/8>\Delta/4$ on the stated horizon by $\exp(-1/8)\ge7/8$. In scaled time the auxiliary extended parameter set is compact and the pressure denominator stays positive. Vanishing of the integral in (6) would force both coordinates to be constant by the unit-circle constraint and continuity. Only pure modes can be constant, with excluded scaled energies. Thus the positive lower bound is uniform even when the two physical frequencies approach one.
- **Disjoint tests and smoothing.** The middle half of each window contains at least $rT/4$ unit scaled intervals since $rT=R/r\ge32$. The transformed solution $e^{\mu B^2t}Y$ permits integration by parts against its product with a squared cutoff, including at its zeros. The ramps cost $8/T$ before the square estimate, and $16(8/7)^3<32$. The potential change is $\mu^2(1-B)+d(B)$ and the kinetic coefficient drops by at least $3hr^2$. This gives (7) with the displayed order of choices. After fixing each positive viscosity all test windows lie in one finite horizon. ZC §6 permits a single positive smooth approximation preserving every strict inequality there. The argument using compactly supported test functions and density in $H_0^1$ forces an interior zero in each window, even if a window endpoint is itself a zero.
- **Local constancy and interpolation.** ZC supplies $E(t)\to0$ for each admissible release and continuous dependence at finite times. Monotonicity and (3) then give the common positive tail coefficient near that release. The ordinary growing branch eventually has $yy'>0$. A zero on that tail precludes decay and allows no second tail zero. This yields local constancy within either class and relative openness of count $>j$ along the entire path. The first boundary argument uses no monotonicity in the path variable. The case $N(\mu)=0$ requires only an ordinary release of count zero, obtained by concentration. The small-viscosity scaling in the final paragraph respects the order of limits and makes no assertion of uniform accuracy for large-time discrete spectra.

## Independent arithmetic checks

I also inspected and reran the author's `check.py` (`47858FC0…`) with `python -I -B check.py`. The text output matched `check_output.txt` (`3C9B6092…`). The three-subinterval positive-coefficient method includes both endpoints. The explicit choices in its last test reduce the window bracket divided by the squared modified lower bound to $-99/5000$.

I ran the following standard-library Python without optimization. It printed `All rational tests passed`. The first two checks are identities of polynomials of degree at most five after denominators are cleared. The 16 exact test points exceed that degree. The code checks arithmetic, with the sign and continuum arguments given above.

~~~python
from fractions import Fraction as F
for i in range(1, 17):
    k = F(i, 8)
    z = 3*k-2
    P = 5*(1+k**3)*(1+k)**2-4*(1+k+k*k)**2
    assert 243*P == 43+58*z+z*z*(481+317*z)+z**4*(68+5*z)
    assert 12*k*k-5*k**3-2 == 12*(1+k**3)*((1/k-F(1,4))/(1+k**-3)-F(1,6))
assert 8*F(832,100)+F(1,128) < 67
assert F(15,8)*F(135,2)**2 == F(273375,32) < 10000
assert F(7,16)-F(5,64*3*8) > F(1,4)
assert F(15,7)**2 < 5 and 4-F(5,64)>3
assert 16*F(8,7)**3 < 32
print('All rational tests passed')
~~~
