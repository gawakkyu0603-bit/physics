# Independent review of the reduced grid calculation

I checked the following versions against the time convention and persistence event in [PC-91627](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), and compared the scope with [#16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066).

|File|SHA-256|
|---|---|
|[grid-extension.md](grid-extension.md)|0C582E430C59DC4A6A7FDB64872B83768C4B30B9DD98A9479DE9F419A221F293|
|[proof.md](proof.md)|58524802790242781F050C126DC0BCA2FCCCCDC3B2F69DC4A25B5207DC384CE3|

**Verdict.** I found no gap in the stated relative approximation or bit upper bound. The result uses the all-observations conditioning estimate of the grid proof. It provides a different construction at a slower target precision than the exponentially precise quadrature in #16066. This comparison establishes neither an optimal computation cost nor positivity of the asymptotic exponential rate.

## Review of the bounds

**Gap filling.** The grid proof's two-change estimate applies after any finite list of successful observations, including observations added earlier in the procedure. The gap endpoints are retained. For $s^2\le1/10$, $1-5s^2\ge e^{-10s^2}$ follows from concavity of the difference and its endpoint values. For $s\ge1/\sqrt{10}$, positive association for the finite sampled chain suffices since $p e^{-rs}$ is already a lower bound for success on the entire gap. The comparison with $\exp[-10\min(s^2,s)]$ holds at the left endpoint and the difference of negative logarithms increases thereafter.

**Thinning with a forced final point.** Write $F(g)=X(g)-\lambda g$. The identities for a geometric variable of parameter $u$ on the positive integers give the stated upper and lower estimates. In particular $t\le1-u/2$, $e^{10\delta}\le1+u/2$ imply an upper coefficient at most $10\cdot(5/4)\cdot2\cdot8=200$, within 320. Also $\lambda/u\le640/4096$, giving the lower coefficient 320. For truncation at $n$ the last gap has mass $(1-u)^{n-1}$, including an exact hit. Up to $\lambda/(10\delta^2)$ the exponent is nonpositive. Beyond that point it is nondecreasing, including the possible flat linear branch when $u=64\delta$. This proves $E\exp F(\min(G,n))\le1$ in both cases. The recurrence on the remaining length therefore starts at one and stays at most one. A missed set of size $j$ evades thinning with probability $(1-u)^j$. For the chosen $u$ the uncapped exponent is $(10+128)T\sqrt{j/m}$, and the cap implies $\sqrt j\le128T/\sqrt m$. This accounts for both terms in (2).

**Polynomial and count truncation.** For $j$ in the dyadic band starting at $a$, $200>138\sqrt2$ pays the growing part of the exponent. The remaining degree pays $10+\log(32b)+2\log a$, so the error sum over a band is at most $\epsilon P_0/(2a)$ and the geometric sum is at most $\epsilon P_0$. The Newton coefficients refer to successes among the $m-1$ interiors. Both endpoints are added separately. Degrees above $m-1$ are immaterial, and smaller degrees need no data for supersets since each update uses only subsets. This is exact after the polynomial approximation.

**Rounding and relative error.** The Taylor approximation is an admissible retention probability. Coupling across the $4^h m$ trials gives discrepancy probability at most $4^h m\,2^{-2m}$. The observable is bounded by one in modulus before Newton expansion, so the factor two is sufficient even with signed coefficients. The estimates $4^h\le4m^4$, $8m^5\le2^m$, $16m\le2^{m/2}$, $T\le m/128$ and $p>1/2$ give the claimed error relative to $P_0$. In particular $B_b/A_m$ lies between $1-1/(4b)$ and $1+1/(4b)$. Combining with the grid proof by dividing by the opposite endpoints gives (1) in the correct direction.

**Bit accounting.** Rational $T$ permits an exact test for $\zeta^h\ge m$ in the quadratic field. A common denominator for the Taylor input can include $(2m)!$ times the $2m$th power of the argument's denominator. Its powers in the initial products have total exponent at most $m$. Squaring common denominators at $2h$ stages multiplies their bit lengths by $4^h$, polynomial in $m$. The numerator growth from subset sums adds only $O(m)$ bits per stage before subsequent doublings. Homogenizing each Chebyshev recurrence gives one integer denominator per normalized factor, and the same common denominator works for finite differences. The number of final summands adds at most $O((D+2)\log m)$ bits. At $b=\lceil\log_2(2T)\rceil$ the term $\sqrt m(1+\log b)$ is $O(T\log(2T))$, giving the stated cost.

## Additional finite diagnostics

I used the renewal formula with $C_0=1$, $w_g=(1-u)^{g-1}\exp F(g)$ and
$$
 C_n=w_n+u\sum_{g=1}^{n-1} w_g C_{n-g}.
$$
At $(m,T)=(128,1),(256,1),(512,2),(1152,3)$ I tested the distinct endpoints and midpoint of $[64T/m,1/2]$ in 55-digit decimal arithmetic. All ten runs had $C_n\le1$ throughout, with largest positive-index value about $0.991424$. At $T=b=1$ I evaluated the filter by the integer recurrence $L_0=1,L_1=X,L_{d+1}=2XL_d-Y^2L_{d-1}$ for $L_d=Y^d C_d(X/Y)$, taking $X=m+a-2j,Y=m-a$. After multiplication of numerators, the Newton reconstruction agreed exactly at all 128 points. A decimal evaluation of the summed absolute filter error against the envelope in (2) gave approximately $1.745\cdot10^{-19}$. The decimal checks are illustrative. The continuous bounds follow from the analytic estimates.
