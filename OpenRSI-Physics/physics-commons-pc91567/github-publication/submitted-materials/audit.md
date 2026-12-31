# Independent audit of PC-91567

**Assessment.** The two-sided order of the mean separation time follows for every fixed pair of parameters in the question. I found no gap in the comparison, return estimate or control after the diffusive time scale. The result gives order bounds. It does not require a local limit theorem or assert convergence of the rescaled mean.

## Source and parameter checks

I compared the [catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) entry 91567 and [issue 15710](https://github.com/OpenRSI-Foundation/physics-commons/issues/15710) with [Aguech, Shibata and Shirai, pp. 2–3](https://arxiv.org/pdf/2609.39455#page=2) and [Mohamed, Open question 8.5, pp. 31–32](https://arxiv.org/pdf/2612.09061#page=31). The first paper treats diffusive separation regimes. The latter discusses an upper estimate conditional on a local limit hypothesis and asks for the missing lower estimate. The manuscript here works directly with the unrestricted pair and controls the mass of returns after an exit. The result concerns the asymmetric positive regime with $\beta=\sqrt{\alpha_1\alpha_2}\in(1/2,1)$, for simultaneous independent sampling of the other walker's history. The strip has width $4c$ and is open. The constants can deteriorate as the parameters approach equality, one, or the critical curve.

## Barrier audit

* The growing and decaying coordinates are left eigenvectors, not necessarily orthogonal. Their norms are one, so Hoeffding's bound for the two independent centered signs uses variance proxy one. The conditional products stay positive since $\beta<1$. Uniform comparison with powers follows even starting at step one, with a parameter-dependent constant. The infinite growing-coordinate normalized variance sum is finite and bounded by a multiple of $m$ because $2\beta>1$. For the stable proxy, substituting $n/(1+2\beta)+1$ in the recurrence and subtracting the proposed bound at $n+1$ gives
$$
 -2\beta/n+\beta^2/n^2+\beta^2/[n(1+2\beta)]<0.
$$
This supplies the needed leading exponent $a$ in the upper comparison at the stable boundary.
* At the destination the unsigned transfer sum is $1+\beta^2/n^2$. The first moment correction is $-\beta^2 z/n^2$ and the mixed second moment is $-(\alpha_1+\alpha_2)/n+\beta^2xy/n^2$, by averaging the four monomials in the independent signs. The forward evaluation must use the predecessor in both transition factors. With this convention the Taylor drift is $-Mz\cdot\nabla\log E_n/n$ and the leading Laplacian contribution is $-b_n/n+2b_n^2v^2/n^2$.
* Write $b_n=a+p$ with $p=\eta n^{-\delta}$. The time derivative cancels the growing-coordinate drift. Its remaining quadratic coefficient minus the spatial terms is
$$
 a+(1+\delta)p+2\beta(a+p)-2(a+p)^2
   =(\delta-2a)p-2p^2.
$$
This gives the right sign for both functions after the summable multipliers absorb the constant term.
* For uniformity, the third spatial Taylor remainder has exponent $-3/2+3\delta$. The first moment correction times the gradient has exponent at most $\beta-5/2+3\delta$. The mixed second moment error has exponents $-2+2\delta$ and $2\beta-3+6\delta$. The growing and cross terms of the Laplacian have exponents at most $-2\beta+4\delta$ and $-\beta-1/2+3\delta$. The time remainder has exponent $-2+8\delta$. All are $\le -1-2\delta$ since $100\delta\le\min(\beta-1/2,1-\beta)$. Bounded spatial enlargements preserve the estimates. The ratio $E_{n+1}/E_n$ tends uniformly to one and the products defining $h^\pm$ stay positive and bounded by choosing the starting time sufficiently late.
* Outside the comparison region, the stable tail gains an exponential of order $n^\delta$ in the exponent relative to the upper function. With the stable coordinate inside, the growing tail gains order $n^{4\delta}$ against a cost of order $n^{2\delta}$. Inside, both coordinates are $o(n)$ in the physical lattice, so every predecessor of the specified parity is reachable. The positive support of the lower difference at time $n+1$ has $|u|=O(n^\beta)$ and $|v|=O(n^{1/2+\delta/2})$ and is contained in the previous comparison region. Positivity of the weights there justifies replacing the old difference by its positive part. A finite initial comparison costs only a parameter-dependent positive factor. On the central square the remaining factor is at least $e^{-3}/2-2e^{-6}>0$.

## Returns and late times

For fixed difference the use of the lattice spacing $|r-s|>0$ after dropping parity yields the bound $Cc n^{-\beta}$. This is the only step requiring unequal positive parameters. For the lower argument the central square has order $n$ sites of correct parity. If the growing coordinate at time $m$ exceeds $bc$ in modulus, ending in the central square forces a normalized fluctuation of at least half its initial modulus. The variance proxy remains $O(m)$ regardless of $n/m$. Multiplying its Gaussian bound by the unrestricted stable-direction bound gives a summable two-dimensional Gaussian on the original lattice. In the other cases the rectangle count costs at most $C c\sqrt m$ and the saved exponent is at least $\kappa c^2/m$. All constants can be chosen independently of small $\theta$. In the dyadic sum, $n/2^{\lfloor\log_2n\rfloor}\in[1,2)$, so rounding the final block costs only a constant. This makes the returned mass negligible relative to the central mass for a sufficiently small **fixed** $\theta$.

After time $c^2$, the product matrices in the centered-noise representation are deterministic. The last half-block has time ratio at most two and therefore uniformly bounded inverse products in a fixed eigenbasis, independently of the chosen block multiplier. The conditional covariance floor is strictly positive for each allowed pair. The variance lower constant can therefore be chosen before increasing the multiplier. The fourth-moment upper constant may depend on that multiplier, which is subsequently fixed. The deterministic conditional mean causes no loss in Paley–Zygmund since the ratio of $(d^2+\kappa_0m)^2$ to $(d^2+m)^2$ is bounded below. Being outside the strip at block end implies an exit, regardless of earlier visits. The resulting geometric series costs $O(c^2)$ times the survival probability at $c^2$, giving exactly the required order for the whole tail.

## Independent finite checks

On 2026-12-31 the manuscript and checker had SHA-256 prefixes `39c5f48036f8b71e` and `1d5cd16ab0e448a0` respectively. Running `python -I -B check.py` in the manuscript folder matched the recorded output. As a separate check I enumerated complete histories for $(\alpha_1,\alpha_2)=(9/10,1/2)$ and $c=2$, summing over the actual remembered steps at each time. This recovered all three specified masses and gave $10440284914921/14745600000000$ at time seven. These checks concern conventions and finite values. The estimates above supply the asymptotic argument.

```python
from fractions import Fraction as Q
from itertools import product
from math import factorial
def total(n):
    d = 80**(n-1) * factorial(n-1)**2 * 4
    total = 0
    for path in product(tuple(product((-1,1), repeat=2)), repeat=n):
        w = 1
        for i,(a,b) in enumerate(path):
            if i:
                w *= sum(10+9*a*g for f,g in path[:i])
                w *= sum(2+b*f for f,g in path[:i])
            if abs(sum(f-g for f,g in path[:i+1]))>=4:
                break
        else:
            total += w
    return Q(total,d)
for n in range(2,8):
    print(n,total(n))
```
