# PC-91555 · Endpoint regularity and origin of the 22 weights

Supplement to [#15917](https://github.com/OpenRSI-Foundation/physics-commons/issues/15917), using the notation of upper.md §§1–4 there and the normalization of [#15697](https://github.com/OpenRSI-Foundation/physics-commons/issues/15697).

## How to reproduce the candidate

[search.py](search.py) is the relevant 22-radius case of the exploratory linear program from 31 December 2026 (09:48 UTC). It includes the vanishing and saturation breakpoints and intersections of their affine thresholds, together with extra sample points. It maximizes the sampled dual objective under $a_0+\sum_i a_i U_{x_i}(c,v)\le c$. Multiplying the 22 nonconstant coefficients by 1000 and rounding gives the list in lower.md. The sampled intercept scaled by 1000 is approximately 1000. **The certified intercept is 996.** Only the continuum box proof in the original check.py validates that weakened inequality. In particular the exploratory value about 0.051567 is not a certified lower bound. The current replay with Python, NumPy and SciPy produced [search.txt](search.txt) with all 22 coefficients unchanged.

## Uniformity at the centre

In §4 of upper.md keep $P,\chi,l,C,x_*$ fixed before sending $\epsilon$ to zero. Write $J=J(x,\epsilon,v)$ for that section's integrand. For $x\ge x_*$, $x-\epsilon u$ and $x-E$ on the respective supports stay separated from zero. For $v$ small subtract $P(0)$ from the first integral and put $r=v^{4/7}$ and $u=rz$. The difference from the value at zero, divided by $v$, is
$$
 \frac a{C^2}\int z^{\alpha-1}\chi(rz)A(\epsilon rz)
 \sqrt{x-\epsilon rz}\,[P((x-\epsilon rz)/z^\alpha)-P(0)]\,dz .
$$
The upper endpoint can be fixed: the bracket vanishes for large $z$ where the cutoff is nonzero, and it is constant for small $z$. Choose $\epsilon$ small after fixing that endpoint. Derivatives of the bracket are supported away from $z=0$. The powers from $A,\chi$ at zero are $2,11/4$ and multiples of $7/2$ in $r$, sufficient for two derivatives even with an additional parameter derivative in $x$ or $\epsilon$. For the other integral, $(W(vd)-W(0))/v$ with $d=(x-E)/(1-E)$ has a smooth expansion in $v^2$ at zero by §2. Thus
$$
 J(x,\epsilon,v)=J(x,\epsilon,0)+v B(x,\epsilon,r).
$$
The first two $r$ derivatives of $B$, including order zero, are $O(1-x+\epsilon)$ by the identity $J(1,0,v)=0$ and the parameter derivative bounds. In particular $J_{vv}=O((1-x+\epsilon)v^{-3/7})$ for $v\le1$ by differentiating $v B$. The potentially singular factor comes from $dr/dv$, with a second term $O(v^{1/7})$. Also $J_{xv}=O(1)$ and $J_{xx}=O(1)$.

With $\delta=C\epsilon^{7/4}$, $\tau=2(x^{-2}-1)/\delta$ and $v=\tau s$, differentiating twice gives the four terms
$$
 \delta[J_{xx}+2s\tau'J_{xv}+s\tau''J_v+s^2(\tau')^2J_{vv}]
$$
inside the integral with weight $\sqrt2/\sqrt{1-s}$. For $\tau\le1$ they are bounded after integration by a constant times
$\delta+1+(1-x+\epsilon)+(1-x+\epsilon)\tau^{-3/7}/\delta$.
Here $1-x\le\delta\tau/4$. For $\tau\ge1$ use $s\partial_v=(v\partial_v)/\tau$ and $s^2\partial_v^2=((v\partial_v)^2-v\partial_v)/\tau^2$ under the integral. The bound becomes
$O(\delta+1/\tau+(1-x+\epsilon)/\tau+(1-x+\epsilon)/(\delta\tau^2))$,
which is $O(1/\tau+\epsilon/(\delta\tau^2))$ on this region. The two bounds give exactly the integrable majorant used in §4. After $x=E-\delta u$, $\tau\ge4u$ and the integral is $O(\sqrt\delta+\epsilon/\sqrt\delta)$, uniformly even at $E=1$.

For fixed $\epsilon$, another direct continuity check is $|F''(x)|\le C_\epsilon(1+(1-x)^{-3/7})$ near 1. The contribution of $1-\rho<x\le E$ to the Abel integral is at most $C'_\epsilon(\rho^{1/2}+\rho^{1/14})$, since $1-x\ge E-x$. The earlier part is continuous up to 1 at fixed $\rho$. The same estimates give an integrable second derivative and a one-sided first derivative at the endpoint. At interior energies localize the Abel integral by a smooth cutoff near the upper limit and translate to the difference variable. The rest has a separated kernel. For the density, at compact positive energies the analogous change $u=E+j/(2r^2)$ leaves a smooth compact amplitude after localization. At sufficiently small energies the denominator is uniformly separated for an interior $x$ since the weak component has $j=O(E^\alpha)$. These facts justify arbitrary interior derivatives. The angular profiles are smooth at $j=0$ by the plateau of $P$ and the expansion of $W$, and $g$ vanishes near zero argument. At escape the weak term is uniformly $O(E^{3/4})$, the compact correction vanishes and the low-energy Abel estimate tends to zero. Only continuity at the endpoints is asserted. The original two bounds remain distinct.
