# Additional record for the five-point and general constructions

27 December 2026 UTC, following the checks in [log.md](https://github.com/gawakkyu0603-bit/physics/blob/e900869ae5cebe54931af94cc2351223e8cbf37f/OpenRSI-Physics/physics-commons-pc91141/log.md).

* **10:35–10:36.** I allowed the two products to miss different sites, imposing $c_2(y)=c_1(-y)=0$ with a degree-two signed factor. A numerical search over degrees two, three and four for the other factor suggested feasible roots at the latter two degrees. For degree three the equations reduce to $y=(9-u)/(u+3)$ and $u^3+2u^2-53u-90=0$ after dropping a boundary root. This gives [the five-point example](solution.md). At degree four the same asymmetric cancellation gives six points.
* **10:37.** The standard-library run `python -B check.py` confirmed the two positive five-site lists, zero barycenters, all grouped difference weights, oriented orders seven and five, and the first different even moment on equal legs at degree twelve. The script reduces powers modulo the displayed cubic and certifies strict signs by rational bisection. The factor denominators are handled by the identity $1/(a-u)=(a^2+au+u^2+2(a+u)-53)/f(a)$ for the cubic $f$. The direct comparison uses doubled positions and the common raw mass as in the seven-site check.
* **10:38–10:40.** For the [general proof](solution.md) the two degrees grow together, differing by one or two. Specifying $u=-A_1=B_1(-y)$ fixes both shifts. The interval in §2 forces $A_2/u\ge u+1$ and all remaining ratios of the positive factor below $u$, preventing any extra cancellations. The value $1/5$ bounds the smaller endpoint $y$ from below for every pair of degrees used. The intermediate value argument proves existence without any numerical choice of roots. The five-point example is the case $a=2,b=3$. The original seven-point example in [proof.md](https://github.com/gawakkyu0603-bit/physics/blob/e900869ae5cebe54931af94cc2351223e8cbf37f/OpenRSI-Physics/physics-commons-pc91141/solution.md) uses a different arrangement with the same index missing from each product.

## A limitation of the degree-two by degree-two construction

This elementary check concerns only the lists (1) of [all.md](solution.md) with both degrees two and nonintegral shifts. It does not settle the four-source case.

Both orientations must have positive endpoint products, so each list has endpoints of the same sign. A shift of magnitude between one and two violates this condition. For magnitude below one both lists would be positive if both shifts were in this range, giving five occupied sites. For magnitude above two the middle weight is negative, and if this happens twice the coefficient at index one is negative. Reflecting either factor or exchanging factors only swaps or reflects the products. Thus for the remaining case take the signed list $(1,-u,v)$ with $u>2$, $v=u(u+1)/(8-u)$ and the positive degree-two list with shift $0<y<1$.

Positivity of the first interior coefficients forces $u\le B_1(-y)<4$. Then $v>1$ and $B_2(t)=B_1(t)/B_1(-t)$ for $t=\pm y$. Thus $c_3(t)=B_1(t)(v-u/B_1(-t))>0$ at both signs and $c_1(y)>0$. We would need $c_2(y)=0$. Since
$$
 c_2(t)/B_1(t)=1/B_1(-t)-u+v/B_1(t),
$$
the value at $-y$ is strictly larger. Hence the other missing site must be $c_1(-y)=0$, forcing $B_1(-y)=u$. But then $v=B_1(y)(u-1/u)>u^2-1$, whereas $v=u(u+1)/(8-u)<u^2-1$ for $2<u<4$ since $(8-u)(u-1)>u$ there. This excludes only this attempted continuation.

The original seven-point solution and reproducibility record remain available at the links above. Background references on the observable and on phase retrieval are discussed in that earlier log. This package contains the unified proof. Both examples use the odd moment construction of Zhang and Cui.

## Update before publication

The search before publication found the submission of 27 December 2026, 10:52:43 UTC. [Qingyun Qian, #10640](https://github.com/OpenRSI-Foundation/physics-commons/issues/10640) already disproved the original universal bound for n = 5 and 6 by signed convolution with different cancellations in the two orientations. The [proof, Sections 3–5](https://github.com/QingyunQian/OpenProblemHunter/blob/66267454e81cfe153f32b7a8f299cca3f6cec2ae/problems/PC-91141-stellar-three-photon-resolution/proof.md) also reports numerical examples for n = 7 through 10 in Section 5.2. The contribution here is a uniform analytic construction and positivity proof covering every integer n >= 5. For the two small cases, our degree pair is (2,3) or (2,4), giving factor lengths (3,4) or (3,5). In the notation of that paper, our shifts x and y correspond to twice s and twice tau. The vanishing indices 2 and 1 coincide. No priority is claimed here for the disproof or for those two cases. Our previously published seven-site example used a common missing index. The new proof works because the two degrees differ by at most two and a single parameter interval controls all remaining coefficients.
