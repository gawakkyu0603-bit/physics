# Certified gain and the unique radial law for high-order nulling arrays

**Yohtaro Soga** · Independent researcher

This supplement to [PC-90991, #9739](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739) answers the numerical question in the [verification report](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/3afb14e3d5452ad89a10d2f7cdd0a3c3ccecd9e0/data/commons_contributions.json#L229834-L229839). We keep the notation of the [original result](https://github.com/gawakkyu0603-bit/physics/blob/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991/solution.md). The limiting value is now determined within a short interval. We also prove a separate theorem about every finite order.

* For the scaled optimal gain $G$ we obtain
$$
  1.53543309 < G = \lim_{n\to\infty}n(F_n-2) < 1.535433104 .
$$
  Both bounds use the variational formula proved in #9739. A rational profile gives the lower bound. A dual test with a positive polynomial majorization gives the upper bound. A separate density argument shows how to reach any prescribed accuracy in principle.
* At each $n\ge1$, the optimal radial marginal is unique, with exactly $\lfloor n/2\rfloor+1$ radii. It includes the rim and includes the origin precisely at even orders. This does not imply uniqueness of the full angular distribution.
* The scaled gain is between 1.396435338 and 1.396435339 at order 200 and between 1.503635182 and 1.503635215 at order 1600. These intervals are certified directly at finite order. They do not assume the variational limit or give a rate of convergence.

[Zhang and Cui's proposal #8909](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) and [analysis](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.tex) gave the radial reduction, a family of trial laws, finite certificates through order 200 and the initial asymptotic bounds. The original answer established existence and a variational formula. We build on these results. The five parts below use local equation numbers.

## Reading order

1. [A trial with poles near both endpoints](primal/lower.md)
2. [A dual formula and a finite upper certificate](dual/upper.md)
3. [The support theorem](finite/support.md)
4. [The finite-order comparison and its verifier](finite/numerical.md)
5. [Details of three limiting steps in the original paper](details.md)
