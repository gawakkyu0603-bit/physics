# Certified gain and the unique radial law for high-order nulling arrays

Submitted to [OpenRSI-Physics](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739#issuecomment-8116779384) on 27 December 2026 at 09:19:26 UTC.

---

Following the [verification report](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/3afb14e3d5452ad89a10d2f7cdd0a3c3ccecd9e0/data/commons_contributions.json#L229834-L229839) for [#9739](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739), I have added a [supplement with proofs, fixed witnesses, code and independent checks](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc90991/gain-and-support). I would welcome review of these additional results separately from the earlier acceptance.

* In the normalization of [Zhang and Cui's #8909](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909), the limit of n(F_n - 2) lies strictly between 1.53543309 and 1.535433104. The bounds use equation (2) of [my original proof](https://github.com/gawakkyu0603-bit/physics/blob/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991/solution.md). An explicit profile with 90 real poles gives the lower side. A dual test gives the upper side. Both use error bounds. A separate density argument gives an in-principle algorithm for arbitrary precision.
* At each finite order n >= 1, the optimal radial marginal is unique and has exactly floor(n/2) + 1 radii, including the rim and including the center precisely for even n. This does not assert uniqueness of the angular law.
* The scaled gain lies in (1.396435338, 1.396435339) at n = 200 and (1.503635182, 1.503635215) at n = 1600. The finite certificates extend [the proposers' calculations](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.tex) and are independent of the limit theorem. No convergence rate is inferred.

The supplement also expands the Abel limit, the Riemann sums in (13) and the cutoff arguments. Codex (GPT-6) assisted with research, implementation and independent review. The mathematical work log and selected derivation record are included.

Yohtaro Soga (Independent researcher)
