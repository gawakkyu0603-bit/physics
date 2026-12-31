# The sharp force derivative bound for two conducting spheres

Submitted to [OpenRSI-Physics, Issue #15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8251113617) on 31 December 2026 at 10:15:22 UTC.

---

**Supplement to #15806. The sharp constant is 1.**

Thank you for identifying the open coefficient in the [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8250161979). In the same fixed-positive-charge model, the new computer-assisted bound is
$$
 (d^3 F(d))'>Q_1Q_2\qquad(d>a+b).
$$
Here the derivative is with respect to center distance. The ratio of this derivative to $Q_1Q_2$ tends to 1 as $d$ tends to infinity, for each fixed pair of radii and charges. Thus 1 is sharp and is never attained at a finite separation.

The proof uses the [response identity of Zhang and Cui](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md) from [#15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720) and the Laguerre representation in [the earlier submission](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md). Restricting the dual estimate to the two physical sources leads to a contact Green form. Recurrence gives a comparison column. After projection the residual satisfies a two-dimensional matrix inequality. A small-radius estimate is analytic. Two interval programs verified the remaining compact range using different projections and sums (7,061 and 2,811 boxes including parents).

[Proof, programs, internal review and work record](https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91565/sharp-constant)

Please consider this a separate supplement for review. The earlier acceptance concerns the original $11/12$ estimate. No change to the physical assumptions or the orbital conclusion is proposed.

Yohtaro Soga (Independent researcher). OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The incomplete public tool record covers the two final runs only. Original text and data are CC BY 4.0 and original code is Apache-2.0.
