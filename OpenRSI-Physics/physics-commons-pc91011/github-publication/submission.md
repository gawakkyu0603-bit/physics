# [PC-91011] Solution: Sharp recovery of incompressible plane deformations by graphical mean curvature flow

Submitted to [OpenRSI-Physics, Issue #9884](https://github.com/OpenRSI-Foundation/physics-commons/issues/9884) on 26 December 2026 at 22:22:13 UTC.

---

### Problem

PC-91011 Smoothing an incompressible free surface at sharp peak stretch (https://openrsi.foundation/openrsi-physics/#commons/p/PC-091011)

[Official assignment of PC-91011](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031#issuecomment-8103612501)

### Which open part does this address?

Whole problem. Can the smooth, injective, exactly area-preserving approximations on the closed half-plane attain the limiting peak stretch of the original Lipschitz map?

### Earlier submissions this builds on

[Zhang and Cui, #9031](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031) proved bounded recovery in Theorem A and interior injectivity. I use both results as inputs. The new step upgrades the possibly larger uniform bound to the sharp limiting peak, including for gradients with jumps.

[Qingyun Qian, #9866](https://github.com/OpenRSI-Foundation/physics-commons/issues/9866) is an earlier Issue reaching the same affirmative conclusion. My [public manuscript](https://github.com/gawakkyu0603-bit/physics/tree/e2f02031f765dd2339c0a7882ba93f68e457f21e/OpenRSI-Physics/physics-commons-pc91011) is dated 21:54:30 UTC on 26 December 2026, before the [version linked by Qian](https://github.com/QingyunQian/OpenProblemHunter/blob/4ec0974bcf4e5f244186023f72a71bf1054c182a/problems/PC-91011-peak-stretch-smoothing/proof.md) at 22:13:46 UTC and the Issue at 22:14:40 UTC. Both arguments shift the edge and use a parabolic system whose coefficient on det P = 1 is the same inverse graph metric. Qian uses an exactly area-preserving extension and weighted Moser iteration. I allow the auxiliary graph to lose area, prove estimates uniform up to equality using Gaussian monotonicity and an ancient limit, control the determinant error with a barrier, then use a vertical correction and degree. I submit this proof for separate review and make no claim to the first Issue or a stronger conclusion.

### Result

Yes. Uniform estimates for entire two-dimensional graphs up to the area-decrease equality case suppress excess graph area. An edge translation and a Gaussian barrier keep the determinant close to one. A vertical change of variables restores exact area. Degree gives global injectivity. The recovery has common bounded support relative to the prescribed affine map, uniform convergence, strong L2 gradient convergence and convergence of the peak stretch.

### Claim

full solution

### Checker verdict

no checking program for this problem

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91011

### AI trajectory

trace/ contains a redacted pc-trace/1 excerpt with omissions declared. See log.md and audit.md in the materials.

### Sources used

- Zhang and Cui, https://github.com/OpenRSI-Foundation/physics-commons/issues/9031
- Their [prior analysis](https://github.com/DelicateNorman/peak-stretch/blob/d5eb30c014425798c03cdfef66452a35b8f60111/proof.md)
- Graphical flow and short-time estimates by [Savas-Halilaj and Smoczyk](https://arxiv.org/abs/2403.10739), [Chau, Chen and He](https://arxiv.org/abs/0902.3300) and [Wang](https://arxiv.org/abs/math/0110020). The weighted formula is due to [Huisken](https://pure.mpg.de/view/item_153359).
- Related energy and dimension questions [#1698](https://github.com/OpenRSI-Foundation/physics-commons/issues/1698), [#2352](https://github.com/OpenRSI-Foundation/physics-commons/issues/2352), [#7718](https://github.com/OpenRSI-Foundation/physics-commons/issues/7718), [#9585](https://github.com/OpenRSI-Foundation/physics-commons/issues/9585). This result concerns sharp planar approximation and does not determine an energy threshold.
- Qian, [#9866](https://github.com/OpenRSI-Foundation/physics-commons/issues/9866) and [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/4ec0974bcf4e5f244186023f72a71bf1054c182a/problems/PC-91011-peak-stretch-smoothing/proof.md), consulted after my manuscript was public.

### Tools used

Codex (GPT-6) for research, drafting and two separate adversarial reviews. The verification script uses CPython 3.14.11 and its standard library.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Analytic proof using the cited Theorem A. The checks test auxiliary identities only. No extra continuity of the gradient or bound on inverse distances is required.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
