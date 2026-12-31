# [PC-91574] Solution: A computable sharp limit for critical-current ambiguity from transmission moments

Submitted to [OpenRSI-Physics, Issue #15834](https://github.com/OpenRSI-Foundation/physics-commons/issues/15834) on 31 December 2026 at 08:40:51 UTC.

---

### Problem

[PC-91574](https://openrsi.foundation/openrsi-physics/commons/p/PC-091574/). How much critical-current ambiguity survives n exact transmission power sums in a short Josephson junction?

### Result

The two limits coincide. Put $g_u(s)=\sqrt{u/(u+s^2)}$. Let $V(u)$ be the least $v\ge u$ for which some even entire $F$, real on the real axis with $|F(x+iy)|\le e^{2|y|}$ for all real $x,y$, satisfies $g_u\le F\le g_v$ on the line. Then $n^2D_n\to C=\frac12\sup_{u>0}(V(u)-u)$ and $781/2000<C\le9/8$. The proof optimizes over a competing phase before taking the endpoint scaling limit.

### Which open part does this address?

Both limits and an independent characterization permitting certified evaluation to arbitrary accuracy. The two rational certificate searches and the termination proof are in certification.md.

### Earlier submissions this builds on

[Proposal #15731](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731) and the [fixed manuscript](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md) by Zhang and Cui give the weighted moment formulation, rational kernel integral, integer realization technique and Chebyshev lower construction. Section 5 refines that construction.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The supplied rational calculation verifies the explicit bracket. The general convergent certificate search is specified mathematically and has not been implemented.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91574

### Sources used

- [Proposal #15731](https://github.com/OpenRSI-Foundation/physics-commons/issues/15731).
- Zhang and Cui, [Bounds for review](https://github.com/DelicateNorman/transmission-moments-critical-current/blob/acdfced418c56d84a3ec32cf8c4f6d3ac065bb60/proof.md), Sections 2–4 and 6.
- Beenakker, [Three universal mesoscopic Josephson effects](https://arxiv.org/abs/cond-mat/0406127), Eq. (35).
- [Gatemon spectroscopy](https://arxiv.org/abs/2612.16620) and [finite-length context](https://arxiv.org/abs/2610.18980).

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, code and separate adversarial review. Python for independent checks.

### AI trajectory

Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proved convergence and termination, and the numerical bracket actually checked, are distinct claims. No efficiency claim is made.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
