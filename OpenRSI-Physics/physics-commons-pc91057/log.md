# PC-91057 work record

Yohtaro Soga (Independent researcher)

OpenAI Codex assisted with literature screening, derivation, drafting and exact algebra checks. This is a retrospective technical summary for 27 December 2026 UTC. It records the steps and dependencies needed to assess the proof, without private session data.

## Prior work and scope

- Checked [proposal #9386](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386), its two public comments including [assignment of PC-91057](https://github.com/OpenRSI-Foundation/physics-commons/issues/9386#issuecomment-8108204472), and the official statement. Searches including titles, bodies and comments for 91057, the zero-padded form and radial pulsator wording located no competing Physics Commons solution in the indexed results. The 91057 search was repeated after drafting. Index coverage can change.
- Read Zhang and Cui's [pinned source](https://github.com/DelicateNorman/capped-radial-pulsation/blob/c4b47e81d4816a195ead034a3a2746cac2febd1c/proof.tex) and checked the accompanying [audit](https://github.com/DelicateNorman/capped-radial-pulsation/blob/c4b47e81d4816a195ead034a3a2746cac2febd1c/audit.md) and development materials for overlap. Their mixture representation, ground-state analysis, dilation comparison, asymptotic upper bound, concentration and tangent inequality are credited in the paper. Their fixed-cap counterexample allows inertia to vary.
- Web screening used terms including fixed inertia, radial pulsator, uniform envelope, fundamental stellar radial oscillation frequency, monotone density and hydrostatic Newtonian bounds. For example, [Physics Reports 46 (1978), §5.3.2](https://ccom.ucsd.edu/~lindblom/Class/physics_reports_46_201_1978.pdf#page=33) compares moments of inertia at fixed mass and radius, a different objective. The searches found no earlier exact eventual-uniqueness theorem for this problem. This is a limited search result.

## Construction and checks

1. Preserved the variable positive floor by minimizing separately at each cap and an auxiliary floor common to a candidate and a possible competitor. Applied the published comparison to those minimizers.
2. Isolated the nonnegative slack from each ball in the original energy. Its total is little-oh of the first correction, yielding local control of the true mode.
3. Froze the mode in the density variation. Removed the compulsory outer atom and checked strict feasibility of the moment projection so the separating functional has a nonzero cost coefficient.
4. Used a support median and flux estimates on both sides to evaluate the contact equations. Separated cap saturation, exclusion away from the core, and local exclusion of arbitrarily fine splits.
5. Differentiated the contact condition and checked density cancellation. Tested the derivative relations on a polynomial trial mode and a discontinuous two-layer profile, verified the tangent factorization at rational points and checked an explicit relative interval for quadratic absorption.
6. Ran `python check.py` with the Python standard library. Expected plain text is in `check-output.txt`. The finite tests only check algebra, including one-sided formulas at a jump. They do not certify the asymptotic estimates or supply a numerical cap threshold.
