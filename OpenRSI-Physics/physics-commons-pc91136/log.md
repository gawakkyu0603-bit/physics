# PC-91136 research record

27 December 2026 UTC. Selected mathematical milestones and checks.

## Prior work and scope

- 09:43. Read [issue 10028](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028), the intake acknowledgement and [acceptance as PC-91136](https://github.com/OpenRSI-Foundation/physics-commons/issues/10028#issuecomment-8116985920). The two comments available at the initial check concerned intake and acceptance. Repository searches for the problem number, the issue number, and Liouville together with waves did not identify a competing solution to this question.
- 09:43–09:44. Read Zhang and Cui's [pinned manuscript](https://github.com/DelicateNorman/liouville-tank/blob/c1e33c073afb6e3ec48d7bf3574922d890fca2b5/proof.md) at commit `c1e33c073afb6e3ec48d7bf3574922d890fca2b5`. Their §§3–6 and 18 give the operator, chord extension and realization used here. They obtain exponent one for rapid uniform returns, prove that some local forcing is unbounded in general, and construct Liouville tanks with slow maximum returns. Those examples leave the response exponent open.
- 09:44–09:52. Searched for prior work on internal waves, chess billiards, Liouville rotation, parabolic approximation and Birkhoff sums. [Colin de Verdière and Li](https://arxiv.org/abs/2306.13834) and [Li](https://arxiv.org/abs/2301.12365) give boundedness results in a different arithmetic regime. [Zhu and Li](https://arxiv.org/abs/2210.13384) study regularity including the Diophantine square. I verified the positive and negative iterate derivative bound directly against [Watanabe, Theorem 1](https://arxiv.org/pdf/math/0602447), whose preliminaries also record the Denjoy theorem. I found no matching negative answer in this search. This is a limited comparison and makes no priority claim.

## Construction and estimates

- 09:44. Identified a sufficient condition for power control of odd ray averages. A one-sided rational approximant has to control displacement away from a reflection-symmetric orbit, with a quantitative coefficient. A large maximum displacement by itself leaves this unresolved.
- 09:45. Used a rational shift commuting with a parabolic flow as the model stage. Adding a constant to the velocity makes the stage conjugate to an exact finite rotation. A finite product of complementary cutoffs gives a smooth time change. Antisymmetrizing its time keeps the perturbation one-sided and localizes the change in maps to regions where the old coordinate has uniformly controlled derivatives in the rescaled variable.
- 09:46. Derived the block estimate from monotone comparison in both time directions. The inverse iterate bound applies to the limiting diffeomorphism only. Transferring the odd averages to boundary data gives small supremum and bounded variation. Splitting the fractional seminorm incurs a logarithm, allowing an approximate solution at the drive.
- 09:47–09:48. Completed [the standalone counterexample](solution.md). In §7 the constants may depend on the previous stage. The current denominator is still free after fixing the new flow time. Its size absorbs those constants. This is what makes the displacement lower bound uniform across the stages.
- 09:50–09:52. The [additional estimate](stronger.md) uses the current stage coordinate in the drift analysis. A grid derivative sum and a bound on the number of cells crossed yield an odd average of size $O(N^{-1}\log^2(2N))$ on a suitable length. The extra denominator condition can be imposed at every step after the first. The upper exponent becomes $4/5$ for this choice, while $40/41$ suffices to disprove the assertion independently.
- 09:52. Rechecked the spectral split and noted that the boundary trace estimate needs only the supremum of the forcing. Neither proof asserts a matching lower exponent. In particular the upper bounds allow unbounded responses as in the pinned manuscript.

## Reproduction

Run `python -B check.py` with assertions enabled. Only the Python standard library is used. The file is independent of the proofs. The final run at 09:50 passed the following checks.

| Test | Method | Count |
|---|---|---|
| Discrete boundary identity for odd data and both involutions | Exact fractions | 834 |
| Complementary cutoff products and reflected defect | Exact fractions | 100 |
| Smooth step $1/3$ to $16/47$ | Floating point | 235 samples, 21 active |
| Smooth step $1/3$ to $50/149$ | Floating point | 745 samples, 21 active |
| Smooth step $2/5$ to $79/197$ | Floating point | 985 samples, 38 active |
| Smooth step $3/8$ to $122/325$ | Floating point | 1625 samples, 38 active |

In the smooth tests the model flow is computed from the exact identity $\frac{d}{dt}\cot(\pi y)=-2\pi$ in one cell of the scaled variable. The tests compare both ways to evaluate the defect, local support, order of the new and old stages, reflection symmetry, and the one-turn displacement estimate. The small denominators are finite checks of formulas only. Neither smooth convergence nor the infinite-time exponent is inferred from these samples.
