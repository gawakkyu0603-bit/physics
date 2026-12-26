# Work record for PC-91011

Yohtaro Soga (Independent researcher). Prepared with OpenAI Codex assistance in research, derivation, drafting and testing. Times below are approximate UTC on 26 December 2026. This record summarizes the sources, decisions, and checks for the accompanying proof.

## Problem and baseline, 21:38–21:39

Read [the original proposal by Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031), its [PC assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/9031#issuecomment-8103612501), the proposers' [proof](https://github.com/DelicateNorman/peak-stretch/blob/d5eb30c014425798c03cdfef66452a35b8f60111/proof.md) and [work record](https://github.com/DelicateNorman/peak-stretch/blob/d5eb30c014425798c03cdfef66452a35b8f60111/log.md). Took the interior embedding and the nonsharp bounded recovery in Theorem A as substantive inputs. The target for this work is the sharp essential supremum for all the admissible maps. It includes gradients with jumps. The argument depends on the cited theorem and does not independently reconstruct its proof.

## Method and literature, 21:39–21:42

Checked the graphical mean curvature flow results of [Savas-Halilaj and Smoczyk](https://arxiv.org/abs/2403.10739) and the parallel form identities of [Wang](https://arxiv.org/abs/math/0110020). Reviewed [Huisken's monotonicity formula](https://pure.mpg.de/view/item_153359) and its [weighted version, Theorem 6.17](https://gigda.ugr.es/curso-flujo/An_introduction_to_MCF.pdf#page=63). The constants in a strict area-decrease theorem need not be uniform at equality. The manuscript supplies the required curvature estimate using the symmetry of the second fundamental form in dimension two, ancient compactness and the Gaussian formula.

For the free edge, shifted the target map into the interior and extended the input by smoothly freezing the vertical argument. The resulting graph may lose the unit Jacobian above the shifted half-plane. To recover it away from the extension, derived a Gaussian barrier for the angle defect with a potential bounded by a constant divided by time. The comparison uses smoothness of each individual input at time zero.

## Manuscript, 21:42–21:44

Wrote the proof in solution.md. The heat estimate removes excess area at a time scale chosen using the initial integral excess. Checked how the affine exterior is restored, how a vertical coordinate change enforces determinant one on a neighborhood, and how local degree excludes global collisions after the inward shift. The shift is sent to zero last.

## Checks and overlap search, 21:44–21:46

Ran `python -B check.py` with Python 3.14.11 and the standard library. The exact rational checks cover 35 signed slope pairs, 735 polarization samples, the Gaussian barrier coefficient and 744 vertical restoration tests. The output is recorded in check-output.txt. These check auxiliary algebra only. There is no numerical simulation of the flow or machine verification of the analytic proof.

Reviewed the related area-decreasing flow setting in [Lubbe](https://arxiv.org/abs/1608.05394). Also checked related work on [planar bi-Lipschitz approximation](https://arxiv.org/abs/1106.1192), [area-preserving extension](https://arxiv.org/abs/2508.00184) and [creases](https://arxiv.org/abs/2612.24194). The GitHub search for PC-91011 and PC-091011 in the Physics Commons titles, bodies and comments returned the proposal alone at approximately 21:45 UTC. Additional searches used peak stretch, peak principal stretch, crease, mean curvature flow and PC-90136. Related energy and folding questions include [#1698](https://github.com/OpenRSI-Foundation/physics-commons/issues/1698), [#2352](https://github.com/OpenRSI-Foundation/physics-commons/issues/2352), [#7718](https://github.com/OpenRSI-Foundation/physics-commons/issues/7718) and [#9585](https://github.com/OpenRSI-Foundation/physics-commons/issues/9585). No competing sharp recovery proof was identified in those searches. Search coverage is limited and priority remains subject to review.
