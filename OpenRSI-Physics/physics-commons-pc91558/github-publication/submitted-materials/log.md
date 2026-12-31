# PC-91558 research and verification record

All times are UTC on 2026-12-31. This chronology covers research before submission.

## Sources and scope

- 09:09–09:10. Checked [the official proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429) against entry 91558 of the supplied Physics Commons data. The revised question assumes an irrational rotation number. Its arithmetic status is outside the claim.
- 09:09–09:11. Read Zhang and Cui's [fixed note](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md) and [coefficient code](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/constants.py). The free projections, first variations, onset test, one-sided records, strict loss on deletion, and uniform continuation for a fixed run cutoff are their results. The new claim is a uniform bound on the runs of *all* branches surviving a prescribed overload, from a nonlinear correction to the phase advance.
- 09:10 and 09:16. Searched the public repository for PC-91558, PC-091558, buckled rod and buckled elastica. The search returned the proposal alone as a relevant issue. Also checked the [journal abstract](https://link.springer.com/article/10.1007/s00707-026-04845-9) and [preprint abstract](https://arxiv.org/abs/2604.14304) of Suryanarayanan, Patel, Pathak and Singh, which report post-contact computations through mode ten. The preprint full text was unavailable through the web reader. The literature check does not certify priority.

## Derivation and checks

- 09:11–09:14. Local arc equations gave a uniform neighborhood for the force and normal-angle bounds. A preliminary calculation using horizontal reactions alone omitted a second-order contribution. The vertical displacement equation and a separate review both identified a linear tilt of the normals. The corrected coefficient includes the endpoint-angle and rotated-force terms in equations (6)–(7).
- 09:14–09:16. Wrote the propagation estimate and the contradiction for long runs. An exploratory midpoint computation gave approximately −0.1488023 for the untilted contribution to the coefficient in (10), +1.3053460 for the additional term, and +1.1565436 in total. These decimals play no role in the proof.
- 09:16–09:18. A second review suggested choosing the target energy by the run length to place the terminal phase at an odd multiple of π. This removes the use of irrationality from the mechanical bound. The published question's hypothesis is used in the final comparison of growth factors via the onset results of Zhang and Cui.
- 09:16–09:18. Implemented a separate certificate with exact rational summation of the complete elliptic series, a midpoint bound on two vertical-tangent integrals, and integer square roots with outward error control. It gives the strict lower bound $Jq/\mu>13/20$. Reran the checker and matched the stored output after ordinary text newline conversion.

## Reproduction

Run `python -I -B check.py` with Python 3.9 or later in this directory. The script needs only the standard library. Its output is recorded in [check_output.txt](check_output.txt). It certifies the inequalities in [Section 4](proof.md). The nonlinear arc expansion and the uniform propagation argument are analytic. No exhaustive search over words or numerical continuation is needed.
