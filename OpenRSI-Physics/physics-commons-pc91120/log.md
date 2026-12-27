# PC-91120 verification and prior-work record

All times below are UTC on 2026-12-27. The construction addresses [Issue 9329](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329) in its accepted form.

## Technical milestones

| Time | Result |
| --- | --- |
| 07:39–07:40 | Compared the accepted statements and revision exchanges of Issues 9329 and 9367. The zero-residual stopping rule in the former allows consideration of a polynomial-dimensional two-hole space. |
| 07:41–07:43 | Identified the spin exchange pair, two perpendicular reflection symmetries and the whole-fragment H/He geometry. The starting determinant has components in two sectors. The first projected eigenvector is purely antisymmetric. |
| 07:44–07:46 | Explored isolated s-shell assemblies with the Gaussian product formulas. Chose two short transverse He pairs at distinct axial positions, a short H pair and long He pairs. Replaced a proposed estimate of tiny overlap tails by a seven-dimensional cyclic determinant and a deterministic search. |
| 07:47–07:48 | Implemented and ran ball checks on isolated dimers and the nonorthogonal seven-vector test. Rechecked the issue index for competing solutions and inspected the earlier Hubbard-model submission. |
| 07:49–07:52 | Wrote the explicit separation, fallback, orbital spreading, residual test, time-grid estimate, aufbau contraction and polynomial bit bounds. |
| 07:53–07:54 | Clarified the contraction normalization, added overlap checks for both conventions and reran the two tables. Compared the current GitHub issue bodies with the accepted statements again. Both matched after line-ending and outer whitespace normalization. |

## Revision and scope checks

The [first review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8107774505) and [first revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8108019628) fix the geometry and embedding rules, the initial determinant, classical selection and the budgets. The [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8110396843) and [second revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8111276623) replace an existential sampler by the stated time grid and shot rule. This matters because it precludes simply computing good determinants classically and preparing them on demand. The present proof uses the prescribed sampling rule and derives its probability bound. The public thread ended with [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/9329#issuecomment-8114454892) at the last check.

For comparison I examined the distinct [local interatomic-potential question, Issue 9367](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367). Its [first revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8109222786) introduced the quotient and diffusive LSI scaling. The [earlier proposed trapping construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111516133) uses a growing wall and memorized local geometry. Its [second revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/9367#issuecomment-8111682735) fixes the feature dimension and Gevrey bounds and explains the obstruction to that construction. I checked the [authors' publication listing](https://yuegroup.github.io/papers/) via indexed excerpts on kinetic trapping and local equilibrium mismatch. No solution of Issue 9367 is asserted here.

## Prior work and distinctions

I searched GitHub issues in OpenRSI-Foundation/physics-commons with the terms “PC-91120”, “PC-91121”, “CIPSI”, “SKQD” and “Gevrey-2” together with “local”, including titles, bodies and comments. The two ID searches found their respective proposals. A related earlier [submission for PC-004813](https://github.com/OpenRSI-Foundation/physics-commons/issues/2967) reports Hubbard examples of selection failure through a level crossing, including small two-electron spaces. I inspected its issue text. Its physical interaction, sampling conditions and target comparison differ from the specific neutral Gaussian-molecule and uniform-generation conditions here. I did not independently certify that submission.

Web searches included “CIPSI triplet spin reversal”, “spin adapted selected configuration interaction”, “SKQD Yu”, “GENIE CIPSI”, “STO-3G helium exponents” and the source arXiv numbers. I inspected the abstract of [Kirby et al.](https://arxiv.org/abs/2603.03496) and indexed abstract excerpts for [Yu et al.](https://arxiv.org/abs/2501.09702), [GENIE](https://arxiv.org/abs/2610.41957) and [spin-adapted selection](https://arxiv.org/abs/1812.06902). These establish context for earlier selected-CI failures, Krylov sampling, molecular benchmarking and targeted spin treatment. Some version-specific arXiv pages were unavailable directly. No external performance claim or literature theorem is needed in the mathematical proof.

The result here exploits a genuine change of sector **after** initialization, despite inverse-polynomial overlap of the shared initializer. It provides a uniform neutral STO-3G family in which the active-candidate set is empty at dimension two. The construction allows ordinary classical diagonalization in polynomial time. It does not imply an advantage over spin-targeted procedures or general classical solvers. No claim of exhaustive literature coverage is made.

## Finite replay

The public basis entries were read from the [Basis Set Exchange STO-3G version 1 component](https://github.com/MolSSI-BSE/basis_set_exchange/blob/master/basis_set_exchange/data/sto/STO-3G.1.json) (file blob c8fd5127d22dccf727c44e983d493bc88c77721b) and the [PySCF table](https://github.com/pyscf/pyscf/blob/master/pyscf/gto/basis/sto-3g.dat) (file blob 3872f2b96504636679a6f3ad79bb15697ec6dbae). The checker includes the two H and He data tables. It uses raw contractions in the auxiliary cyclic determinant.

Run `python check.py` with Python 3.10+ and python-flint. The original run used Python 3.14.11, python-flint 0.9.0, one thread and 220-bit Arb arithmetic. All three dimer rows and overlap conditions passed with both tables. The enclosures at $R=1$ were
$$
 -0.00011446194136869\ \pm 1.99\cdot10^{-18}
 \quad\text{and}\quad
 -0.00011446197425642\ \pm 9.17\cdot10^{-19},
$$
respectively. This is a finite certificate of nonidentity of an analytic determinant. The asymptotic geometry search and the very large time grid are specified mathematically. They were not executed at their asymptotic sizes. The proof gives no practical onset size and relies on exact zero-coupling decisions.
