# Technical record for PC-91043

Times are UTC on 2026-12-27. These selected milestones describe the mathematical work and verification.

* 08:41–08:46. Compared [issue 9335](https://github.com/OpenRSI-Foundation/physics-commons/issues/9335) with [the fixed note](https://github.com/DelicateNorman/friction-pad-edge/blob/7b9860ca0962acc204b3d27f7a70f296323f3eb9/proof.tex), in particular its inversions, dual potential and rim atom. The issue snapshot contained the intake and acceptance comments. Searches for the exact problem number and the pinned friction-pad project identified no additional answer in the repository. This is a scoped comparison. The issue cites [Farkas et al.](https://arxiv.org/abs/physics/0210024v1) and [Li et al.](https://arxiv.org/abs/2612.26550) for physical background. Neither is an input to the proofs here.
* 08:46–08:51. A diagnostic discretization of the inverted optimization suggested alternating isolated rings and negative dual contacts leading into a continuous flat region. This observation motivated the use of the radial Coulomb potentials of signed measures. No mesh output is used as proof.
* 08:52–08:56. Developed the signed commutator inequality, then the dyadic improvement from rapid decay to finite support. The shrinking widths require a local bound for the derivative of the half Laplacian. The one-sided radial distribution inequality for that derivative gives the necessary amplitude gain.
* 08:59. Completed the compact saturation result, the three moment identities, the recovery construction and the two-sided error estimate. The proof uses §§1–8 of the fixed note. The rate does not require a unique limit.
* 09:00–09:06. Obtained the weighted integral condition at a negative contact cluster from the derivative of the Poisson extension. Developed a separate rational certificate for the sign of the dual potential on the interior. It uses the ring parameters in §9 and the stated strict lower bound 0.1122 from §§11–12 of the fixed note. The latter is an input and is not reverified by this script.
* 09:06. Ran the standard-library checker with Python 3 without optimization. It verified 2,048 cells with 1,025 terms per series and 80 fixed-point bits. The two minimum lower bounds displayed as decimals were 0.024916686177838876 and 0.027264454159091282. Both rational checks exceeded 1/50. The tail tests passed.
* 09:08. Finished the exclusion of earlier negative contact clusters by a sharp radial cut.
* 09:12. Completed the noncrossing argument for conditional uniqueness. Added the small positive radius clarification in §3 of the main proof after review. The possibility of infinitely many positive contacts accumulating strictly between the rim and the terminal radius remains unresolved.

Read the files in the order [proof.md](solution.md), [contacts.md](contacts.md), [conditional.md](conditional.md). Reproduce the only new computer-assisted step in this directory with

```text
python check.py
```

The local fixed manuscript inputs have SHA-256 digests

    proof.tex  4E818FBA353292E7902D38A295F714E3FDC619E8BDFC3FDE342BFE396955E561
    proof.pdf  444EED85B9713883845FB59E7374E1A02DBD2863B81D99D9FD339A69BFB60BBE
