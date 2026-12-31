# Notes on the commuting comparator restriction

The two drafts concern [PC-91593](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778). The source input, worst-case bit budget and squared-fidelity convention are those of [George, Berta and Tomamichel](https://arxiv.org/pdf/2612.34883), Definitions 5.1–5.2. Theorem 6.1 and Lemma 6.2 supply the NS domination used in both drafts. For classical proposals and the coherent index primitive see the references in commuting.md. The more general conditional output problem here requires control of quantum amplitudes in addition to classical output probabilities.

## Results on 31 December 2026 UTC

- A fixed-component mixture of subnormalized outputs loses a factor up to the forward alphabet size in the elementary pure-state example of limits.md §1. This prompted the use of a phase correction after diagonal preparation.
- By 15:24 a dyadic weighted-interval estimate and convex separation gave the polynomial factor in commuting.md. The rounding proof requires the comparator states on Bob's input labels to commute. It does not assume commuting targets.
- At 15:25 the second example in limits.md separated that restriction from the unrestricted NS model on tensor powers. It uses a binary source and collective orthonormal bases, with the classical input presentation fixed. It gives equal unrestricted EA and NS exponents.
- The standard-library command **python -I -B check.py** exercises the weighted masks on 1,000 exact rational instances and verifies 1,365 exact Walsh sign identities. It also prints floating-point margins in the packing proof for one illustrative parameter choice. These tests are diagnostics only. They do not replace the analytic arguments or simulate an arbitrary NS resource.

## A stability observation

The proof of commuting.md applies with an additional loss of $\kappa\ge1$ if the states of the comparator obey $T_b\le\kappa D_b$ for density matrices $D_b$ diagonal in one common basis. Indeed replace every amplitude matrix $V_b$ by $V_b/\sqrt{\kappa}$ before §2 and use $D_b$ as the proposal law. The Choi upper bound then has exactly the required factor $M$. The map $\mathcal V$ is a contraction, which suffices for the interval bound. The right side of (3), in terms of the new amplitudes, must be multiplied by $\sqrt{\kappa}$. Thus the loss in squared fidelity is at most $\kappa P L^2$, without changing the bit budget. This gives an exponent comparison when $\kappa=2^{o(n)}$ and suitable protocols approximate the unrestricted exponent. No such hypothesis is established for every source.
