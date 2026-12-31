# Work record and reproducibility for PC-91583

## Selected steps on 2026-12-31 (UTC)

- 08:07–08:08. Compared the [Physics Commons catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) entry 91583 with [issue 15755](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755). GitHub issue search by identifier located the proposal. The [contributions snapshot](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) from 08:06 had no solution record for this identifier. A search for the orbit-dimension conjecture led to [Mamon v5](https://arxiv.org/abs/2506.07995v5). These searches do not establish priority.
- 08:08–08:09. Reversed the mode labels and counted earlier occupations. Rephasing gave a matrix depending on the larger of two mode indices with a diagonal correction. A Gram identity and row differences gave a strict singular value bound. The linear equation on the one-photon component then yielded an induction over the columns of the passive generator.
- 08:09–08:11. Checked [Table I and Theorem 1](https://arxiv.org/pdf/2506.07995#page=3) and [Appendix J](https://arxiv.org/pdf/2506.07995#page=45), in particular the support restriction in (J29). Wrote the proof for the proposed state, the consequence for all four groups and cutoffs, and a separate extension using order-preserving photon removal. The small-cutoff arguments and the maximum itself are already in the cited source.
- 08:11–08:12. Built generator matrices by direct enumeration of occupations with no rephasing or use of the analytic index formula. Ran the standard-library check twice using Python 3.14.11. All 35 choices of mode count and cutoff gave the predicted ranks for the four groups, for 140 comparisons. The second run took about 2.4 seconds including process startup.
- 08:12. An independent local review also checked the original normalized Fock ladder representation for cutoff two and enumerated occupation indices for the extended support. See the separate audit for its code and scope.

## Reproduction

Run `python -B check.py` with Python 3.9 or later. The saved standard output is [check_output.txt](check_output.txt). Here $L$ is the highest occupied photon number. For $L=0,1,2$ this tests the corresponding kets of (J29), and $L=3,4$ tests the extension in Section 4 of [the proof](proof.md). The columns headed PLO, DPLO, ALO, GO are the four computed ranks. No finite list of checks is used as a premise of the proof.

### Why the finite checks are exact

The code works in the ordinary monomial basis of the polynomial realization. It omits the common normalization $1/\sqrt J$ and includes $1/\sqrt{\prod_j n_j!}$ for each input occupation. The output coordinates differ from normalized Fock coordinates by invertible positive real row scalings. The basis for diagonal pair creation uses $B_{jj}=2$ or $2i$ to clear the factor $1/2$. Every generated monomial is retained.

Let $D=\operatorname{lcm}(J,24)$ and $\xi=\exp(2\pi i/D)$. Before reduction one can write the real and imaginary parts of the phases as $(z^j+z^{-j})/2$ and $(z^j-z^{-j})/(2i)$, with $z=\xi^{D/J}$ and $i=\xi^{D/4}$. The needed square roots $\sqrt2,\sqrt3$ are sums of primitive eighth and twelfth roots and their inverses. Thus the real matrix entries lie in $\mathbb Z[\xi,1/6]$ for the tested cutoffs.

For each size the script finds a prime $p\equiv1\pmod D$ and an element $t$ of exact order $D$ in the prime field. As $p$ does not divide $D$, the roots of $X^D-1$ are simple. The order test excludes any cyclotomic factor for a proper divisor of $D$, so $t$ is a root of the $D$th cyclotomic polynomial. Substituting $\xi\mapsto t$ is therefore a ring map, with all denominators invertible. Each nonzero minor after reduction certifies a nonzero minor before reduction. The ranks obtained reach the real upper bounds in (J13), including the obligatory passive kernels at cutoffs zero and one.

