# PC-91100 work log

Times are JST on 2026-12-27. This is a selected record of sources, mathematical milestones and checks. The result is an analytic disproof. The finite tests serve as diagnostics.

- **14:34.** Read the local copy of [Physics Commons #9668](https://github.com/OpenRSI-Foundation/physics-commons/issues/9668), both issue comments, and the complete [pinned TeX manuscript](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/proof.tex) and [development notes](https://github.com/DelicateNorman/fermion-pauli-hole/blob/754b1b11a376a433c25b223e024e9a99a6256980/log.md) of Zhang and Cui. The acceptance comment assigns the problem number. The prior manuscript gives the overlap identity, the Legendre construction at nearby filling, reflected pairs of jumps, and a grouped displacement bound of order $p^{-13/4}$ on the prime subsequence. The earlier proof for that upper bound and the authors' original numerical experiments are unnecessary for the new estimate.
- **14:34–14:35.** Considered whether decomposing binary difference sets into independently movable pieces could preserve the overlap. This approach gave no bound. The useful alternative was to leave most boundaries fixed. Expanding $k$ pairs by $h=1/(4pk)$ each gives the exact missing area. The two competing costs are $pkh^3$ for the cross term and edge, and $(k^4/p)h^3$ for the coherent part of the strip overlap. Their balance gives $k$ of order $p^{2/3}$. Counting quadruples by the number of distinct reflected pairs controls the rest of the strip overlap.
- **14:35–14:36.** A Fourier estimate distinguished the unsigned sum of selected endpoint phases from the signed sum. A shorter real-space argument then replaced the frequency estimates. The even part of the added strips couples to the central cell. The odd part integrates to tents whose coefficients are controlled by the three-term autocorrelation of the original jumps. Keeping just $k$ positive grid harmonics gives a matching lower estimate for this particular construction.
- **14:36–14:37.** Wrote the proof, including the nonnegative gap identity for every admissible set and the order estimate on a subsequence. The result settles the proposed strict liminf, leaving the best possible exponent for the minimum open.
- **14:37–14:39.** Wrote and ran the finite checker under Python 3.14.11. It compares the exact sampling expectation with enumeration over 3,247 nonempty subsets across seven small primes. The integral of the squared overlap from a sweep over directed endpoint differences agrees exactly with an independent full cyclic count on all fine cells in 21 cases. The latter check also verifies the decomposition, the signed tent coefficients at every fine-grid point and bounds (6), (8) and (9). The small tests include every prefix size for $p=7,11,19,23,31$, where the asymptotic choice of $k$ may exceed the number of pairs. The two larger direct comparisons use $p=79,127$.

## Source comparison and search scope

GitHub issue searches in OpenRSI-Foundation/physics-commons for “PC-91100” returned only the proposal. The zero-padded form “PC-091100” and “fermion-pauli-hole” gave no hits. A search combining “density correlations” and “finite-range” returned the proposal and issues on other questions. Checked [#9153](https://github.com/OpenRSI-Foundation/physics-commons/issues/9153) separately. It concerns entropy of finite blocks in the same dispersion class. The live proposal still had two comments when rechecked at 14:39.

Web and literature searches used the issue title, “PC-91100”, “fermion-pauli-hole”, and combinations of “Pauli hole”, “finite range”, “density correlations”, “difference sets”, “Legendre”, “autocorrelation” and “half filling”. [Mertens and Bessenrodt, Eqs. (25)–(27)](https://arxiv.org/pdf/cond-mat/9707104) were checked from the accessible paper excerpt for the character correlation and the binary sequence convention. The cell value at zero is specified independently in the proof. No other resolution of the strict liminf question appeared in the results examined. These searches do not establish global priority.

## Reproduction

Run `python -B check.py` with Python 3.10 or later and assertions enabled. No packages or network are needed. The larger cases use the least energy among four samples from a pseudorandom generator seeded by the prime. Each example's energy is checked directly. The existence proof uses the exact sampling expectation, independently of the choice of samples in the script.

The table shows rounded diagnostics for $\Delta=I(E)-L_R$ using $p$ as scale. The integral is rational, and an integer square root encloses $L_R$ with width below $10^{-35}$. Floating point is used only for display.

| $p$ | $k$ | $\mathcal A(S)$ | $p^{10/3}\Delta$ | $p^{13/4}\Delta$ |
|---:|---:|---:|---:|---:|
| 79 | 18 | 22140 | 0.113001802 | 0.078514483 |
| 127 | 25 | 50990 | 0.109132574 | 0.072884876 |
| 251 | 39 | 154442 | 0.106978922 | 0.067503363 |
| 503 | 63 | 523618 | 0.106854064 | 0.063629774 |
| 1019 | 101 | 1704998 | 0.106737655 | 0.059928923 |
| 2039 | 160 | 5344416 | 0.103381313 | 0.054784446 |
| 4091 | 255 | 17112474 | 0.103626990 | 0.051818769 |
