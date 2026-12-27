# PC-91118 technical record

**27 December 2026, UTC.** The claim proved in `proof.md` is the lower half of the proposed count. The upper half remains unsettled.

| Time | Work and checks |
|---|---|
| 06:38 | Read [Issue 9855](https://github.com/OpenRSI-Foundation/physics-commons/issues/9855), its acknowledgment and acceptance, and the [Zhang–Cui manuscript and diagnostic](https://github.com/DelicateNorman/vortex-soft-count/tree/3f05f82f7c871f8392b6e9bbd19bbc978034d96b). Their rotation formula is exact. Estimating its cost by the kinetic energy introduces the logarithmic factor. |
| 06:38–06:40 | Derived the additional phase term under magnetic transport. Its cross term is the contraction of a symmetric traceless shear against the current and a gradient. Angular averaging supplies two shear components of equal weight. The sum of the squared gradient projections of those two components recovers the full squared current by Fourier transformation. |
| 06:40–06:42 | Checked [Sandier–Serfaty, Theorem 5, parts 1 and 3](https://arxiv.org/pdf/1011.4617v2#page=19), including the applied-field regime and leading obstacle energy used by the earlier disk comparison. Derived the bound on the current after smoothing from first variation and an interior energy replacement. The magnetic commutator and modulus equation yield the interior $L^1$ estimate for the kinetic energy missed by the current. |
| 06:42–06:44 | Wrote the proof using two global scalar potentials multiplied by a compactly supported shear about each center. Verified the cutoff error $O(R+s/R)$ in units of the total kinetic cost. The choices $s=\epsilon^{3/10}$ and $\epsilon^{1/4}\le R\le1/\log(1/\epsilon)$ keep the averaged error within $O(\epsilon)$ after removing the geometric factor. Selected separated centers before imposing the single real phase constraint. |
| 06:44–06:46 | Implemented and ran the integer projection test and independent Landau-gauge quadrature in `check.py`. Compared the direction of the current term with the first variation and compared both signs of the additional phase coupling with the real Hessian. |
| 06:48–06:50 | An independent review of the count suggested extending the range to a fixed upper radius by oscillatory Hamiltonian variations and four directional bounds. Verified the expansion of the inverse transpose and the Lipschitz multiplier estimate for weighted Fourier projections. |
| 06:52–06:54 | Added Section 8. Summing the two quadratures of the oscillation gives an exact tensor identity for the combined flow acceleration. The extended estimate implies $\lambda_m\le C m^2\kappa^{-3}$ through $m\le a\sqrt\kappa$. Implemented a direct nonradial test of (12) in the same interior gauge, evaluating the acceleration from that tensor. |

## Prior work checked

Searches in Physics Commons used `PC-91118`, `soft modes` with `vortex`, `Döding`, and `magnetic` with `Ginzburg` and `Hessian`. All four returned just the proposal. The [pinned manuscript, Sections 3–9](https://github.com/DelicateNorman/vortex-soft-count/blob/3f05f82f7c871f8392b6e9bbd19bbc978034d96b/proof.md) gives the two global energy estimates and the basic rotating test. Its lower count is $c\sqrt{\kappa/\log\kappa}$ and its upper count is $C\kappa$. The present correction acts on the phase inside the twist and yields the claimed lower order after averaging.

Literature searches covered high-$\kappa$ coercivity, Hessian spectra, soft vortex modes and lattice shear. [Döding](https://arxiv.org/abs/2603.20039) reports a finite-element gap computation. [Henning](https://arxiv.org/abs/2611.11429) studies coercivity and local minima. [Rodiac](https://arxiv.org/abs/2310.01172) considers inner variations with applied field of logarithmic order. [Di Fratta and Slastikov](https://arxiv.org/abs/2612.37587) address a rapidly rotating trapped Gross–Pitaevskii system. For these four comparisons I used the article records and abstracts. No equivalent lower count appeared in the material checked. This limited search does not establish global priority.

## Reproduction

Run `python -B check.py`. Tested on Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1.

```text
integer Fourier tests 9408
n=24 stress error 7.81e-18  direct 10.45981968864  corrected shear 10.45981968864  reversed cross term 11.20021878181
oscillatory pair direct 0.1700490533034  flow 0.1700490533034
n=48 stress error 6.07e-18  direct 10.45981968864  corrected shear 10.45981968864  reversed cross term 11.20021878181
oscillatory pair direct 0.1700490533034  flow 0.1700490533034
n=96 stress error 2.6e-18  direct 10.45981968864  corrected shear 10.45981968864  reversed cross term 11.20021878181
oscillatory pair direct 0.1700490533034  flow 0.1700490533034
```

The Fourier tests use exact integers after clearing denominators. The numerical patch uses $A=(0,x)$ and a real field satisfying the interior Euler equation with prescribed initial values. Only compactly supported variations are used. It is a diagnostic for the identities, with no assumption that the patch is a square minimizer and no inference of eigenvalue asymptotics from finite samples.
