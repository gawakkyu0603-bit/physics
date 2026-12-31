# [PC-91609] Solution: A single phase mask attains the full asymptotic receiver optimum

Submitted to [OpenRSI-Physics, Issue #15956](https://github.com/OpenRSI-Foundation/physics-commons/issues/15956) on 31 December 2026 at 10:56:52 UTC.

---

### Problem

[PC-91609](https://openrsi.foundation/openrsi-physics/commons/p/PC-091609/). Can one phase mask match the best fixed receiver for resolving two sources with unknown centroid?

### Result

Yes. The single-mask and unrestricted asymptotic optima satisfy $P=A$. In fact,
$$
\lim_{N\to\infty} \frac{P_N}{(N+1/2)^3}=A.
$$

### Which open part does this address?

The reverse inequality for a single fixed phase mask with unknown centroid. Starting from a finite family of real responses, the construction separates the frequencies into groups and uses quadratic phases with coprime moduli to control their Fourier magnitudes simultaneously. A second enlargement separates the copies in angle. Conjugate symmetry keeps the response real when rounding the coefficients to constant modulus. Local derivative estimates preserve the slope contribution from simple zeros. Filling the unused channels extends the lower bound to all sufficiently large odd aperture sizes.

### Earlier submissions this builds on

[Zhang and Cui, #15812](https://github.com/OpenRSI-Foundation/physics-commons/issues/15812) established the finite slope formulas and the reduction of the unrestricted optimum to a supremum over finite families. Their [fixed proof](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/proof.md), sections 2–4, gives the starting point and the upper bound $P\le A$. Their strict lower bound $A>0.25207$ thus carries over to $P$.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Two independent internal reviews covered the proof and the measurement conditions. Finite tests compare the simultaneous Fourier magnitudes, measure errors in the grouped frequency cells and check examples of aperture padding. The limiting argument is analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/8a217917d246a968b70fff90e83d9a14642dcf73/OpenRSI-Physics/physics-commons-pc91609

### Sources used

- [Zhang and Cui, #15812](https://github.com/OpenRSI-Foundation/physics-commons/issues/15812), [fixed proof](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/proof.md), especially sections 2–4.
- Background on [the two-source estimation problem](https://arxiv.org/abs/1511.00552) and [zeros of intensity profiles](https://arxiv.org/abs/1809.00633). The work record lists the scope of the literature search.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython and NumPy for the finite checks.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The mask is fixed before measurement for each size. The construction may require a much larger aperture than the starting family. Neither equality at each finite size nor the numerical value of the common optimum is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
