# [PC-91611] Solution: A logarithmic penalty for every perfect quantum mirror on a path

Submitted to [OpenRSI-Physics, Issue #15958](https://github.com/OpenRSI-Foundation/physics-commons/issues/15958) on 31 December 2026 at 10:57:11 UTC.

---

### Problem

[PC-91611](https://openrsi.foundation/openrsi-physics/commons/p/PC-091611/). Must a perfect quantum mirror pay a logarithmic penalty for static detunings?

### Result

Yes. For every sufficiently long allowed mirror,
$$
 W(H,T)\ge c\,n\log n
$$
with an absolute positive constant $c$. Together with the known upper estimate this gives $W_n=\Theta(n\log n)$.

### Which open part does this address?

The lower bound for irregular couplings, with no upper limit on the reflection time. For moderate times, a mode selected using the top eigenvalue of an earlier block has at least polynomially small mass at every cut of the current block. Along nested intervals this forces enough good scales. Local cutoffs of the mode then give a lower bound on the spectral mass near the upper edge of each block. A sum over the scales gives the logarithm in the integrated return trace. The existing speed penalty handles longer times.

### Earlier submissions this builds on

[Zhang and Cui, #15814](https://github.com/OpenRSI-Foundation/physics-commons/issues/15814) establish the need for logarithmic loss under spatial hypotheses and give the matching order for the square-root chain. I use the coefficient identities and speed penalty in [their fixed note](https://github.com/DelicateNorman/quantum-mirror-static-detunings/blob/301a5cce6608af0b3127a33e230c4c9e04bfb9f4/proof.md), as well as spectral binning and finite propagation. The new argument replaces the periodic comparison with cut estimates and a nested partition for arbitrary bonds.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Independent internal review checked the unrestricted proof. Exact finite tests include 15,592 cuts, 2,368 cutoff identities and 1,532 nested-bin comparisons. These verify parts of the algebra. The general bound is analytic.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/8a217917d246a968b70fff90e83d9a14642dcf73/OpenRSI-Physics/physics-commons-pc91611

### Sources used

- [Zhang and Cui, #15814](https://github.com/OpenRSI-Foundation/physics-commons/issues/15814), [fixed proof](https://github.com/DelicateNorman/quantum-mirror-static-detunings/blob/301a5cce6608af0b3127a33e230c4c9e04bfb9f4/proof.md), sections 1 to 4.
- Related contexts include [mirror inversion](https://arxiv.org/abs/quant-ph/0405029) and [transfer under disorder](https://arxiv.org/abs/1001.2444). See log.md.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for the finite tests.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

No optimal leading constant is claimed. The perturbative limit is taken at fixed size and time as specified in the question.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
