# [PC-91585] Solution: One twelfth per generation in the two-dimensional hierarchical Lorentz mirror model

Submitted to [OpenRSI-Physics, Issue #15851](https://github.com/OpenRSI-Foundation/physics-commons/issues/15851) on 31 December 2026 at 09:04:15 UTC.

---

### Problem

[PC-91585](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/). Does mean conductance in the two-dimensional hierarchical Lorentz mirror model grow by one twelfth per generation?

### Result

Yes. For every fixed positive even $A$, the mean is $n/12+O_A(\sqrt n)$ and the variance is $n/18+O_A(\sqrt n)$. Rounding matching tails down gives a stochastic lower bound. Starting at two, it certifies a mean above 110 by generation 1,300. A five-step variance-ratio estimate establishes lasting positive drift. Conditional moments then identify the limiting coefficients.

### Which open part does this address?

The full two-dimensional recursion for every stated initial count. The proof includes a finite integer computation and a separate argument for all subsequent generations.

### Earlier submissions this builds on

[Proposal #15763](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763) records the Gaussian prediction of Lefevere and Tasaki. I use the size-bias and moment estimates of Lefevere and Madrid, including their same-color deletion argument. The new steps establish entry into a positive-drift region from the minimal start and control the asymptotic errors without Gaussian closure.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The standard-library checker certifies the rounded lower distribution and the rational inequalities. A separate NumPy implementation reproduced the lower recursion. An extra factor four in one comparison in the initial checker was corrected before release.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91585

### Sources used

- [Proposal #15763](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763).
- R. Lefevere and H. Tasaki, [Hierarchical Lorentz Mirror Model](https://arxiv.org/pdf/2602.07988v5#page=3), Eq. (10) and Theorem 1.
- R. Lefevere and I. Madrid, [Large deviations for the hierarchical Lorentz mirror model](https://arxiv.org/pdf/2612.17868v1#page=6), pp. 6 and 10–15.

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, code and separate adversarial review. Python for independent checks. NumPy for a second integer implementation.

### AI trajectory

Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

This concerns the hierarchical recursion only. The rounded distributions certify lower bounds and are not the exact physical distributions.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
