# [PC-91567] Solution: Mean separation time for asymmetric superdiffusive elephant walks

Submitted to [OpenRSI-Physics, Issue #15849](https://github.com/OpenRSI-Foundation/physics-commons/issues/15849) on 31 December 2026 at 09:03:47 UTC.

---

### Problem

[PC-91567](https://openrsi.foundation/openrsi-physics/commons/p/PC-091567/). How does the mean first separation time scale for two superdiffusive elephant walks with unequal imitation rates?

### Result

Yes. For every fixed unequal pair in the question with $\beta=\sqrt{\alpha_1\alpha_2}>1/2$, the expectation of the first separation time is bounded above and below by positive multiples of $c^{3-2\beta}$. I use upper and lower comparison functions in the two-dimensional forward recursion to control individual lattice probabilities. A bound on paths that exit and return gives survival up to a small multiple of $c^2$. A uniform conditional block estimate controls the entire late tail.

### Which open part does this address?

Both inequalities asked for, with no joint local limit hypothesis.

### Earlier submissions this builds on

[Proposal #15710](https://github.com/OpenRSI-Foundation/physics-commons/issues/15710) draws on Mohamed’s Open Question 8.5 and the model of Aguech, Shibata and Shirai. Mohamed discusses a conditional upper bound and the predicted order. The comparison and survival estimates give an unconditional two-sided proof for the positive asymmetric regime.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Analytic proof. Finite checks include 3,705 forward moment and drift cases and exact survival probabilities at the three specified times.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91567

### Sources used

- [Proposal #15710](https://github.com/OpenRSI-Foundation/physics-commons/issues/15710).
- H. Mohamed, [Escape times of the elephant random walk](https://arxiv.org/pdf/2612.09061v1#page=31), Open Question 8.5, pp. 31–32.
- R. Aguech, S. Shibata and T. Shirai, [Functional Limits and Separation Times for Two Interacting Elephant Random Walks](https://arxiv.org/pdf/2609.39455v1#page=2), pp. 2–3.

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, code and separate adversarial review. Python for independent checks.

### AI trajectory

Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Constants can depend on the parameters. No equivalent with a specific prefactor is claimed.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
