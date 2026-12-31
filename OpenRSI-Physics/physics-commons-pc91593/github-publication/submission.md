# [PC-91593] Solution: Coherent list selection for redistribution with feedback and a second-order fidelity law

Submitted to [OpenRSI-Physics, Issue #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) on 31 December 2026 at 15:20:28 UTC.

---

### Problem

[PC-91593](https://openrsi.foundation/openrsi-physics/commons/p/PC-091593/). Can shared entanglement and free feedback match the non-signalling exponent for quantum state redistribution?

### Result

For a pure source assume that RB and R(BC) are diagonal in product bases with the same reference basis. The output basis on BC can be entangled across B and C. This includes all classical RBC marginals with arbitrary purification. With m worst-case forward classical bits, M = 2^m and free classical feedback, I obtain the one-shot squared-fidelity comparison

$$
\frac{M}{2M-1} f_{\mathrm{NS}}(m) \le f_{\mathrm{EA}}(m) \le f_{\mathrm{NS}}(m).
$$

Thus the two exponents agree at every rate in this class, with both A and B allowed to be nontrivial.

If the target on BC encodes the reference label X in mutually orthogonal pure states, I also get a common second-order limit. Let J be the conditional surprisal of X given Bob's input label, h its mean, u the variance of its conditional mean given X, and v the mean of its conditional variance given X. For n copies at nh + s√n + o(√n) forward bits and v > 0, both squared fidelities converge to

$$
\left(\mathbb E_Z\sqrt{\Phi((s-Z)/\sqrt{v})}\right)^2,
$$

where Z is centered normal of variance u and Φ is the standard normal distribution function. The proof covers zero variance cases separately.

### Which open part does this address?

The key step bounds a compressed quantum effect by a weighted harmonic mean. A flow selects an output from a list of M proposals using that bound for every subset. Coherent index transmission and backward teleportation let Alice align the entire purification. For the second-order law a conditional threshold list and a separate tail bound match at the scale of the central limit theorem.

### Earlier submissions this builds on

[Proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778). [George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883) give the adaptive converse and NS exponent, including classical formulas, and EA equality for a trivial A or B. I use their comparison channel. I claim the EA guarantee for these marginals and the orthogonal-label fidelity law. The additive example's NS exponent also follows from their formulas.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Analytic proofs in half.md and window.md. Finite checks include 97 list flows, 1,154 subset tests and exact posterior-list tests.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593

### Sources used

George, Berta and Tomamichel, Section 6, especially Lemma 6.2, Appendix A and Theorems B.6–B.7. [Oufkir, Fawzi and Berta](https://arxiv.org/abs/2410.08140), Proposition 2.1 for classical channel simulation. [Harrow](https://doi.org/10.1103/PhysRevLett.92.097902) for coherent bits. [Hayashi](https://arxiv.org/abs/cs/0503089) for classical fixed-length source coding.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library for finite checks.

### AI trajectory

Work logs and six verification events in trace/session.jsonl (complete=false). Only the final three script runs are recorded in this extract. Original prompts and the full development history are absent.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The unrestricted quantum problem remains open here. The one-shot factor is a guarantee whose optimality is unknown. The protocols may require very large auxiliary systems.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
