# Coherent list selection for redistribution with feedback and a second-order fidelity law

Yohtaro Soga · Independent researcher

## Results for PC-91593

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

The key step bounds a compressed quantum effect by a weighted harmonic mean. A flow selects an output from a list of M proposals using that bound for every subset. Coherent index transmission and backward teleportation let Alice align the entire purification. For the second-order law a conditional threshold list and a separate tail bound match at the scale of the central limit theorem.

The unrestricted quantum problem remains open here. The one-shot factor is a guarantee whose optimality is unknown. The protocols may require very large auxiliary systems.

## Reading order

1. [One-shot theorem](half.md), including the purification step.
2. [Second-order limit](window.md), including the exact zero-variance case and a binary example. In the limit formula take Z identically zero if u vanishes.
3. [Preliminary comparison](classical.md), retained to show how the initial rejection loss was removed. The bound in half.md supersedes it.
4. Internal reviews of the [preliminary argument](review-classical.md), [stronger bound](review-feedback.md) and [second-order result](review-window.md).

## Attribution

[Proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778). [George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883) give the adaptive converse and NS exponent, including classical formulas, and EA equality for a trivial A or B. I use their comparison channel. I claim the EA guarantee for these marginals and the orthogonal-label fidelity law. The additive example's NS exponent also follows from their formulas.

George, Berta and Tomamichel, Section 6, especially Lemma 6.2, Appendix A and Theorems B.6–B.7. [Oufkir, Fawzi and Berta](https://arxiv.org/abs/2410.08140), Proposition 2.1 for classical channel simulation. [Harrow](https://doi.org/10.1103/PhysRevLett.92.097902) for coherent bits. [Hayashi](https://arxiv.org/abs/cs/0503089) for classical fixed-length source coding.

## Reproduction

Run from the archive root using Python 3.10 or later and the standard library.

~~~sh
python -I -B check.py
python -I -B check-half.py
python -I -B check-window.py
~~~

Compare [first output](check-output.txt), [flow output](check-half-output.txt) and [window output](check-window-output.txt). SHA256SUMS covers all other files. Finite tests check examples and intermediate claims. The proofs give the general statements within their hypotheses.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Work logs and six verification events in trace/session.jsonl (complete=false). Only the final three script runs are recorded in this extract. Original prompts and the full development history are absent.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
