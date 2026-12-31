# Redistribution with noncommuting side information

Yohtaro Soga · Independent researcher

Supplement to [PC-91593, #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266). [Initial submission materials](https://github.com/gawakkyu0603-bit/physics/tree/c806ac30b70f9b41d1a6ddfc361f2d16cba81560/OpenRSI-Physics/physics-commons-pc91593).

The reference label X is classical jointly with Bob's target BC. Conditional target states may be mixed and have pairwise orthogonal supports. Their reductions on Bob's input B need not commute. For example the two output vectors can be |0⟩|0⟩ and |+⟩|1⟩.

1. With m worst-case forward bits and free feedback, optimal EA squared fidelity is at least one quarter of optimal NS squared fidelity. At zero bits the two agree. This gives equal exponents at every rate for this class.
2. At positive total information variance the second-order fidelity formula of the original orthogonal-label example extends to these quantum inputs. The mean H(X|B) and the two variance components now come from the conditional relative spectral law used in (Q1) when total variance is positive.

For these orthogonal outputs, the decoder equalizes the sum of the failure deficits with dummy tests. The window uses spectral pinching and a separate coherent random-bin decoder.

I also obtain exponent equality in a family with **nonorthogonal, noncommuting outputs**. The reference and Alice carry coherent copies of two independent uniform bits g,h. Conditional on them, BC is in the state √a_g |00⟩ + (−1)^h √(1−a_g) |11⟩, for example a_0 = 2/3 and a_1 = 3/4. Phase averaging permits a common eigenbasis for the comparison channel's outputs on Bob's input labels. An amplitude decomposition by dyadic ranges followed by coherent phase selection then costs at most a polynomial factor in fidelity.

The proof uses the common eigenbasis. A separate example at zero rate shows exponential loss from imposing it, even though unrestricted EA and NS agree there. The unrestricted question for general sources remains open.

## Proofs and attribution

- [A one-shot comparison and its adjustable version](decoder.md).
- [Second-order result](quantum-window.md), including a conditional coupling of spectral distributions.
- [Internal review](review-quantum.md).
- [Amplitude decomposition for a commuting comparator](commuting.md). This separate result starts with a classical input marginal.
- [Independent check and proof for the symmetric family](review.md), [second check of its symmetry](review-symmetry.md) and [limitations of two reductions](limits.md). The example with an exponential gap compares the restricted comparator with the unrestricted model.

[Proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) and [my original #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266). The argument uses the adaptive converse of [George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883), Lemma 6.2. [Tomamichel and Hayashi](https://arxiv.org/abs/1208.1478) treat finite-block compression with quantum side information under a different error criterion. The related [#2868](https://github.com/OpenRSI-Foundation/physics-commons/issues/2868), [#3202](https://github.com/OpenRSI-Foundation/physics-commons/issues/3202) and [#13368](https://github.com/OpenRSI-Foundation/physics-commons/issues/13368) concern a single quantum message without free feedback.

In the symmetry check, half.md refers to the original submission. See also [comparison work log](comparison-log.md).

## Reproduction

Run the first test with Python 3.10 or later and the standard library. The second also needs NumPy.

~~~sh
python -I -B check-decoder.py
python -B check-quantum.py
python -I -B check.py
~~~

[Exact decoder checks](check-decoder-output.txt) cover noncommuting examples and conditional sampling. [Numerical checks](check-quantum-output.txt) cover nine quantum words and 6,400 collision patterns. The third script uses the standard library for [mask, phase and gap checks](check-output.txt). Last floating-point digits can depend on the platform. The proofs are analytic. SHA256SUMS covers the other files.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The work log and three verification runs (six events, complete=false) accompany the proofs. This extract omits the original prompts and full derivation history.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
