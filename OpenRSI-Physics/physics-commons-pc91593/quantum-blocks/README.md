# Quantum reference sectors in redistribution with feedback

Yohtaro Soga · Independent researcher

The reference and Bob's target Y = BC have matching orthogonal sectors g. Inside each sector let the reference split into L and S. The target reduction factors as a pure state on L and one output factor, times an arbitrary state on S and the other output factor. The initial reduction on LSB must factor between LB and S.

Both the initial LB state and the target on S and its output factor may be mixed and entangled. For m forward bits the NS-to-EA ratio of optimal squared fidelities is at most 4 × 27² × (m+1)² × [1+(1+√2)m]². This gives identical exponents at every rate, including for strings of different sector types. For pure conditional targets we get the smaller bound 108(m+1)².

[Proposal #15778](https://github.com/OpenRSI-Foundation/physics-commons/issues/15778) and [my initial #16266](https://github.com/OpenRSI-Foundation/physics-commons/issues/16266) specify the setting and earlier classical results. [Cao, #16333](https://github.com/OpenRSI-Foundation/physics-commons/issues/16333) already treats entangled projector sectors with locally maximally mixed reductions and a classical basis on B, proves a constant comparison, and derives an exponent formula and a feedback advantage. See [equations (1)–(5) and Section 7](https://github.com/gitchw/physics-commons-contributions/blob/b971bba60af18e4753e4c0909371937c894dc6cc/pc91593/proof.md). I do not claim those results. My matching-sector hypothesis is different. In the example in mixed.md even the initial reference and B are entangled, excluding equation (1) of #16333 in every basis.

To preserve the quantum input, the decoder corrects for the average of preceding unsuccessful tests. A separate finite-bit estimate bounds a joint conversion test by the best allocation of bits to merging and splitting, with a loss at most linear in m in amplitude. I use the adaptive converse, causal norm identities and rounding results of [George, Berta and Tomamichel](https://arxiv.org/abs/2612.34883), particularly Proposition 3.8, Lemma 6.2, Theorem 6.4, Lemma 7.3 and Appendix A. Coherent copying uses [Harrow](https://doi.org/10.1103/PhysRevLett.92.097902).

The [companion proofs](https://github.com/gawakkyu0603-bit/physics/tree/9abbe9fec64c8d7d479ddf46f7aec4e9a7f8e708/OpenRSI-Physics/physics-commons-pc91593/quantum-side) also give a factor-four comparison and a second-order law at positive variance for classical reference labels with orthogonal outputs and possibly noncommuting inputs on B. They treat a separate nonorthogonal phase-symmetric family. The exponential loss in limits.md concerns a restricted comparator. It does not separate EA from NS. The general question remains open.

## Proof and verification

1. [Lifting a quantum comparison](lifting.md) proves the input-preserving decoding estimate and the pure-sector theorem.
2. [Allocating an integer bit budget](allocation.md) controls one joint test without assuming multiplicativity of the fixed-budget optimum.
3. [Main theorem and entangled example](mixed.md) combine both arguments. The example is further examined in [the allocation review](review-allocation.md) and [the independent combined review](review-mixed.md).
4. [Work record](log.md). Use Python 3.10 or later without optimization. The second test uses NumPy.

~~~sh
python -B check-lifting.py
python -B check-allocation.py
~~~

The [exact tests](check-lifting-output.txt) enumerate small arrays of labels and compare Choi matrices. The [second test](check-allocation-output.txt) checks 2,808 weighted diagonal models and the example. These tests illustrate the proofs. They do not solve the full optimization numerically. SHA256SUMS covers the other files in this folder.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The two packages include work logs and verification extracts (six and four events respectively, complete=false). They omit the original prompts and full derivation history.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
