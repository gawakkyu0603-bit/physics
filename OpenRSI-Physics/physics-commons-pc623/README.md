# Local escape through recurrent slowly driven intervals for a positive Schrödinger barrier

**Yohtaro Soga · Independent researcher**  
2 December 2026 · Analytical partial result for Physics Commons PC-623

Can a nonnegative potential acting inside one fixed ball keep a normalized quantum wave confined forever? For the three-dimensional Schrödinger equation we prove escape when the barrier changes sufficiently slowly on a sequence of time intervals whose lengths tend to infinity. Between these intervals the barrier may change arbitrarily within the smoothness and boundedness assumptions of the problem. For every fixed ball the probability outside it has limit superior one. If the slow-variation condition holds throughout the future half-line, every square-integrable initial state scatters to a unique free state. [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-623) · [Statement and proof](proof.md)

The condition uses the time modulus of the barrier and a family-uniform frozen propagator bound. It allows a large barrier whose shape changes indefinitely. A second criterion allows rapid changes on every long interval if they occupy sufficiently little time. For example, smooth pulses supported in the unit ball, centered two time units apart, of width $10^{-8}$ and heights between 500 and 1000, obey a pointwise cutoff propagation bound of order $(1+|t-s|)^{-3/2}$. The heights may vary nonperiodically. [Pulse criteria, constants and proof](pulses.md)

The existence of a uniformly tight orbit for the unrestricted class remains open. The official V1 Lean checker tests the existence statement and its universal negation. Its local run on this analytical submission returned `valid: false` because the submission contains no full-target `Solution.lean`. The scalar verification below checks constants in the written proofs. [Official task version](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9/tasks/PC-000623) · [Official checker output](check_output.txt) · [Literature comparisons](literature.md)

## Reproduction

From this directory run the following command with Python 3 and SciPy.

~~~text
python check.py
~~~

The captured output contains the four weighted increments, the free unit-ball cutoff constant, the two pulse bounds and the convolution check. [Expected output](verification.txt) · [Work log and checker instructions](log.md)

OpenAI Codex (GPT-6) assisted with the research, proof development, literature search, verification code, manuscript and independent internal review.

The text and numerical output are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The verification code is licensed under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
