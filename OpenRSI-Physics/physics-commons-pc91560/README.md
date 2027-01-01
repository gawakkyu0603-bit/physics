# Concavity of the Schmidt sum at a beam splitter with vacuum

[aiXiv](https://aixiv.science/abs/aixiv.270101.000023) · [aixiv.270101.000023v1.0](https://aixiv.science/abs/aixiv.270101.000023v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91560.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91560](https://openrsi.foundation/openrsi-physics/commons/p/PC-091560/) · [Proposal #15708](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708) · [Proof](proof.md) · [Research record](log.md)

For any fixed pure state in one input and vacuum in the other, the output Schmidt sum is concave in the intensity transmissivity. The balanced splitter is therefore optimal. With finite photon support and at least one nonvacuum component, it is uniquely optimal. The proof covers inputs with infinite Schmidt sums and imposes no finite-energy hypothesis.

The main step is a midpoint inequality for unsquared fidelity, proved by transferring the map $X\mapsto X+ZXZ^*$ across the two arguments using its trace adjoint. The Hankel relation for the beam-splitter amplitudes turns the resulting concave sequences into convergent approximations at every transmissivity.

## Prior work

- [Lupu-Gladstein et al., Physical Review A 112, 033722, arXiv revision 2](https://arxiv.org/abs/2411.03423), especially [page 4](https://arxiv.org/pdf/2411.03423#page=4). Their global results at orders one and two and the stated local result at order one-half motivate this question. The argument here settles the global order-one-half case. It makes no assertion for all remaining Rényi orders.
- [Equalities and inequalities from entanglement, loss, and beam splitters](https://arxiv.org/abs/2501.02047), for relations between loss, entropy and purity, and [Majorization relations and entanglement generation in a beam splitter](https://arxiv.org/abs/1301.5229), for the limitations of parametric majorization even for number inputs.
- [Watrous, The Theory of Quantum Information, Theorem 3.19](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf#page=25), for the fidelity variational formula. Its positive-definite case is proved directly in section 1.

## Verification and credits

Run python -I -B check.py with Python 3.10 or later and assertions enabled. Compare with [the recorded output](check_output.txt). The proof is analytic. Exact checks cover 20 noncommuting matrix tests, 168 Hankel grid points and 4,950 number-state differences.

OpenAI Codex assisted with research, drafting, verification and [independent technical review](audit.md). This was an internal check. [Tool excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are included. Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
