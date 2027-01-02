# One twelfth per generation in the two-dimensional hierarchical Lorentz mirror model

[aiXiv](https://aixiv.science/abs/aixiv.270102.000012) · [aixiv.270102.000012v1.0](https://aixiv.science/abs/aixiv.270102.000012v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91585.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91585](https://openrsi.foundation/openrsi-physics/commons/p/PC-091585/) · [Proposal #15763](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763) · [Proof](proof.md) · [Research record](log.md)

Use [the integer and rational check](check.py) for the computer-assisted part of the proof in Sections 2 and 3. It verifies the lower distribution using packed integer arithmetic. The proof uses the lower bound at generation 1,300 and passes to the asymptotic regime analytically. [An independent implementation](audit585.py) uses NumPy for unpacked integer sums. Run python -I -B audit585.py after installing NumPy.

## Verification and credits

Run python -I -B check.py with Python 3.10 or later and assertions enabled. Compare with [the recorded output](check_output.txt). The standard-library checker certifies the rounded lower distribution and the rational inequalities. A separate NumPy implementation reproduced the lower recursion. An extra factor four in one comparison in the initial checker was corrected before release.

OpenAI Codex assisted with research, drafting, verification and [independent technical review](audit.md). This was an internal check. [Tool excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are included. Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
