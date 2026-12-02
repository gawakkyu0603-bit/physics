# Dissipation behind a six-color Brownian milestone record

**Yohtaro Soga · Independent researcher.** Partial result for [Physics Commons PC-677](https://openrsi.foundation/openrsi-physics/#commons/p/PC-677).

How many successive passages reveal the direction of time? For any chosen integer of at least three, a six-color detector on a driven Brownian circle first exhibits a forward/reverse discrepancy at exactly that many passages. At shorter depths even the joint passage and residence times agree under reversal. The entire record retains the microscopic entropy-production rate.

For those same short marked data the minimum compatible rate is zero if the comparison class permits a degenerate stationary hidden rotor with time-odd momentum. For complete known-duration itinerary laws the sharp infimum is positive. The assumptions used for these two statements are spelled out in the proof.

- [Theorems, construction, scope and proofs](proof.md)
- [Literature and priority comparison](literature.md) · [Research and reproducibility log](log.md)
- [Program outputs](verification.txt)

All examples require only Python 3.10 or later. Run `python verify.py`, `python fiber_check.py`, and `python independent-block-check.py` from this directory. The proof applies to every integer threshold of at least three. The programs test explicitly constructed finite examples.

The author is credited as solver. OpenAI Codex contributed research, derivation, programming and internal adversarial review. Text and data use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The three Python programs use the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
