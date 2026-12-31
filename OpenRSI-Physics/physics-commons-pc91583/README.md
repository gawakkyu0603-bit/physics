# Maximal Gaussian orbits for equally spaced Fock phases in every mode count

Yohtaro Soga · Independent researcher

[PC-91583](https://openrsi.foundation/openrsi-physics/commons/p/PC-091583/) · [Proposal #15755](https://github.com/OpenRSI-Foundation/physics-commons/issues/15755)

The specified state has no nonzero infinitesimal Gaussian stabilizer in the ket convention, including global phase. The proof works at every mode count. It uses a strict matrix norm inequality to show that the one-photon and two-photon coefficients together force every column of the passive generator to vanish.

## Reading the argument

- [Sections 1 and 2](proof.md) answer PC-91583. The [prior paper by Mamon](https://arxiv.org/pdf/2506.07995v5#page=46) establishes generic maximality and gives a different witness.
- Section 3 applies the proof to the state in (J29) for all four groups of Conjecture J1. That state only uses up to two photons even for a larger cutoff.
- Section 4 proves a separate statement for lexicographic support through every degree up to a prescribed cutoff. The argument never truncates the output of a generator.

## Checks and provenance

Run python -B check.py with Python 3.9 or later. Compare the output with [the saved table](check_output.txt). The [work log](log.md) explains why a rank computed by this method suffices. The [independent technical review](audit.md) includes two further checks in Python. The proof for arbitrary mode count does not rely on the finite computations.

OpenAI Codex assisted the proof, writing, verification and separate adversarial review. [Selected input and output excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are an incomplete record. The work log summarizes the derivation.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
