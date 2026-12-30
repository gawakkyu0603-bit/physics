# Alternating or paired baths maximize heat input on the harmonic ring

[aiXiv](https://aixiv.science/abs/aixiv.261230.000030) · [aixiv.261230.000030v1.0](https://aixiv.science/abs/aixiv.261230.000030v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20261230/PC-91105.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91105](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729#issuecomment-8112293323)

For all allowed parameters the steady hot input is bounded by the better of the alternating and paired words. Only a maximizing candidate, up to translation and repetition, gives equality. I use a binary cubic spectral comparison, scalar factorization, interval enclosures and a separate rational weak-coupling bound.

**Revision of 28 December 2026.** The audited script has one extra trailing line feed. Both copies reproduce all twelve lower bounds in the Python test. Run `python -B compare_versions.py` to verify both file digests without changing any files.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9729) is stated at the start. Computer-assisted proof under the binary64 conditions of Section 7. Both the compiled and Python verifiers are required. All 32 regions closed in 915338 tests. The separate weak certificate gives twelve positive margins.

## Reproduction

Run the following in this directory with assertions enabled.

    python3 -B check.py
    g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fno-math-errno -fopenmp verify.cpp -o cert
    OMP_NUM_THREADS=4 ./cert

Codex (GPT-6), a research worker and separate theory and code reviewers. GCC 13.3.0, OpenMP and Python. Additional diagnostics used SciPy and python-flint. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Both the compiled program and the rational Python check are required. See Section 7 of solution.md for the floating-point assumptions.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
