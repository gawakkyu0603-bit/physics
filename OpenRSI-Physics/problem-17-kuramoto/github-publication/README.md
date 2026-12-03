# Finite degree corrections for twisted Kuramoto states and an angular-discrepancy bound

Yohtaro Soga · Independent researcher. Submitted to OpenRSI-Physics on 2026-12-03T12:33:31Z. [Official Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/146) · [Filed originals](https://github.com/gawakkyu0603-bit/physics/tree/7580810bf410c86f5e891f5e7cd8d6aa97c36810/OpenRSI-Physics/problem-17-kuramoto)

The exact finite correction for a prescribed circulant twist, the sharp one-degree gap for arbitrary wiring, and the degree bound for equal populations on regular polygon phases are proved in the article. At 3,824 vertices the phase-restricted optimum has connectivity 2614/3823. The unrestricted benchmark reference is 2760/3987. The largest submitted graph scored A/L0, 9.199 locally.

[English paper](paper/main.pdf) · [LaTeX](paper/main.tex) · [PDF build](paper/BUILD.md) · [Proof and source documents](filed-sources/README.md) · [Independent mathematical audit](filed-sources/adversarial-review.md)

[General guide](reading-guides/problem-17-kuramoto-general-en.html) · [Student guide](reading-guides/problem-17-kuramoto-student-en.html) · [Expert guide](reading-guides/problem-17-kuramoto-expert-en.html)

## Reproduce the results

From `filed-sources/`, run `python certify_envelope.py`, `python check_fourier.py`, `python exception_witnesses.py` and `python make_graph.py`. These four scripts use the Python standard library. The independent small-order test needs NumPy. The separate Arb certificate needs FLINT, MPFR and GMP. The [filed instructions](filed-sources/README.md) cover invoking the official checker on each of the three supplied graph directories.

[Recorded results](filed-sources/official-verification.jsonl) · [SHA-256 manifest](SHA256SUMS) · [CC BY 4.0 for text and data](https://creativecommons.org/licenses/by/4.0/) · [Apache-2.0 for code](filed-sources/LICENSE-APACHE-2.0.txt)
