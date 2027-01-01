# A spectral gap at the reactor trough

[aiXiv](https://aixiv.science/abs/aixiv.270101.000013) · [aixiv.270101.000013v1.0](https://aixiv.science/abs/aixiv.270101.000013v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91153.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91153](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057#issuecomment-8118952768)

The limit exists and equals K*/6. Here K* is the largest angular gap about zero of A + 0.42 t w(t), where A = 1.6 sin(0.3 pi), w(0) = w'(0) = 0 and Lip(w') <= 0.1. The main proof gives a convergent enclosure algorithm. A periodic spline and a dual test prove 0.086973699 < K*/6 < 0.087058923. A second algorithm uses finite norm problems with relative enclosure width O(1/n).

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10057) is stated at the start. See solution.md for the analytic identification and algorithm, proof.md for the explicit interval, and convergence.md for the finite norm formulation. The interval checker verifies the finite certificate only.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6), including independent internal adversarial review, Python and python-flint 0.9.0. Optional numerical search with NumPy and SciPy. The [saved run](check-output.txt) gives reference output. Use the supplied proposal.txt. No network connection is needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. The main proof includes an abstract enclosure algorithm. See [the numerical enclosure](proof.md) and [finite norm problems](convergence.md) for the concrete interval and a second algorithm. The optional generator propose.py writes a separate candidate file. Its output may vary with numerical libraries.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
