# Beyond the leading ice-line resolution law

Yohtaro Soga · Independent researcher · [Physics Commons PC-91145](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150#issuecomment-8118407848)

Put L = log(1/d), let y > 1/2 solve exp(-2y) = (3/2)d^2(y-1/2) and put B = 1/(3 pi d^3 y^2). The cluster set of (1-M(d)/B)/(dL)^(2/3) is exactly [0,(3/sqrt(2))^(2/3)]. In particular the relative correction to the leading law begins with (log L + log(3/2))/L. B gives all inverse-logarithmic orders. For d uniform on [delta,2 delta] as delta tends to zero, (B-M(d))/B^(3/5) has a limiting distribution given by a planar affine lattice hitting probability. I give an exact small-loss formula and the first two terms at large losses.

Read [the uniform estimate](solution.md), [the typical loss](typical.md) and [the two tails](tails.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10150) is stated at the start. The leading limit was already reported in #10638. I request assessment of the additional results. The three proofs are in solution.md, typical.md and tails.md. Randomness in the distribution theorem comes from sampling d. No convergence rate to that law is claimed.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py
    python -B typical.py
    python -B tails.py
    python -B independent.py

Codex (GPT-6) and independent internal review. Python with assertions enabled. The optional independent.py uses NumPy, SciPy >= 1.15 and python-flint 0.9.0. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Run the four scripts in the order shown. The rational enclosure in tails.py is exact. Floating outputs can vary slightly.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
