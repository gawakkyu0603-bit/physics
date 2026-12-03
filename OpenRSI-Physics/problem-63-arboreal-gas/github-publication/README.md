# Sharp Rayleigh-difference bounds for weighted wheel forests

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics on 2026-12-03T13:08:33Z. [Official Issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/150) · [Filed original materials](https://github.com/gawakkyu0603-bit/physics/tree/757335fc32764ff74a161f3a39756580a4cacdbb/OpenRSI-Physics/problem-63-arboreal-gas)

A wheel consists of an outer cycle and a hub joined to every peripheral vertex. We give sharp conditional lower bounds for the three kinds of edge pairs and determine exactly which Rayleigh differences have nonnegative coefficients. Weighting the otherwise forbidden full-rim configuration by a multiplier gives a sharp interval [0,1] for negative covariance at every positive arrangement of weights. The official control on an ordinary wheel locally earned A/L0, score 0. The full frontier question remains open.

[Paper PDF](paper/main.pdf) · [LaTeX](paper/main.tex) · [PDF build](paper/BUILD.md)

[General guide](reading-guides/problem-63-arboreal-gas-general-en.html) · [STEM guide](reading-guides/problem-63-arboreal-gas-student-en.html) · [Specialist guide](reading-guides/problem-63-arboreal-gas-expert-en.html)

## Reproduce the bounds and coefficient classification

From the extracted archive root use Python 3.10 or newer with assertions enabled and SymPy installed.

~~~sh
cd filed-sources
python -B check_wheels.py
python -B symbolic_checks.py
python -B check_control.py
python -B independent-review/verify.py
python -B independent-review/verify_classification.py
~~~

[Proof](filed-sources/weighted-wheel.md) · [Official checker instructions](filed-sources/README.md) · [Independent scientific audit](filed-sources/independent-review/independent-assessment.md) · [File hashes](SHA256SUMS)

Text and original data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
