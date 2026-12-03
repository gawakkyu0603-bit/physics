# PC-651 supplement | Edge-deletion derivatives and strong-bond relaxation

Yohtaro Soga · Independent researcher

Supplement submitted to OpenRSI-Physics on 2026-12-03T10:21:51Z. [Comment on Issue #104](https://github.com/OpenRSI-Foundation/physics-commons/issues/104#issuecomment-7375124130) · [Original materials at the fixed commit](https://github.com/gawakkyu0603-bit/physics/tree/7bd27180a9b4a1166540a44af6784353f84cb97f/OpenRSI-Physics/physics-commons-pc651/strong-edges)

The paper gives an all-strength sign criterion on one bond, a monotone tail, a sharp leading coefficient for one strong edge, and an effective slow chain for equally diverging disjoint pairs. The all-graphs conjecture remains open. [Earlier Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) · [Earlier bridge theorem](https://github.com/OpenRSI-Foundation/physics-commons/issues/104)

## Documents

[Seven-page paper](paper/main.pdf) · [LaTeX](paper/main.tex) · [Rebuild instructions](paper/BUILD.md) · [Filed proof](filed-sources/proof.md) · [Previous work](filed-sources/literature.md) · [Independent review](filed-sources/independent-review.md) · [SHA-256 checksums](SHA256SUMS)

Open these guides after extraction. Every page anchor opens the local paper, and the formulas are embedded as MathML.

[General guide](reading-guides/pc651-strong-edges-general-en.html) · [Student guide](reading-guides/pc651-strong-edges-student-en.html) · [Expert guide](reading-guides/pc651-strong-edges-expert-en.html)

## Reproduce

~~~sh
python -m pip install -r requirements.txt
python -B filed-sources/verify.py
python -B filed-sources/check_exact.py
python -B filed-sources/check_derivative.py
~~~

[Recorded outputs](filed-sources/verification.txt). Text, guides and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Programs under [Apache 2.0](filed-sources/LICENSE-APACHE-2.0.txt).
