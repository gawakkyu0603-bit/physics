# PC-652 | Mixing-time comparison on Ising star forests

Yohtaro Soga · Independent researcher

Submitted to OpenRSI-Physics, Physics Commons PC-652, on 3 December 2026 at 09:35:30 UTC. [Official Issue #127](https://github.com/OpenRSI-Foundation/physics-commons/issues/127) · [Primary materials at their fixed revision](https://github.com/gawakkyu0603-bit/physics/tree/09ebaaebdb5c52b079ff5ece39afe3141fd5d977/OpenRSI-Physics/physics-commons-pc652)

The worst-case total-variation mixing time of every fixed systematic sweep on a finite zero-field ferromagnetic star forest, counted in single-site updates, is at most eight times that for random site updates. The number, sizes and couplings of the components and the scan order are unrestricted. Eight is an upper bound. The related [Issue #36](https://github.com/OpenRSI-Foundation/physics-commons/issues/36) gave a constant below 10.66 for one heterogeneous star and reported a negative resolution of the unrestricted question. For identical fixed stars, the manuscript identifies the limiting ratio of the two clocks and applies the established Lubetzky–Sly product profile to the exact one-star density.

## Contents

- [Paper](paper/main.pdf), [typesetting source](paper/main.tex) and [build instructions](paper/BUILD.md).
- [Filed proof](filed-sources/proof.md), [prior literature](filed-sources/literature.md), [independent review](filed-sources/independent-review.md) and [work log](filed-sources/log.md).
- [General](reading-guides/pc652-general-en.html), [student](reading-guides/pc652-student-en.html) and [expert](reading-guides/pc652-expert-en.html) reading guides. Open them locally after extraction; their page references point to the included paper and their equations are embedded as MathML.
- [Public filing record](submission-record.json) and [SHA-256 manifest](SHA256SUMS).

## Reproduce the finite calculations

In the extracted archive root, run:

~~~sh
python -m pip install -r requirements.txt
python filed-sources/verify_star_forest.py
python filed-sources/verify_discrete.py
~~~

Compare both outputs with [the verification record](filed-sources/verification.txt). The first program constructs small transition matrices and checks the exact one-star density. The independent discrete calculation checks 120 sweep matrices in 30 local orders, 23 fixed-step laws, the integer lower bounds, and the rounding inequalities. Floating-point residuals can depend on numerical libraries. The official Lean target requires an affirmative all-graphs proof. A local run of the original comparator on the analytical materials returned valid=false at its missing-Solution.lean check, with no score.

The paper, data and guides are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python programs use the [Apache License 2.0](filed-sources/LICENSE-APACHE-2.0.txt). OpenAI Codex assisted with mathematical research, drafting, programming, source checking and independent adversarial review.
