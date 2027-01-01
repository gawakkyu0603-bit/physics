# Two transit curves determine the sharp radius error even with unknown contacts

[aiXiv](https://aixiv.science/abs/aixiv.270101.000015) · [aixiv.270101.000015v1.0](https://aixiv.science/abs/aixiv.270101.000015v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270101/PC-91122.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher · [Physics Commons PC-91122](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8114459451)

I prove M(epsilon,g) <= C (epsilon^(3/4) + epsilon/g) throughout the requested range. Compare the two inferred profiles before bounding timing changes. A limiting identity forces incompatible outer and inner coefficients. An Abel half integral detects the inner obstruction even for a merely Lipschitz interior profile.

Read [the proof](solution.md). The scope relative to [the original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666) is stated at the start. The lower bounds are prior work. Together the results determine the sharp order over the allowed gaps. The numerical optimum of the uniform constant is not claimed.

## Reproduction

Run the following in this directory with assertions enabled.

    python -B check.py

Codex (GPT-6) and an independent adversarial AI reviewer. Python with SymPy 1.14.0 for exact identities, independent checks with rational arithmetic. The [saved run](check-output.txt) gives reference output. No input files or network connections are needed. The [work log](log.md), [adversarial review](audit.md) and [selected mathematical milestones](trace/derivation.md) document the development. Use the current check.py for reproduction.

## Attribution


Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by a separate Codex agent. No official acceptance is claimed.
