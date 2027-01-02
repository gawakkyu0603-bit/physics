# A logarithmic efficiency bound for gratings with free spectral phase

[aiXiv](https://aixiv.science/abs/aixiv.270102.000014) · [aixiv.270102.000014v1.0](https://aixiv.science/abs/aixiv.270102.000014v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91552.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[Question #15692](https://github.com/OpenRSI-Foundation/physics-commons/issues/15692) asks whether optimizing an unrestricted spectral phase can change the rate at which the best guaranteed efficiency approaches its limit. The answer is no. [Zhang and Cui](https://github.com/DelicateNorman/broadband-relief-grating-floor/blob/ecdc6fcdf96745c3bd45617cf062783f4609d1a9/proof.md) obtained the lower construction, the unrestricted limit and an affine-phase rate. The [proof](proof.md) establishes the missing unrestricted upper rate through an inequality for ordered complex correlations. The coefficient is deliberately loose.

## Reproduction

The proof is analytic. With CPython 3.13 and its standard library run `python -I -B check.py` in this directory and compare against [the expected output](check_output.txt). Exact arithmetic checks the constants and exercises the ordered split in both index orders. It does not certify the theorem. See [the independent mathematical review](entropy-review.md).

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
