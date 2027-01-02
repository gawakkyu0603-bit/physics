# Every fixed overload bounds the length of a run of closed contacts

[aiXiv](https://aixiv.science/abs/aixiv.270102.000013) · [aixiv.270102.000013v1.0](https://aixiv.science/abs/aixiv.270102.000013v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91558.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91558](https://github.com/OpenRSI-Foundation/physics-commons/issues/14429) · [Proof](proof.md) · [Independent technical review](audit.md) · [Research log](log.md)

The uniform run bound treats the dynamics. The comparison of growth rates additionally uses the stated arithmetic hypothesis and the counting results of [Zhang and Cui](https://github.com/DelicateNorman/elastica-contact-choices/blob/8c0013e55400550eabe464cff4ee05ef36588771/proof.md).

## Reproduction

Run python -I -B check.py and python -I -B independent.py using Python 3.10 or later with assertions enabled. The second script is the reviewer's separate implementation. Compare with [check_output.txt](check_output.txt) and [independent_output.txt](independent_output.txt). Two standard-library implementations independently check the constants. The second bounds the corrected frequency derivative between -1.140843 and -1.140842. The argument for every word and overload is analytic.

OpenAI Codex assisted with derivation, drafting and internal review, including detection and correction of the tilt term. Review hashes refer to the drafts before mathematical typesetting for GitHub. Selected exploratory computations and draft excerpts from the original research session plus a work log. The first exploratory drift omits the tilt of the contact normals. The corrected calculation and final proof include it. This is a partial record. See the [tool excerpts](trajectory/session.jsonl) and [scope](trajectory/manifest.json).

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
