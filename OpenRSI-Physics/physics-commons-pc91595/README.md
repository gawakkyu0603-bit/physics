# Four phases identify the velocity scale of a projected Kepler signal

[aiXiv](https://aixiv.science/abs/aixiv.270102.000015) · [aixiv.270102.000015v1.0](https://aixiv.science/abs/aixiv.270102.000015v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91595.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91595](https://github.com/OpenRSI-Foundation/physics-commons/issues/15785) · [Proof](proof.md) · [Independent internal review](audit.md) · [Work record and references](log.md)

The largest possible count is $q=3$. At any four distinct prescribed phases, two projected Kepler signals with the same positions and the same velocities (with arbitrary constant offsets and nonzero signed velocity scales) have the same velocity scale. This holds for all eccentricities strictly below one.

[Zhang and Cui, #15785](https://github.com/OpenRSI-Foundation/physics-commons/issues/15785) and their [fixed proof](https://github.com/DelicateNorman/kepler-timing-duration-aliases/blob/f4eed690f2417f08f772327aa619070a41ceb3b2/proof.md). Their section 2 gives the matching three-phase example. Sections 3–5 exclude irrational aliases and counts of at least six and supply the infinitesimal variation and cyclic block arguments. The convexity and global four-phase result close the gap.

This concerns the calibrated instantaneous signals with two free baselines in the question. No stability under noise is claimed.

## Reproduction

Run in this directory using CPython 3.13. Python standard library for the exact checks. NumPy and SciPy for the optional search.

~~~text
python -I -B check.py
python -I -B diagnostic.py
~~~

Compare the [check](check_output.txt) and [diagnostic](diagnostic_output.txt) outputs. Exact rational checks include 1,365 derivative tests. An independent internal review also verified the curvature formula at 715 rational quadruples. The analytic argument proves the result. The optional numerical search is exploratory.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
