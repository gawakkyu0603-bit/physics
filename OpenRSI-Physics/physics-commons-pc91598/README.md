# Eventual exact optimality of the equally spaced elastic rim

[aiXiv](https://aixiv.science/abs/aixiv.270102.000017) · [aixiv.270102.000017v1.0](https://aixiv.science/abs/aixiv.270102.000017v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91598.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91598, proposal 15799](https://github.com/OpenRSI-Foundation/physics-commons/issues/15799) · [Proof](proof.md) · [Independent internal review](audit.md) · [Work record and related literature](log.md)

For all sufficiently large budgets the equally spaced coating is the unique maximizer of the critical Bond number up to rotation and null sets. Section 6 also gives the next term in the optimum. No numerical cutoff is claimed.

[Zhang and Cui](https://github.com/DelicateNorman/elastic-rim-bond-threshold/blob/e71e47419cc796f6d733aafbfdca96c0236fd0a6/proof.md) derived a spacing bound and the common leading term, and showed why the rule fails at budget two. The present argument stretches a cell field, corrects for the volume constraint, and then uses the exact regular eigenmode to decide the sign even for vanishingly small deviations.

## Checks

The proof is analytic. The two programs check constants and diagnose the expansion. With CPython 3.13 run the following from this directory.

~~~text
python -I -B check.py
python -I -B diagnostic.py
~~~

The first uses only the standard library. Compare [the exact output](check_output.txt). The second uses NumPy, SciPy and threadpoolctl. Compare [its output](diagnostic_output.txt) allowing for rounding. Its Fourier cutoffs give no certified eigenvalue bounds and the scaled remainder is sensitive to the cutoff.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
