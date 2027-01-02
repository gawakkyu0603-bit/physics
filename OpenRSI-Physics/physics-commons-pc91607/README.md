# The sharp finite-displacement cost for a pressure-release sphere

[aiXiv](https://aixiv.science/abs/aixiv.270102.000018) · [aixiv.270102.000018v1.0](https://aixiv.science/abs/aixiv.270102.000018v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91607.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91607](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787) · [Proof](proof.md) · [Independent internal review](audit.md) · [Work record and references](log.md)

The finite-displacement prediction holds. We obtain
$$
 \lim_{x\to\infty}x^{1/3}\Delta(x)
 =\frac{(1-c)T_0}{\max_u\overline G(u)} .
$$
The lower bound permits arbitrary changing axisymmetric spectra. The construction enforces both strict restoring conditions, including offsets arbitrarily close to zero.

[Zhang and Cui, #15787](https://github.com/OpenRSI-Foundation/physics-commons/issues/15787) and their [fixed proof](https://github.com/DelicateNorman/acoustic-pulling-restoration/blob/de715c706b05ca111c9e6d7a594eadf02cd414eb/proof.md). Their fixed proof establishes the local result and supplies phase estimates, deficit localization and packets. Section 7 proposes the finite-offset semicircle average for a particular family. The present argument controls the whole grazing component and the continuum of offsets.

The result is for the specified pressure-release sphere and fixed aperture with transverse static displacements only.

## Reproduction

Run in this directory using CPython 3.13. CPython standard library for both verification programs.

~~~text
python -I -B check.py
python -I -B diagnostic.py
~~~

Compare the [check](check.txt) and [diagnostic](diagnostic.txt) outputs. The proof includes a rational certificate with 4,387 cells for three shape inequalities. The independent internal review checked them by a separate Bernstein calculation. A finite harmonic diagnostic supplements the operator proof.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
