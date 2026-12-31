# The full phase profile of the hidden zonal shear

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Certificate](certificate.md) · [Recovery review](audit-recovery.md) · [Extrema review](audit-extrema.md) · [Work record](log.md)

The normalized hidden shear has a continuous limiting profile in the log-error phase. It has exactly one maximum and one minimum per period and is strictly monotone on the two arcs between them. The ratio of the lower limit to the upper one lies in $[0.815220057339,0.815220057340]$. In (1), with $\delta=d_0 e^x e_N$, the minimizing phase $x_c/\Lambda$ modulo one lies in $[0.431675142549,0.431675142550]$. Measured downwards from $d_0$ as in Section 2 of certificate.md, the distance in periods is $[0.568324857450,0.568324857451]$. The same profile holds when the second channel must vanish exactly.

What are the lower limit and the intermediate values after nonconvergence is known? A high Laurent mode fills an outer norm deficit in the recovery argument. A meromorphic multiplier gives the extremizers for the limiting annulus problem. Its Green function at the critical point determines the depth and location of the minimum.

## Attribution

[gitchw, #15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974) answered the original question negatively, determined the upper limit and proved strict separation at a second phase. I use the compactness, boundary estimates and finite polynomial inverse of that proof. [Zhang and Cui, #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798) supplied the physical model, spectral inversion and scale. This submission concerns the full phase dependence and the lower limit.

- [Zhang and Cui, #15798](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798), [model](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral estimates](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md).
- [gitchw, #15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md), especially Sections 3 through 7.
- [Akopyan, 2020, abstract](https://www.mathnet.ru/eng/timm1764), background on two-boundary extremal inequalities.

## Verification

Python 3.14.11 for the certificate, with SciPy and NumPy for independent floating-point diagnostics. Run the following from this directory.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). The standard-library interval program encloses the ratio and minimizing phase. A separate quadrature gave a ratio of about 0.81522005733927. Two internal reviews examined recovery and the extremum calculation separately.

This extends a solved question. The limiting profile is specific to this model and normalization. The numerical checks supplement the proof.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. See log.md and the redacted selection of research and verification tools in trace/session.jsonl. The scope and omissions are in trace/manifest.json.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
