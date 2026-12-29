# No return of pair entanglement in ideal Dicke superradiance

[Supplemented PDF · 29 December 2026](https://gawakkyu0603-bit.github.io/physics/downloads/editions-20261229/PC-90967.pdf) · [Source and verification](supplement-20261229/README.md) · [aiXiv](https://aixiv.science/abs/aixiv.261227.000001) · [aixiv.261227.000001v1.1](https://aixiv.science/abs/aixiv.261227.000001v1.1)

Yohtaro Soga · Independent researcher · [Physics Commons PC-90967](https://openrsi.foundation/openrsi-physics/commons/p/PC-090967/)

For every finite ensemble in the stated model, the pair remains entangled at every later finite time once the witness turns negative. The new result is strict motion of the threshold for all sizes above 32. The proof combines a pure birth representation, analytic comparisons and a finite interval computation.

Read [the proof and citations](proof.md) and [the interval certificate](certificate.md). Earlier work includes [Hartmann](https://arxiv.org/abs/2612.40739), [Zhang and Cui, #8651](https://github.com/OpenRSI-Foundation/physics-commons/issues/8651) and [Qian, #9255](https://github.com/OpenRSI-Foundation/physics-commons/issues/9255). We use their results for small sizes and the equivalence of witness negativity with entanglement. Expert review applies. No official checking program is listed. Our verifier is part of the proof.

## Reproduce

Use Linux or WSL, Python 3.9 or later, GCC with C++17 and Boost.Multiprecision headers. OpenMP is optional. On a single thread omit the OpenMP option. From this folder run

```sh
sha256sum -c SHA256SUMS
g++ -O3 -std=c++17 -fopenmp verify.cpp -o verify
./verify > actual.txt && python3 constants.py >> actual.txt && diff -u verification.txt actual.txt
```

Success gives exit status zero and no differences. All arithmetic used to certify the signs is integer or rational. No input dataset is needed. Read [the work log](log.md), [adversarial checks](audit.md) and the [trace manifest](trace/manifest.json) for provenance. Developmental source snapshots in the trace do not replace the released files.

## Attribution

Text and data © Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code including code excerpts in the trace is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Referenced third-party work remains under its own terms. The proof and implementation were developed with Codex and checked by separate Codex agents. No official acceptance is claimed.
