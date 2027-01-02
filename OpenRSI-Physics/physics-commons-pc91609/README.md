# A single phase mask attains the full asymptotic receiver optimum

[aiXiv](https://aixiv.science/abs/aixiv.270102.000019) · [aixiv.270102.000019v1.0](https://aixiv.science/abs/aixiv.270102.000019v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91609.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[Proof](proof.md) · [Proof review](audit.md) · [Scope review](scope-review.md) · [Work record and literature](log.md)

Yes. The single-mask and unrestricted asymptotic optima satisfy $P=A$. In fact,
$$
\lim_{N\to\infty} \frac{P_N}{(N+1/2)^3}=A.
$$

[Zhang and Cui, #15812](https://github.com/OpenRSI-Foundation/physics-commons/issues/15812) established the finite slope formulas and the reduction of the unrestricted optimum to a supremum over finite families. Their [fixed proof](https://github.com/DelicateNorman/single-mask-resolution/blob/9cd4e41a24df22b436d5e3ced9897aadac59fc22/proof.md), sections 2–4, gives the starting point and the upper bound $P\le A$. Their strict lower bound $A>0.25207$ thus carries over to $P$.

## Verification

Use CPython 3.14 with NumPy installed. From this directory run

~~~text
python -I -B check.py
~~~

Compare with [the recorded output](check.txt). Two independent internal reviews covered the proof and the measurement conditions. Finite tests compare the simultaneous Fourier magnitudes, measure errors in the grouped frequency cells and check examples of aperture padding. The limiting argument is analytic.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
