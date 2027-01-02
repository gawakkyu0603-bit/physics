# Mean separation time for asymmetric superdiffusive elephant walks

[aiXiv](https://aixiv.science/abs/aixiv.270102.000010) · [aixiv.270102.000010v1.0](https://aixiv.science/abs/aixiv.270102.000010v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91567.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[PC-91567](https://openrsi.foundation/openrsi-physics/commons/p/PC-091567/) · [Proposal #15710](https://github.com/OpenRSI-Foundation/physics-commons/issues/15710) · [Proof](proof.md) · [Research record](log.md)

For fixed unequal $0<\alpha_1,\alpha_2<1$ with $\beta=\sqrt{\alpha_1\alpha_2}>1/2$, the mean first separation time satisfies $\mathbb E\sigma_c\asymp c^{3-2\beta}$. The constants may depend on the parameters.

The point-mass estimate in section 2 is obtained by comparison in the two-dimensional forward recursion. Sections 3–4 control central arrivals and earlier exits. Section 5 gives a uniform block estimate after time $c^2$. This resolves the order of the mean without assuming a joint local limit theorem. A sharp limiting prefactor is outside the result.

## Checks

Run `python -I -B check.py` with Python 3.10 or newer and assertions enabled. The [script](check.py) uses only the standard library. It checks the forward transfer moments, conditional drifts, stable variance recursion, residual coefficient and the exact finite survival benchmarks from the question. It also checks symmetry under exchange of the parameters by propagating integer path weights. Only the last three displayed probability pairs in the [recorded output](check_output.txt) are rounded. The proof uses none of these sample calculations.

## Scope of earlier results

- [Mohamed, v1, open question 8.5, pages 31–32](https://arxiv.org/pdf/2612.09061v1#page=31) discusses the conditional upper bound and the missing lower estimate. The statements about the companion note are taken from that discussion.
- [Aguech, Shibata and Shirai, v1, pages 2–3](https://arxiv.org/pdf/2609.39455v1#page=2) give the update convention and describe their diffusive-regime results, including cancellation of the growing mode in the equal-parameter case. The unequal case here retains that mode.

## Verification and credits

Run python -I -B check.py with Python 3.10 or later and assertions enabled. Compare with [the recorded output](check_output.txt). Analytic proof. Finite checks include 3,705 forward moment and drift cases and exact survival probabilities at the three specified times.

OpenAI Codex assisted with research, drafting, verification and [independent technical review](audit.md). This was an internal check. [Tool excerpts](trajectory/session.jsonl) and their [scope](trajectory/manifest.json) are included. Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
