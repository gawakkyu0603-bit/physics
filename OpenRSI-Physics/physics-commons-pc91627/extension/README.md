# Almost exponential persistence decay on the critical diamond

Yohtaro Soga · Independent researcher

[Iterate](iterate.md) · [Strength cuts](strength-cuts.md) · [Grid extension](grid-extension.md) · [Proof](proof.md) · [Occupation](occupation.md) · [Cuts](cuts.md) · [Review iterate](review-iterate.md) · [Review iteration2](review-iteration2.md) · [Review strength](review-strength.md) · [Review fast](review-fast.md) · [Audit grid](audit-grid.md) · [Audit occupation](audit-occupation.md) · [Audit cuts](audit-cuts.md) · [Work record](log.md)

For every fixed exponent $0<\beta<1$, the limiting probability of continuous conduction satisfies
$$
q(T)\le C_\beta\exp(-c_\beta T^\beta),\qquad T\ge1 .
$$
With the known lower bound this gives
$$
\lim_{T\to\infty}\frac{\log(-\log q(T))}{\log T}=1.
$$
The constants depend on the exponent.

How close is the decay exponent to one? A conditional estimate permits sparse exceptional subtrees. If too many exceptions occur, they give a new prediction problem at more widely spaced times and with more independent spatial samples. This can be iterated a bounded number of times for each fixed exponent. Separately a low-degree filter gives a finite equivalent with relative error $O(1/\log(2T))$ at a bit cost $\exp(O(T\log^2(2T)))$ times a polynomial in the rational input length.

## Attribution

[Li, proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) gives the loss rate. [Cao, #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) gives existence, monotonicity, an asymptotic equivalent and a predictor bound with exponent about 0.55958. I use that predictor method. The new exponent follows from the iteration. The separate computation uses a different accuracy target from the exponentially small error of #16066. I claim no priority for existence or the availability of a comparison function.

- [Proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), [Cao, Sections 1 to 5](https://github.com/gitchw/physics-commons-contributions/blob/d5ea9c2c3562ea50cbad5199db2ab2ba51c05b67/pc91627/proof.md).
- [Alves et al., Theorem 4.1 and Section 12, Problem 7](https://arxiv.org/abs/2606.11503v1). [Hammond, Mossel and Pete, Corollary 4.1](https://arxiv.org/abs/1111.6618).
- [My initial grid and occupation notes](https://github.com/gawakkyu0603-bit/physics/tree/b325befea22bfc67d765cfcd743b9c4270a12d08/OpenRSI-Physics/physics-commons-pc91627).

## Checks

Python 3.14.11, standard library for check.py.

For the new tail theorem read [iterate.md](iterate.md) with Sections 1 and 2 of [strength-cuts.md](strength-cuts.md). For the finite computation read [grid-extension.md](grid-extension.md) with [proof.md](proof.md). The initial occupation and cut estimates are included as background. Run python -I -B check_extension.py and compare [its output](extension_output.txt) in addition to the original tests below.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). Analytic proof. The accompanying programs include exact checks of gate bounds, finite filter reconstruction and 168 increasing indicator tilts. No large-scale instance of the equivalent was computed.

Whether the logarithmic decay rate is strictly positive remains open here. The exponent cannot be set to one in this proof.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The work record is log.md. See trace/session.jsonl for 14 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
