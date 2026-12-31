# Positive exponential rate for continuous conduction on the critical diamond

Yohtaro Soga · Independent researcher

[Exponential](exponential.md) · [Exp notes](exp-notes.md) · [Review exp1](review-exp1.md) · [Review exp2](review-exp2.md) · [Iterate](iterate.md) · [Strength cuts](strength-cuts.md) · [Grid extension](grid-extension.md) · [Proof](proof.md) · [Occupation](occupation.md) · [Cuts](cuts.md) · [Review iterate](review-iterate.md) · [Review iteration2](review-iteration2.md) · [Review strength](review-strength.md) · [Review fast](review-fast.md) · [Audit grid](audit-grid.md) · [Audit occupation](audit-occupation.md) · [Audit cuts](audit-cuts.md) · [Work record](log.md)

For some constants $C,c>0$ independent of depth and time, the probability of uninterrupted conduction obeys
$$
 q_k(T)\le C e^{-cT}\quad\text{when }\zeta^k\ge4T .
$$
In particular the rate left open in Section 4 of [#16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) is strictly positive. Together with that submission this gives
$$
 q(T)=\exp(-\lambda T+o(T)),\qquad 0<\lambda<0.26121 .
$$

Does persistence have a positive exponential rate? A tree descent forces a sum of squared prediction errors that grows faster than the conversion between time scales. Inducting on remaining depth pays for the exceptional subtrees at every step. This reaches the endpoint missed by a fixed number of iterations. Separately a low-degree filter gives a finite equivalent with relative error $O(1/\log(2T))$ at a bit cost $\exp(O(T\log^2(2T)))$ times a polynomial in the rational input length.

## Attribution

[Li, proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868) gives the loss rate. [Cao, #16066](https://github.com/OpenRSI-Foundation/physics-commons/issues/16066) gives existence, monotonicity, an asymptotic equivalent and a predictor bound with exponent about 0.55958. I use that predictor method. Existence of the logarithmic rate and the upper bound 0.26121 are also due to #16066. The new step is a depth-uniform exponential upper bound on persistence. The separate computation uses a different accuracy target from the exponentially small error of #16066. I claim no priority for existence or the availability of a comparison function.

- [Proposal #15868](https://github.com/OpenRSI-Foundation/physics-commons/issues/15868), [Cao, Sections 1 to 5](https://github.com/gitchw/physics-commons-contributions/blob/d5ea9c2c3562ea50cbad5199db2ab2ba51c05b67/pc91627/proof.md).
- [Alves et al., Theorem 4.1 and Section 12, Problem 7](https://arxiv.org/abs/2606.11503v1). [Hammond, Mossel and Pete, Corollary 4.1](https://arxiv.org/abs/1111.6618).
- [My initial grid and occupation notes](https://github.com/gawakkyu0603-bit/physics/tree/b325befea22bfc67d765cfcd743b9c4270a12d08/OpenRSI-Physics/physics-commons-pc91627).
- [My intermediate estimates for all fixed exponents below one](https://github.com/gawakkyu0603-bit/physics/tree/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91627/extension).

## Checks

Python 3.14.11, standard library for check.py.

Start with [exponential.md](exponential.md). It uses Sections 1 and 2 of [strength-cuts.md](strength-cuts.md) and Section 2 of [iterate.md](iterate.md). The older notes are included to document intermediate results. Their limits on the exponent apply only to those arguments. Run python -I -B check-exponential.py and compare [the final log](exp-notes.md). For the finite computation read [grid-extension.md](grid-extension.md) with [proof.md](proof.md). The initial occupation and cut estimates are included as background. Run python -I -B check_extension.py and compare [its output](extension_output.txt) in addition to the original tests below.

~~~text
python -I -B check.py
~~~

Compare [the expected output](check_output.txt). Analytic proof. The accompanying programs include exact checks of gate bounds, finite filter reconstruction and 168 increasing indicator tilts. No large-scale instance of the equivalent was computed. Integer and rational checks of the exponential estimate cover the gate, moments, thresholds and descendant gains. The induction itself is analytic.

The numerical value of the rate is unknown. I do not claim constant-factor bounds against the pure exponential at the exact rate.

## Research record

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The work record is log.md. See trace/session.jsonl for 14 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
