# Nondegenerate outer billiard orbits in a C^{3,9/20} neighborhood of each ellipse

Yohtaro Soga · Independent researcher

## PC-91645

For every ellipse there is a neighborhood in the support-function norm $C^{3,9/20}$ in which **every nonellipse** has an outer billiard orbit without multiplier +1 at its least period. This norm includes the 9/20-Hölder seminorm of the third derivative. An analytic argument reaches exponent 1/2 without the mesh certificate. An integer and rational certificate then gives the exponent 9/20.

This is a deterministic local statement. Reparametrizing normal angle by inverse squared half-width cancels a first-order term. The leading remainder is odd under a half-turn, so pairing adjacent vertices reduces the effect of the transverse displacement uniformly in the chosen period. I test two zeros together, cancelling the second harmonic. It suffices to rule out simultaneous degeneracy. An example with two neighboring high frequencies separates the estimate from the two earlier quantitative hypotheses with the small constants capped as stated in the materials.

The general C² question remains open here. I prove existence of at least one nondegenerate orbit. I make no claim of a pair of different stability types at this regularity, an explicit neighborhood size, or sharpness of 9/20.

## Proof and verification

1. Read [the analytic proof at exponent 1/2](proof.md). Its first four sections give the uniform reduction. The final section converts a simple critical point to the multiplier condition.
2. The [stronger exponent and certificate](lower.md) adapt those estimates to exponent 9/20. In the trigonometric recurrence the second harmonic is initialized by negating the two rounded components of the double angle. This reverses rounding direction at initialization but preserves the absolute component error used in the proof. Subsequent recursions use floors.
3. The [two-frequency example](example.md) compares explicit sufficient estimates, with the earlier constants capped at 1/20.
4. See the [work record](log.md) and the internal reviews of the [primary proof](audit645.md) and [additional results](audit645-extra.md).

Run in Python 3.10 or later, standard library only.

~~~sh
python -I -B check.py
python -I -B grid.py
~~~

Compare [series checks](check-output.txt) and [mesh certificate](grid-output.txt). The main proof uses series bounds. For the stronger exponent the grid certificate checks 3,801 nodes with rational rounding, a bound between nodes and a paired bound for the entire tail. Its upper bound including scale and perturbation is below 0.994, against the required 1. SHA256SUMS records every other file.

## Attribution

[Proposal #15976](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976). [Cao, #16177](https://github.com/OpenRSI-Foundation/physics-commons/issues/16177), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md), proves a generic result in C², a pair of orbits in a C⁵ neighborhood and two quantitative results with rough errors. I use its tangent-polygon action, choice of winding, inversion norms and multiplier test. See also [Chen, #8856](https://github.com/OpenRSI-Foundation/physics-commons/issues/8856) on the tangent-area approach in a related problem.

[Baracco et al., Conjecture 5.14](https://arxiv.org/abs/2612.25586v1) and the issues above. The comparison with [Bialy](https://arxiv.org/abs/2306.12494) concerns rigidity under a foliation assumption.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Work log, two internal reports and a verification extract in trace/session.jsonl (four events, complete=false). The extract records the two script runs, omitting prompts and the full research session.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
