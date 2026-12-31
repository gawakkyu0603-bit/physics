# Binary steering without postselection in two infinite-dimensional regimes

Yohtaro Soga · Independent researcher

## Results for PC-91621

Let A be the receiver and B the measured system, both nonclassical real Archimedean order-unit spaces. A normalized positive bilinear form and two ordinary binary measurements summing separately to the prescribed unit of B suffice in either case below.

1. A is finite dimensional and some state t of B satisfies t ≥ a p for every state p of B, for a fixed a > 0. There is no dimension bound on B. The receiving-side face or positive-retract extension of Cao also applies.
2. The state space of B is a finite-dimensional nonsimplex polytope. A has arbitrary dimension and the form has rank at most three.

For (1) we construct a constant-width Hilbert space example with a uniform gap between intrinsic and ambient base norms on finite sections. For (2) the least k such that x+d ≤ kH whenever disjoint positives x,d in the receiving dual are both ≤ H is 2 outside lattices and 1 in nonzero lattices.

These are sufficient conditions. Approximate contacts, clustering and a penalized quotient treat (1). The example escapes the sufficient hypotheses of §§6.1–6.3 of the preceding solution, even with a quantitative obstruction for the full signed interval. An order estimate and adjacent facets treat (2) without a face or retract on A. The unrestricted question remains open here.

[Cao #16106](https://github.com/OpenRSI-Foundation/physics-commons/issues/16106) already proves the finite-pair theorem and cases involving a dense measured-unit orbit, central symmetry or suitable faces, retracts and isometric sections. We use Cao's finite kite lemma, crossing identities, contact method and receiving-side transfer. The two polytope proofs establish one result.

[Question #15879](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), [Cao's proof](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md), [Umekawa, Ono and Wen](https://arxiv.org/abs/2612.45218) §4 including Lemma 4.6 and §5, [Aubrun et al.](https://arxiv.org/abs/1911.09663) via Cao.

## Reading order

- [Measured state spaces of bounded asymmetry](proof.md) and [polyhedral measured systems](uniform.md) are the two main arguments.
- [Constant width and rigidity](rigid.md) gives a qualitative gap. [Quantitative appendix](explicit.md) then proves an explicit, nonoptimal value. The obstruction applies to preserving an entire signed interval. It imposes no such requirement on a two-effect experiment.
- [Threshold proof](poly.md) supplies another proof of the polyhedral case. The [earlier receiver argument](receiver.md) supplies background and an intermediate criterion. Its extra proximity hypothesis is unnecessary in the final polyhedral theorem. Reviews and logs referring to earlier drafts document the process. The main arguments above determine the claims.
- [Work log](log.md), [geometry](geometry/log.md), [bounds](quantitative/log.md), [receiver](receiver-log.md), [polytope](poly-log.md) and the review files record internal checks. Alternative examples mentioned in reviews are background only.

## Replay

Use Python 3 with its standard library, assertions enabled. From this directory run

~~~sh
python -I -B check.py
python -I -B geometry/check.py
python -I -B quantitative/check.py
python -I -B interpolation.py
python -I -B polygons.py
python -I -B receiver/check.py
~~~

Compare stdout with the matching files ending in _output.txt. In the receiver subdirectory, references to proof.md in the script and the receiver log mean receiver.md at the root. The identity checks use exact arithmetic. Displayed floating point sizes of margins are illustrative. Six Python checks of finite identities, margins and examples ran successfully. The existence theorems and the uniform gap rely on the proofs. SHA256SUMS lists all other files relative to the archive root.

## Research record and licensing

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. The trace folder contains 64 time-stamped tool events in selected pairs (complete=false). No shareable initial prompt. See log.md for the chronology, scope and corrections.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
