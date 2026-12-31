# Ellipse rigidity via the tangent slope and disk rigidity on rational lemniscates

Yohtaro Soga · Independent researcher

## PC-91642

Under the assumptions of PC-91642 I prove the following sufficient conditions separately, with no transitivity condition on the sheets.

1. If the irreducible projective plane curve carrying the boundary is smooth over the complex numbers, the patch is an ellipse, allowing a disk. This includes curves passing through the isotropic points at infinity.
2. The same conclusion holds for singular models avoiding both isotropic points if every affine branch is immersed. Intersections of smooth branches and singularities at infinity are allowed.
3. If any nonconstant rational function maps the boundary into a circle or a line on the Riemann sphere, the patch is a disk. This includes every level |R(z)| = r, 0 < r < infinity, even when infinity belongs to that level or other components are present. The hypothesis is equivalent to the two coordinate fields on the normalization having a nonconstant element in common.

The general algebraic-boundary conjecture remains open here. Smoothness of the real oval does not guarantee a smooth complex plane model. The rational-level argument alone has no conclusion when the two coordinate fields intersect only in the constants.

## Reading order

The first two results use a bound on the degree of the meromorphic slope dw/dz on the normalization, with z = x + iy and w = x − iy. A finite cover suffices even if the Cauchy integral has infinitely many continuations, by subtracting a nonzero loop change. Equality with two ends requires a separate inverse-branch argument. For the third result, continue the inverse branches of both coordinates over a common parameter. Each boundary crossing exchanges two Cauchy residues and reverses their signs. At a crossing of two pole labels the resulting residue would have to be both nonzero real and purely imaginary. This excludes the obstruction at infinity. The materials also give a separate proof for levels away from infinity and a residue test for curves that pass both slope inequalities.

- [Slope obstruction](proof.md), [its two-point equality case](equality.md) and [a family with an invariant partition of the sheets](example.md).
- [All rational levels and the common-field criterion](all-levels.md). This proof is independent of the following three files and includes the case when infinity lies on the same level. See the [work record](levels-log.md), [first review](audit-all-levels.md) and [second review of both versions](audit-levels.md). The final version also lists both images of infinity among the finitely many values avoided by the path.
- [Exterior test and polynomial levels](exterior.md), [propagation of limits](limits.md), then [completion for rational levels away from the value at infinity](rational.md). The last file removes the integer-ratio exception in the middle file.
- [Residue obstruction](residue.md) and examples. This part uses the notation of the exterior and slope tests.
- [Work record](log.md) and [additional residue calculations](residue-log.md). Internal reviews of [the slope proof](audit-b.md), [the equality argument](audit-equality.md), [both and the example](audit642.md), [the exterior lift](audit-exterior.md), [the limit test](audit-limits.md), [the rational case](audit-rational.md) and [the residue test](audit-residue.md).

## Prior results

[Proposal #15978](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978). [Cao, #16181](https://github.com/OpenRSI-Foundation/physics-commons/issues/16181), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md), supplies the collar identity, signed Cauchy jumps, the extreme sheet-count results and rigidity under high transitivity. I use those ingredients, including the zero-pole interior case in the separate proof for levels away from infinity. The sign-paired quartic left outside the discriminant test in its Section 7 is covered here, as are higher-degree and singular examples.

[Hmidi, Sections 4.3 and 4.4](https://arxiv.org/abs/2609.07895v1) for the question and the finite Laurent result, [Gómez-Serrano, Park, Shi and Yao, Theorem 2.2](https://arxiv.org/pdf/1908.01722#page=9) for the angular-speed restriction, and [Pakovich, Roytvarf and Yomdin](https://arxiv.org/abs/math/0312353) for continuation of Cauchy integrals. See also the two issues above.

## Reproduction

Run with Python 3.10 or later, standard library only.

~~~sh
python -I -B check.py
python -I -B check-limits.py
python -I -B check-residue.py
python -I -B check-levels.py
~~~

Compare [slope output](check-output.txt), [local comparisons](check-limits-output.txt), [residue output](check-residue-output.txt) and [crossing tests](check-levels-output.txt). Four finite checks cover degree estimates, local orders, residue and unit-circle identities, reflected Laurent series and signed crossing rules. The general statements are analytic. SHA256SUMS records every other file.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Work records, internal audits and a verification extract in trace/session.jsonl (eight events, complete=false). The extract covers four script runs only. It omits the original prompt and full research session.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
