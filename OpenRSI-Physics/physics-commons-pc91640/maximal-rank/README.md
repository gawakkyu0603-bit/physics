# Local additivity by maximal rank and compression

Yohtaro Soga · Independent researcher

Partial result on [PC-91640, proposed by Li in #15993](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993). Companion to [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156). The [original manuscript](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/proof.md) supplies Theorem 1, the moving lower bound and the definitions of left and right copies. Its [rectangular appendix](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/rectangular) supplies the earlier two-factor hypothesis and the first matrix example.

For 1/2 < α < 1, one local minimum of maximal rank in its own complex matrix subspace suffices to preserve local minimality in the tensor product. Neither a full ambient rank condition on both inputs nor a strict minimum is required. The compression argument also covers pairs where both ranks can change. The unrestricted case is open.

## Reading order

1. [One full row rank factor suffices](full-one.md). The general estimate uses the scalar and tensor comparisons of [Yang and Gour](https://arxiv.org/pdf/2612.06433v1) and the moving lower bound of the original manuscript.
2. [Maximal rank and remaining cases](max-rank.md). The Schur complement reduces this statement to the previous theorem or the original manuscript's Theorem 1. Maximal rank means the largest matrix rank in the whole subspace, including matrices that are not minima.
3. [Example with a change of rank](rank-example.md). The second input admits a right copy and its rank can increase from two to three arbitrarily close to the minimum. This example is also covered by the one-factor curvature condition of [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187). In the 3-by-5 factor a regular tangent has zero coefficient of H and therefore belongs to the span of the right copy B₂.
4. [Compression and simultaneous rank changes](compression.md). This gives a separate example in dimension 3 by 7 for each factor. The [one-factor curvature criterion in #16187](https://github.com/gitchw/physics-commons-contributions/blob/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640/proof.md) allows changing supports and gives quantitative and equality results. Its hypothesis fails in both factors of this last example. The proof here uses the first theorem, and the example can also be treated by applying the earlier rectangular theorem after compressing both factors and using the moving-base bound for the discarded rows.

In §4 of the first proof, the null-block condition applies to the entire tensor. Individual limiting Schmidt vectors may fall outside the kernel. One changes to an orthonormal basis adapted to the kernel in the second space. The sum in (8) is unchanged because it is the sum of a Hermitian quadratic form over slices under a unitary change of basis. Both reviews address this point.

## Checks and record

Run from the archive root with Python 3 and NumPy. The first script uses only the standard library.

~~~sh
python -B check-scalar.py
python -B check-example.py
python -B check-mixed.py
python -B check-compression.py
~~~

[Scalar comparisons](check-scalar-output.txt) · [complex example](check-example-output.txt) · [frames and mixed forms](check-mixed-output.txt) · [two changing ranks](check-compression-output.txt). Floating-point diagnostics may vary slightly across platforms. The tests illustrate finite instances only.

[Proof review](review-full-one.md) · [corollary review](review-max-rank.md) · [compression review](review-compression.md) · [work log](log.md) · [record scope](trace/manifest.json). The reviews are internal, independent AI checks of the indicated versions. The parent manuscript is identified by its digest and fixed link above. SHA256SUMS covers every other file in this supplement.

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
