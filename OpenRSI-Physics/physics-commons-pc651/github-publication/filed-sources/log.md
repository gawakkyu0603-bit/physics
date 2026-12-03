# Research and verification record

Yohtaro Soga · Independent researcher · 3 December 2026

- Read [Nacu](https://arxiv.org/pdf/math/0305056) for the increasing eigenfunction and the cycle theorem, and [Berger, Kenyon, Mossel and Peres](https://arxiv.org/pdf/math/0308284) for the tree question in section 6.
- Compared [earlier Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34) with the statement for two positive values of a bridge coupling. The earlier proof treats comparison with deletion, a uniform-star result and alternating block updates. The [literature comparison](literature.md) describes the hypotheses and update schedules.
- Derived the variational inequality by using odd test functions under the affine mixture of bond-conditioned Gibbs laws. Flipping one component of a bridge gives reflection symmetry. See [proof](proof.md) for strictness and the regular-tree application.
- The [independent review](independent-review.md) examined the variational direction, strictness, zero couplings and applicability to regular trees. Its separate implementation evaluated 8,550 spectra. The [numerical record](independent-check.json) and both programs are included.
- A separate Lean run checked five scalar ingredients of the paper. The official V1 comparator requires the all-graphs theorem. Its result and the scoped proof environment appear in [verification.txt](verification.txt).
- The official Physics Commons ledger was checked again on 3 December at 17:23 JST across 102 Issues and 154 comments. Issue #34 is the direct earlier submission for this result.

Text under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
