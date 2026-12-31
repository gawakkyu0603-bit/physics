# Research record for the polyhedral measured case

All times are UTC on 2026-12-31.

* 13:25–13:28. Checked [PC-91621](https://github.com/OpenRSI-Foundation/physics-commons/issues/15879), [Cao's proof for #16106](https://github.com/gitchw/physics-commons-contributions/blob/4dec2cc3984589d2e5ebd0f03fb569eae4a77aa1/pc91621/proof.md) and [Umekawa, Ono and Wen, §4 and §5](https://arxiv.org/pdf/2612.45218). Cao proves the finite-pair result and some infinite cases. The generalized measurements in the original curvature proof can have totals other than the given unit.
* 13:44–13:46. Checked the accompanying disjointness test and its adjacent-facet construction. In the positive map, the obstruction is the sign of the cell opposite two disjoint outputs. Removing a maximal common part from both elements of a pair and minimizing one coefficient of a dominating order inequality yields a strictly positive threshold by UOW Lemma 4.6(i). This removes the proximity restriction on the receiving states. The strict measured-side excess allows the threshold to be used even when its defining infimum is not attained.
* 13:47–13:48. Checked the separate proof of the sharp disjoint-pair constant via uniform interval decomposition. The threshold proof also yields the value two by evaluating at a positive element witnessing the failure of a stronger order inequality. The two proofs agree on the class of finite polyhedral measured systems and arbitrary nonclassical receivers. Both preserve the prescribed measured unit. The unrestricted measured case remains open.

These are analytic arguments. No numerical computation is needed to establish the inequalities.
