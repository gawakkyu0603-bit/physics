# PC-91585 work record

Times are UTC on 2026-12-31. The result concerns the hierarchical uniform matching recursion, with no assertion about the nonhierarchical mirror model.

## Source and scope checks

* Compared [Physics Commons entry 91585](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) with [issue 15763](https://github.com/OpenRSI-Foundation/physics-commons/issues/15763). The accompanying contributions data had no solution record for this identifier. A GitHub issue search by identifier and model name located the proposal. Web searches for the hierarchical mirror mean and marginal dimension returned the following papers. Searches have finite coverage.
* Raphaël Lefevere and Hal Tasaki, [Hierarchical Lorentz Mirror Model, Eq. (10)](https://arxiv.org/pdf/2602.07988#page=3). The drift and variance ratio are their prediction.
* Raphaël Lefevere and Ignacio Madrid, [Large deviations for the hierarchical Lorentz mirror model, p. 6](https://arxiv.org/pdf/2612.17868#page=6) and [Section 4](https://arxiv.org/pdf/2612.17868#page=11). Their size-biased domination and its moment and exponential consequences apply at each finite generation in dimension two. Their geometric-growth argument applies in higher dimensions. The proof here uses their finite-generation estimates, along with the elementary conditional mean decomposition and matching moments, to obtain a quantitative region of positive drift and to prove it is reached for every allowed input.

## Selected activity

* 08:33–08:34. Read the proposal and the original papers, including the comparison of dimensions, the size-biased coupling and fourth-moment calculation. Checked the individual crossing convention and the number of independent input pools.
* 08:34–08:35. Used the pooled imbalance divided by total count to control the loss of mean and fluctuations of the conditional mean. Established explicit numerical constants for the lower tail and second moment of that loss.
* 08:35–08:36. Computed a lower distributional recursion with half-count cap 70 and denominator 1,048,576. A first implementation used a dense NumPy integer matrix of rounded matching tails. The lower mean numerator exceeded 110 times the denominator at generation 1,300. Checked that five applications of the variance-ratio estimate suffice before the positive drift regime.
* 08:36–08:38. Implemented and ran the [standalone verifier](check.py) with unbounded integers using packed digits instead of array matrix products. The two implementations agreed at generations 1, 10, 100, 500, 1,000, 1,200 and 1,300. Rechecked the estimates against the matching count formulas and proved the error bounds of order square root of generation in [the manuscript](proof.md).

Run `python -I -B check.py` with Python 3.9 or newer and compare to [check_output.txt](check_output.txt). The main script uses only the standard library. It checks the lower computation for generation 1,300 and the rational comparisons for the analytical bounds. The calculated means are lower bounds throughout. The subsequent propagation and the asymptotic argument are mathematical deductions.

The independent review found an extra factor of four in a denominator in the first checker. The corrected comparison and a separate implementation both passed. The historical excerpts include the original check and the correction. Use the final check.py for reproduction.
