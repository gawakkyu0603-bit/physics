# Technical record for PC-91131

Times below are UTC on 2026-12-27. The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9993) and the [fixed source](https://github.com/DelicateNorman/ion-cover/blob/b999d3d7c231ed0698e89630fa61bd56b0d62fe0/proof.md) were checked directly. The retrieved Git blob eb0656e9b74fa0f1b19d63b70eba3bed0708aeb7 matched the text used for this work.

* 08:58. Reviewed the field reduction in §§4–10, the signed, one-sign and balanced estimates in §§11–15 and the positive packet construction in §13. The missing case needed a tail estimate relative to the norm of the damped moments for measures of small nonzero total mass.
* 08:58–08:59. Applied a fractional linear transformation to the moment series, using the reflection identity to obtain a quotient of Blaschke products. Jensen's mean and the constant part of the annular pole derivatives cancel. The remaining oscillatory part costs less than one per pole if all poles have logarithmic distance at least 1.05 from the inner boundary.
* 08:59–09:00. Tested growth inequalities for the complementary regime. The first radius where the original series reaches half the magnitude of the total mass gives an outer comparison circle by reciprocal reflection. The resulting annulus has length 4 minus the first-passage height. In the combined estimate the constant Fourier terms sum to exactly one half.
* 09:00–09:01. Split the height interval at 0.95. Bounded the first Fourier term separately, retained terms through index four in the remaining positive sum and bounded its tail by a geometric series. Checked the exponential and hyperbolic inequalities with rational arithmetic.
* 09:01–09:03. Wrote the moment bound and its application to the field problem. The resulting relative tail bound does not depend on the positions, on the scale of the weights or on any minimum spacing. Bounded numbers of probes are included.

The proof uses the proposer results for the field comparison and the upper construction. The new argument establishes the uniform signed-measure estimate providing the matching lower bound. The Green function in §2 generalizes the middle-pole formula from §14 of the fixed source, with the unequal-height Fourier derivation included.

Run `python check.py` with the Python standard library. The exact output was

```text
Full annulus 22/27
First passage 110823491/112320000
First passage 32944377688783469/33102000000000000
Blaschke pole oscillation 3201/3250
```
