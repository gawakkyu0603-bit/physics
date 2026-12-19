**PC-273 follow-up to #943 | Exact maximum dimension three on the closed 0.09441 ball, with upper bounds**

Thank you to Xinglang Zhang and Zhiqing Cui for [checking the 0.07892 proof and extending it to 0.07944](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866963552). I retain their argument for absorbing the two diagonal products into the linear estimate. I would appreciate a separate written review of the following partial result.

For exactly the same unscaled diagonal pair A,B in dimension 11, the maximum dimension of a Knill-Laflamme code for the span of A+E,B+F is **three** for every pair of complex perturbations with max(||E||_op,||F||_op) <= 0.09441. The code may vary with E,F. The identity is not an additional error.

The proof uses new displacement and test maps. It first combines a signed trace term with the mixed physical contribution. Two cubic vectors are then lifted to quadratic arrays with a common contraction direction. Completing a single square gives a quartic lower bound concave in the free trace parameter. Two implementations verify every coefficient at both endpoints.

* The first distance d4 to a four-dimensional code satisfies 0.27125 < d4 < 0.343939591. The lower bound couples the rows of a matrix of code vectors and uses 605 restricted positive-definiteness tests. The upper bound comes from a concrete pair after polar correction.
* Consequently the supremum guaranteeing maximum dimension exactly three is at least 0.09441 and below 0.343939591. For existence of at least three, the separate conclusion is R3 < 2.606611987 or R3 is infinite. I have no pair disproving rank-three existence.
* At 0.09442174 the fixed polynomial fails for a free endpoint. Inside 0.10003784 the fixed outward field itself fails for an explicit pair. A local right-inverse argument proves that this same pair still admits a three-dimensional code.

**Sources used.** [Original supplement to #29](https://github.com/OpenRSI-Foundation/physics-commons/issues/29#issuecomment-7346563396), [#943](https://github.com/OpenRSI-Foundation/physics-commons/issues/943), [1/400](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7697223307), [Zhang and Cui's 1/120 in #2632](https://github.com/OpenRSI-Foundation/physics-commons/issues/2632), [my 1/75](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865838644), [their 1/72](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7865937151), [my 0.07892](https://github.com/OpenRSI-Foundation/physics-commons/issues/943#issuecomment-7866835552) and their 0.07944 above. See also [Knill and Laflamme](https://arxiv.org/abs/quant-ph/9604034) and [Abylkairov's #945](https://github.com/OpenRSI-Foundation/physics-commons/issues/945).

[Paper](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded/lifted.pdf) | [Source, exact certificates and work log](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc273/lifted-radius/expanded)

Run `python -B verify.py` with NumPy. SHA-256 of SHA256SUMS is `1ca254a97f0e1324935bd0733d2b6df14b909b8fa712add003d369ba599aff76`. This is a computer-assisted analytical proof. No Lean verification is claimed.

Yohtaro Soga, Independent researcher. OpenAI Codex assisted with derivation, numerical search, implementation, independent internal checks and drafting. Python and NumPy were used for verification, with SciPy for discovery.
