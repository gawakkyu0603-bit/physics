# Reproduction and verification

**Yohtaro Soga · 2 December 2026 · PC-306**

## Direct numerical checks

The [Stinespring calculation](check_bounds.py) forms actual Bob and environment states by two different partial traces. It measures the kernel projections by eigendecomposition. The test covers 96 seeded pure or mixed pairs and five erasure probabilities per pair, for 480 observations at one to four uses. All three analytical inequalities held within $4\times10^{-16}$ of nonnegative slack. Forty additional tests using opposite repeated words verified equality in the sharp coefficient within $2\times10^{-16}$. The programmed absolute test tolerance was $2\times10^{-10}$. The theorem bounds all finite lengths; floating-point checks cover only these finite cases. [Run transcript](verification.txt)

The [purification search](probe.py) tested 200 seeded mixed, rank-two signal states at five phase noises, giving 1,000 evaluations at $q=g(p)+10^{-4}$. The [perturbation search](rare_direction.py) took 174 sparse pure anchors over lengths two through five and five phase noises at $q=g(p)+10^{-3}$. At each of the 870 settings it computed the largest logarithmic coefficient over every vector perpendicular to the anchor by a Hermitian eigenproblem. At the best pair for each length and phase noise it then computed finite-amplitude coherent information at mixing weights $10^{-3},10^{-5},10^{-7}$. None of these searches found positive coherent information in the gap. Values of order $10^{-16}$ from the finite-amplitude scan are within roundoff. [All sampled maxima](verification.txt)

The scripts were rerun with Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. Printed figures may vary slightly across BLAS implementations.

## Registered physical checker

Using an authorized local copy of the fixed checker at task source revision `d7cc5a3a65a28bb5ae9d34a018a42f370c3436a9`, we ran the registered PC-306 verifier on WSL Ubuntu 24.04. It evaluated three integer-amplitude inputs at $p=1/4$. Ordered as the binary words 00, 01, 10, 11, the purification rows are $(1000,0,i,0)$ and $(0,0,0,40)$, with normalization supplied by the state definition.

| Input | $q$ | Independent $I_c$ in bits/block | Official milestone | Record improvement |
|---|---:|---:|---|---|
| control | 0.13 | +0.000416899618859 | valid, A/L1, objective −0.07 | false |
| at_gap | 0.2 | −0.0000888415395332 | invalid, A/L0 | false |
| inside_gap | 0.201 | −0.0000972165227733 | invalid, A/L0 | false |

Here $g(1/4)=0.2$. The root-level [witness.json](witness.json) is the known positive control. Passing the complete submission directory to the unmodified verifier gives A/L1 for this point outside the gap. L0 means the verifier did not certify positivity. It gives no upper bound on capacity and does not certify a negative coherent information. [Unedited checker responses](verification.txt)

To recreate the three inputs run `python probe.py --witness-root examples`, then pass each directory to an authorized installation of the official checker, for example `python3 /path/to/tests/verifier/check.py examples/control`. The regenerated files matched the checked originals byte for byte. Their SHA-256 values are

~~~text
control     4731dd2c4ed146580ef73a854a34434c9f15223a50e6128f7531a881b9564e53
at_gap      3944d05e3cdca09e920206c5c235b51d3c6969c58d9a31ef39c4d44987df2b95
inside_gap  aff1d1c082c91a374c29a61f307eef8d6041dffda29afa7bd66dc42b4e82d44b
~~~

## Adversarial checks

An independent AI-aided review reconstructed the binary tag bound with noncommuting quantum memory and identified Wirth and Zhang as a prior source for its contraction constant. It checked the strict diagonal equality criterion and the coherence estimate. A separate support calculation tested the entangled-anchor argument, the word-dependent measurement and the direction of the kernel inequality. The review supplied the binomial-layer argument that sharpens the coefficient and identified the repeated-word equality case at all lengths. These are mathematical and numerical internal reviews, distinct from an editorial decision by OpenRSI-Physics.
