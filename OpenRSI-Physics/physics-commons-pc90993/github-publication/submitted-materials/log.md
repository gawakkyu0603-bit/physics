# Work record for PC-90993

26 December 2026 UTC. AI-assisted development with OpenAI Codex. This is a sufficient width condition. Whether any intermediate parameter has a transition above the predicted threshold remains open.

## Inputs and prior work

I read [Zhang and Cui, #8937](https://github.com/OpenRSI-Foundation/physics-commons/issues/8937), their [fixed paper source](https://github.com/DelicateNorman/shear-dispersion-threshold/blob/a2944abe8b8e3442b372bf440a2ba86d86ca66d6/proof.tex), development log and audit. Their one-dimensional envelope and its monotone tilt parameterization are essential inputs. Their endpoint arguments prove equality in unspecified neighborhoods. They already show that the threshold ratio is bounded by some finite constant, via compactness and the endpoint results. The contribution here is an explicit factor applying at every parameter.

A Physics Commons search at 21:39 UTC for both PC spellings, the repository name and title phrase returned only #8937. Web searches included sharp interpolation and cubic standing waves on rectangular tori, rigidity and symmetry breaking. [Dolbeault, Esteban and Loss](https://arxiv.org/abs/1506.03664) concern cylinders with an infinite direction. The one-dimensional and cylinder results cited by the proposers have different scopes from the finite doubly periodic test here. These searches are scoped and do not establish absolute priority. The [DLMF AGM](https://dlmf.nist.gov/19.8) and [symmetric integral formulas](https://dlmf.nist.gov/19.25) use a modulus squared equal to the parameter here.

## Development

- 21:38–21:41. Examined the prior parameterization and the local/global distinction. Tried estimating transverse Fourier products by uncentered one-dimensional fourth-moment constants. This loses a large factor when the stripe is close to constant.
- 21:41–21:43. Split the transverse mean from its fluctuation. The ordered-pair and ordered-triple estimates charge the transverse cubic term to the excess over the first eigenvalue. The longitudinal primitive estimate converts slack in the centered inequality to a bound on the norm of the mean. Numerical trials with SciPy selected parameters for the certificate.
- 21:44–21:46. Checked nine individual examples with Arb. An initial direct interval computation needed many subdivisions because of cancellation. Replacing two expressions by monotone endpoint hulls and using the AGM and symmetric integral extended the certified range to logarithmic depth 280. The final calculation passed on 1,704 accepted intervals. I handled the short and long ends analytically.
- 21:46–21:48. Wrote the proof and compared the monotonicity requirements with Section 3 of the prior note.

## Reproduction

Use CPython with python-flint 0.9.0, 224-bit precision set in the script. Run **python -B check.py** in this directory with assertions enabled. The [expected output](check-output.txt) lists the nine example bounds, an auxiliary arithmetic check for the cylinder scaling and the accepted interval count. The auxiliary calculation uses the limiting data $W=3^{4/3}$ and $QK\to8/3$ as a diagnostic. The long-end proof uses only the explicit estimates in Section 4 and the endpoint assertions in the script. The checker is deterministic and needs no downloaded problem files.
