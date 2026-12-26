# PC-90991 research record

All times are JST on 27 December 2026. This is a short technical record of work with OpenAI Codex, not a full session export. No materials were posted.

## 04:15–04:17 — Scope and prior work

Read the [problem statement and acceptance thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/8909) from the local intake snapshot and the complete extracted text of [Zhang and Cui's 12-page note](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.pdf). Visually cross-checked the quadrature and projection identities against PDF pages 7–8. Their radial characterization, explicit lower trial, $3/\pi$ lower bound and $O(n^{-1/2})$ upper estimate are prior results.

GitHub issue searches in OpenRSI-Foundation/physics-commons used "PC-90991", "null order", "nulling" and later "90991", "PC-090991", "rim array". The numbers and rim search found only the proposal or no matches. No separate resolution appeared in the broader results inspected. Web searches used "optimal throughput gain" "rim array", "high-order nulling" "throughput" "Zhang" "Cui", "PC-90991" physics-commons, and Jacobi polynomials Zernike optimal least squares disk designs. Retrieved titles, abstracts and snippets included [Dette and Titoff](https://arxiv.org/abs/0908.1912) and [related polynomial discrimination](https://arxiv.org/abs/1205.6283). I did not find an answer there. The search was limited and establishes no priority.

## 04:17–04:22 — Endpoint and mode analysis

The angular square of the basic Chebyshev trial reduces to a difference of Legendre polynomials. The sign of this difference oscillates on scales that the weak radial limit alone cannot see. A direct absolute envelope loses the projection penalty from angular frequencies of order $\sqrt n$. I separated the weak radial law, the twice-phase oscillation and the two endpoint layers.

For the center and rim the chosen corrections are different truncated generating functions, each multiplied by $1-s$. The microscopic rim cross term led to Bessel integrals. A search for positivity of Bessel function integrals, including [DLMF 10.22](https://dlmf.nist.gov/10.22) and the [SIAM abstract](https://epubs.siam.org/doi/abs/10.1137/0506076), did not supply a bound used in the manuscript. Halving the trial rim coefficient combines the two linear terms exactly into the negative integral of $J_0$. A direct contour estimate is sufficient, with the square term bounded separately.

## 04:22–04:28 — Proof draft

[The manuscript](solution.md) derives a common variational value for the limsup and liminf. The upper bound tests both fixed degree shifts and the band of angular frequencies of order $\sqrt n$. The lower bound realizes positive fast oscillations with finitely many disturbed moments, then uses a half-line Fourier norm to approximate general profiles. The variational optimizer and the convergence rate of the scaled gain are not evaluated. This is an analytical argument subject to independent review. No proof assistant was used.

## 04:28–04:30 — Checks

Ran `python -B -X utf8 check.py` locally with exit code zero. The [script](check.py) and [captured output](check-output.txt) require no random seed or external data. Angular Fourier coefficients versus shifted Jacobi polynomials and squared means gave a largest absolute discrepancy of $1.776\times10^{-14}$. The rim Bessel identity gave $7.105\times10^{-15}$. For a single finite profile the maximum tested rescaled matrix discrepancy decreased from $0.289$ at order 64 to $0.0146$ at order 1024. Direct projection and the reduced Jacobi matrix agreed within $2.301\times10^{-14}$ at orders 6 through 16. These floating-point consistency checks do not certify convergence.

## 04:30–04:37 — Independent verification and improvement

Two separate reviews checked the endpoint estimates and the nonnegative realizing laws. The first supplied an explicit rational profile of modulus one. Its first Fourier coefficient alone contributes to the projection cost. The second verified the coefficient calculation and the constant-term evaluation. Substitution in (2) gives a lower bound about 1.25510208. The angular average at the rim now identifies the center correction separately. Section 4 makes explicit that the original endpoint terms pass to the limit only in the combinations involving V. One development patch in the accompanying excerpt ends at the export length limit. Consult solution.md for the complete argument.
