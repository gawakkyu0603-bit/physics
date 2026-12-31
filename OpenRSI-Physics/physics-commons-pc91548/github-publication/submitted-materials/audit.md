# Internal review of PC-91548

A separate Codex agent checked the two analytic drafts against proposal #15652 on 31 December 2026. This is a summary of the checks and changes. It is not a formal verification or an external referee report.

- The exit-weighted angle average comes before the logarithmic derivative. The sign corresponds to uphill minus downhill. The half-strip inverse requires the free boundary constant. Recomputing both boundary terms gives $a_2-Dd=(w/2-3w^2/8)/D$.
- At the double root the symmetric mean and divided difference continue analytically. The limiting projection determinant is $-2\cosh(r_0)\sinh(r_0)/r_0$, including its nonzero limit at zero. The reviewed derivation was clarified to make the limiting exit transforms and the relative errors explicit.
- For the angular eigenvalue inequality, degeneracy of the diffusion coefficient at the endpoints is accompanied by inward first-order coefficients. Strictness uses positive Fourier coefficients. The stopped exponential identities use a tail bound for both signs of the killing parameter.
- The left wall keeps the same sign of the angular drift term after the half-turn. The small-speed correction is positive. In the small-drift regime the two-root cancellation and an analytic neighborhood on the scale of the squared drift are needed to control the error even for slowly diverging physical force.
- The two theorems cover all the stated sequences. They do not supply an explicit rotation threshold. The numerical checks are independent of the analytic proof. See the work log for the final file hashes and numerical diagnostics.
