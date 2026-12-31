# Work record for the phase-profile extension

Partial record, 31 December 2026 UTC. This extension addresses the exact phase dependence after the original yes-or-no question was answered by gitchw.

## Prior results and scope

* The [question](https://github.com/OpenRSI-Foundation/physics-commons/issues/15798) and the [rate bound](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral estimates](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md) of Zhang and Cui supply the physical model, the powers of the error and logarithm, and the inverse representation.
* [Gitchw's issue 15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974) and [fixed argument](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md) supply nonconvergence, the exact upper limit, strict separation at half a period, the compactness theorem, weighted boundary estimates and finite Laurent polynomial recovery including exact nonlinear moment correction. These are prior inputs. The extension studies all phases and the previously undetermined lower limit.
* The [abstract of Akopyan's two-boundary inequality](https://www.mathnet.ru/eng/timm1764) describes related analytic extension and equality problems. The profile calculation in §§4–5 of the extension is proved directly. No claim of priority is made for general analytic continuation theory.

## Checks and milestones

* 12:03–12:05. Compared the local question listing with issue 15974, its comments, the pinned proof and the previous draft checkpoint. The repository issue searches for PC-91597 and the two issue numbers returned no additional relevant result. Checked related literature on weighted analytic continuation and the annulus. These searches do not establish priority.
* 12:04–12:08. Verified the two-boundary relaxation and how the finite recovery in the pinned proof applies beyond its equality case. Extended approximation to nonsmooth traces by damping and angular Fejér means. Added a high Laurent mode to fill any outer norm deficit while keeping compact convergence. Derived the meromorphic multiplier and both branches of the phase parameter. The residue identity gives optimality, and strict convexity and the winding shift give coverage of the full period. Saved [the proof](proof.md).
* 12:05–12:09. Derived the explicit invariant slit measure, checked the critical point by a floating-point estimate, and then implemented independent fixed-point interval arithmetic with analytic truncation bounds. See [certificate.md](certificate.md), [check.py](check.py) and [the output](check_output.txt).
* 12:09–12:10. Reran `python -I -B check.py` using Python 3.14.11. Output matched the saved file after line-ending normalization. The certified interval for the lower to upper limit ratio is $[0.815220057339,0.815220057340]$. In (1), with $\delta=d_0 e^x e_N$, the minimizing phase $x_c/\Lambda$ modulo one lies in $[0.431675142549,0.431675142550]$. Measured downwards from $d_0$ as in Section 2 of certificate.md, the distance in periods is $[0.568324857450,0.568324857451]$. Added the certificate link to the proof. The numerical work supports these enclosures. The all-phase formula and application to the physical inverse use the analytic argument.



## Review and replay

On 31 December 2026 the [recovery audit](audit-recovery.md) compared the argument with the earlier finite inverse and tested 1,176 kernel identities and 48 endpoint conditions. The [extrema audit](audit-extrema.md) used independent quadrature and checked the two branches. The final replay of check.py reproduced check_output.txt. The earlier draft fragments in the [tool selection](trace/session.jsonl) are superseded by proof.md. The [manifest](trace/manifest.json) specifies omissions.
