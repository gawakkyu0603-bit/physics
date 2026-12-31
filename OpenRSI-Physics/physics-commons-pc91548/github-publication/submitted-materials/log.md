# PC-91548 work log

Times are JST on 2026-12-31. These notes record work products and checks. They are not a trajectory export.

- 16:05–16:06. Read the problem record, participation instructions and GitHub issue #15652 with both comments. GitHub search for "PC-91548" or "uphill" and the local official contributions snapshot found no competing solution for this number. The repository has proof.md at cdf967daaaec89d997d4d22e6c9ae21a539895cf, not proof.tex. Read the pinned text, including the weak-speed expansion, frozen-angle proof, critical scaling and interval certificate methodology. The prior verifier was not used here. No checker is specified for PC-91548.
- 16:06. Web search on active Brownian uphill downhill biased first passage and PC-91548. Reviewed the indexed abstract of arXiv:2609.27425, and opened arXiv:2505.24483v2 and 2603.12080v2 (abstracts, introductory material). The former studies run-and-tumble models and the latter includes fluctuation and boundary effects in a channel. No general sign theorem was identified in this search.
- 16:07. Derived a two-scale candidate for fast rotation with U proportional to the square root of the rotational diffusivity. The second-order boundary term involves the derivative of a half-strip projection. Green identities with a reflected harmonic coordinate and a quadratic test eliminate two unknown boundary constants. The candidate coefficient reduces at small scaled speed to the leading large-diffusivity term of the fixed manuscript's equation (2). Next checks include control of the half-strip inverse and comparison with an independent numerical solution of the full backward equations.

- 16:07–16:08. Opened the HTML text of arXiv:2609.27425v1 directly after the web reader could not load it. Checked §IV.1 and Appendix C for the order of limits and the unresolved directional remainder. Read the opening and cache details of the official find.py. The official contributions snapshot and direct GitHub search were used for earlier records.
- 16:08–16:09. Ran python check.py with independent Fourier–Chebyshev collocation. The first grids (80,10) and (128,16) separated noticeably at scaled speed 4 and diffusivity 16384. Increased to (128,16) and (192,22), where the two scaled differences were 0.2680165528 and 0.2680176498 versus the limiting prediction 0.2707505512. Across four parameter series the final finest-grid relative discrepancies from the limit ranged from 0.001342 to 0.01009. Saved the direct run in check_output.txt after shell redirection was unavailable. This is a consistency diagnostic only.
- 16:09–16:11. Established the half-strip inverse by removing the mean, weighting the mean-zero equation and integrating back from infinity. Checked the sign of the constant added to the adjoint harmonic coordinate at the wall. Stored the proof for bounded force, including a removable divided difference argument when the spatial roots coincide. Obtained a strict Mathieu eigenvalue inequality by log concavity in the cosine coordinate and positivity of Fourier coefficients.
- 16:13–16:14. Resumed work on scaled force after a separate review. Web search for a Mathieu characteristic-value ratio, monotonicity and ground-state log concavity found no applicable proof in the results inspected. The derivation below is self-contained. The large scaled distance argument requires separate uniform controls near zero scaled drift and zero scaled activity.

- 16:14–16:15. Extended the strict comparison to 0 < f,U ≤ K√ν for each fixed K at sufficiently large ν. Matched two spatial modes in an exponentially weighted variable. The comparison when one scaled parameter approaches zero needs a relative error for the rare uphill exit. Archived the argument in extension.md.
- 16:17. A second AI agent checked the proof and extension and suggested spelling out the limiting transforms at coalescence. Added the limiting transforms in §3 of proof.md and simplified the two gauge choices in §3 of extension.md. The review is local to this project, with no external acceptance. The remaining task is the finite-parameter conjecture.
- 16:18–16:19. Wrote an independent spatial eigenmode calculation. It solves the full two-wall boundary data of a finite angular projection and differentiates the quadratic eigenvalue equations in killing rate. The angular cutoffs are 12 and 22. This test uses no time or spatial grid. It shares the cosine basis with the collocation calculation. The separate tridiagonal evaluation of the bulk speed uses order 60. Sampled the bulk, small scaled drift and small scaled activity limits. The largest two-cutoff difference in Δ_L was 6.63e-7 at L=16384, a case with strong cancellation. After the first run, the numerical refinement sanity margin was set to 1e-4 for floating-point portability. The proof has no dependence on that margin.
- 16:19. Final checks used Python 3.14.11, NumPy 2.4.2 and SciPy 1.17.1. Both commands below completed successfully. For the final points in the three extension sequences the tested and limiting quantities were respectively (0.16366651, 0.16504686), (0.13651534, 0.13888889) and (0.71810626, 0.7236068). The two distinct spatial methods at f=2, u=√2, ν=1024 gave scaled differences 0.4404390186929845 and 0.4404390176833033. The final theorem proof is analytic. These are approximate numerical diagnostics.

## Local reproduction

Run from the directory of this file, with NumPy and SciPy available.

```sh
python -I check.py
python -I check_extension.py
python -B -c "import check,check_extension; import numpy as np; print(check.check(2,np.sqrt(2),1024,192,22),check_extension.full_means(2/32,np.sqrt(2),32,22)[1])"
```

The first two outputs are recorded in [check_output.txt](check_output.txt) and [check_extension_output.txt](check_extension_output.txt). Values in the last digits can vary with the installed linear algebra library. The exact scientific statements are in [proof.md](proof.md) and [extension.md](extension.md).

## Final local versions checked

| File | SHA-256 |
|---|---|
| proof.md | `655b33673f46725533d0ba03fcbead4674ec908b26fc3096bd8282fd046cc060` |
| extension.md | `20b4d60a4d7785a81212f021d107c3bb0055653a72f1e8695a498cd4ef346503` |
| check.py | `043f9ea460e3ca1ea65d892bff44392af23211df6c2dfe78f28a97d74873797e` |
| check_extension.py | `ffef2c06137bd8b7542eecb4feb92768d759d876ac9de9bfaed59c63be58ca5e` |

## Prepublication comparison

At 16:41 JST the lead agent opened [#15792](https://github.com/OpenRSI-Foundation/physics-commons/issues/15792) and checked its fixed proof, log and research record. The issue appeared after the drafts and before this submission. With $r=w$, $H=A$ in that proof, $wD A'+(7w^2/4)(1-A')=wA'+(w^2/4)(7-3A')$. The two first formulas coincide. The preceding file hashes refer to the reviewed mathematical draft before this attribution was added.
