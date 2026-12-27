# Work record for PC-91122

27 December 2026, UTC. Selected mathematical milestones and verification results.

## Prior work and scope

- **07:12–07:14**. Read the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666), the [review comment suggesting the second lower bound](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8111808380), the [assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/9666#issuecomment-8114459451) and the [revised source by Zhang and Cui](https://github.com/DelicateNorman/transit-radius-gap/blob/0aa90675bddf3d53beee9211138f6ef6bcb91a8f/proof.tex). Pages 3–7 give the contact and fixed-gap estimates and the Abel factorization. Pages 8–10 sharpen the bound for one transit. Pages 12–19 supply the fixed-contact lower construction. The contribution here is the missing uniform upper bound allowing both pairs of contacts to change.
- **07:18–07:24**. Searches in Physics Commons used PC-91122 and its padded variant, limb darkening with transit, radius with planets and transits, and stellar limb with light curves. [PC-90378, Issue 3350](https://github.com/OpenRSI-Foundation/physics-commons/issues/3350) asks for a general silhouette at a specified trajectory and brightness law. In PC-91122 the silhouettes are disks and the common stellar law and transit parameters are unknown.
- Literature searches included nonparametric transit inversion, contact singularities, radius uncertainty and common limb darkening. [Seager and Mallén-Ornelas](https://arxiv.org/abs/astro-ph/0206228v1) assume negligible limb darkening and circular motion for their uniqueness result. [Morris et al.](https://arxiv.org/abs/1807.04886v1) study timing-based radii in the presence of starspots. Neither comparison establishes the uniform two-planet estimate here. The targeted search does not certify global priority.

## Main checks

- **07:13–07:16**. Took differences of the two deconvolutions before dividing by the diameter of the radius errors. This retained the small separation of the two radii. The outer endpoint excludes a leading time translation. At inner contact the square-root coefficient then fixes the remaining timing parameter.
- **07:15–07:18**. Computed the next coefficients at both contacts in the depth variable. The upper endpoint has only Lipschitz input. Taking a half integral detects a nonzero term of order 3/2 by a logarithmic divergence of second differences. Subtracting the diagonal part of the operator derivative avoids assuming a bound on the deconvolved density at inner contact.
- **07:18–07:22**. Wrote the argument in a weak parameter formulation, including the correction for a moving lower endpoint. The outer equation yields the extra regularity needed at the limb. The contradiction uses the positive numerator of the inner coefficient throughout the allowed radius interval.
- **07:22–07:24**. Checked the coefficients with Python and SymPy 1.14.0. A separate adversarial review rederived the endpoint analysis and suggested precision on interval endpoints and bounded weak derivatives. Both clarifications were included.

## Reproduction

Run `python -B check.py` with SymPy 1.14.0. The script compares rational functions exactly, including the timing coefficient, limb derivative constraint and final sign. The saved output is in [check-output.txt](check-output.txt). It does not certify the analytic regularity argument, simulate light curves or determine a numerical stability constant.
