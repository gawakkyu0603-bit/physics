# Technical record

Selected mathematical milestones on 2026-12-27 UTC.

* 09:17–09:19. Reviewed the official problem and the prior variational proof and barrier. Compared with the two-ray projective argument for rank two.
* 09:20–09:27. Examined a possible extension to cyclic triples of rays. The available index count did not establish the necessary equivariant obstruction and is not used.
* 09:28–09:31. Applied a one-coordinate extension in dimension 12 and then a two-coordinate extension in dimension 11. The simultaneous rank-one and common-projection statements arose by choosing the extra block as a signed matrix-unit system.
* 09:31–09:32. Generalized to an arbitrary subspace of $d$ by $e$ matrices. The separate kernel estimates on the $d$ by $k$ matrices permit $r\ge k$ while $d<k$. Read the v1.0 proof note and checked the appropriate theorem statements in the author's Lean source. The Git blob identifiers supplied by GitHub were 89ff61bf53760b705e0b8cd911a0f054f46de6c2 and 43bad34d82cc965018e45729a7beed3f16e5b35c, respectively.
* 09:33–09:35. Wrote the dimension and sign argument, input verification, and the spectral constraint on the original unmodified compressions. Compared the statement with the sources in [prior.md](prior.md).
* 09:35. Ran the standard-library Python checker. It tested 34,400 dimension cases and both signs for noncommuting examples in dimensions 11 and 12, with 32 combination checks in each dimension. The supplied frames are constructed to exhibit a nonzero defect. These examples do not exclude other exact codes on the same matrices. All universal statements in the note have analytical proofs.
* 09:36. Recorded the scope of the comparison and the outstanding gap. No proof that the simultaneous defect always vanishes is supplied.

Run in this directory with Python 3.10 or later and assertions enabled.

```text
python check.py
```

