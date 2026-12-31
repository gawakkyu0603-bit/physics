# Research record for rational levels

31 December 2026, UTC. The statement and proof are in [all-levels.md](all-levels.md).

- 15:48–15:54. Read [PC-91642](https://github.com/OpenRSI-Foundation/physics-commons/issues/15978) and the [fixed proof of #16181](https://github.com/gitchw/physics-commons-contributions/blob/1c6a0e9c23d0b71ccdef2a7217df2c314dc3e7dc/pc91642/proof.md). The boundary differential identity, the jump of the Cauchy integral across the selected oval and the use of residues are prior ingredients. See also [Gómez-Serrano, Park, Shi and Yao](https://arxiv.org/abs/1908.01722) on angular velocity and [Pakovich, Roytvarf and Yomdin](https://arxiv.org/abs/math/0312353) on continuation of Cauchy integrals.
- 15:59–16:06. Tested the constraints from an exterior pole, including the coefficient of the simple pole supplied by area. The case with infinity on the rational level permits two coordinate poles at one point. A pole-order comparison for a single projection alone does not exclude this case.
- 16:10–16:17. Continued both sets of inverse sheets over the same parameter. At a paired crossing, the normalized residues of the two ordinary Cauchy determinations transported to the initial sector are exchanged and negated. The first mixed crossing forces equal degrees at zero and infinity. A crossing of two poles would then require a nonzero real residue on a reflection-fixed branch where the residue is purely imaginary. Using a path from each pole to the physical oval gives the disk conclusion, including infinity off the level. The sign-invariant part of the intersection of coordinate fields gives an equivalent real rational parameter.
- 16:17–16:18. Included both values attained at infinity among the exceptional values avoided by the continuation path, even when unramified. Checked leading powers by rational arithmetic, residues by Laurent multiplication on small Gaussian integers, and the signed exchange by finite state enumeration. The enumeration allows all opposite-side pairings subject to the local residue tests. It does not assume that every such pairing can occur on a curve.
- 16:18. Searched for the problem number and combinations of rotating vortex patches, lemniscates, algebraic curves and Schwarz functions. [Harris, White and McDonald](https://doi.org/10.1007/s00162-026-00794-0) study numerical rational approximation of the Schwarz function, a different hypothesis from exact containment in a rational level. The search did not establish a comprehensive priority claim.

Run the standard-library diagnostic from this directory with assertions enabled.

~~~text
python -I -B check-levels.py
First mixed crossing, degree and rotation samples: 3249
Reflected Laurent jets: 9408
Separate infinities - states, moves, forbidden double poles: 416 2496 0
Shared infinity - states, moves, forbidden double poles: 169 752 320
~~~

The finite diagnostics are consistency checks. The proof for arbitrary degrees and paths is analytic. The case of algebraic curves with constant intersection of the two coordinate fields remains outside this argument.
