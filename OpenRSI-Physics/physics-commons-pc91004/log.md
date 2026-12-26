# Work record for PC-91004

26 December 2026 UTC. Upper bound only. All work used OpenAI Codex, with separate AI-assisted reviews.

## Prior work and scope

I checked [Zhang and Cui, #8983](https://github.com/OpenRSI-Foundation/physics-commons/issues/8983), their [fixed TeX source](https://github.com/DelicateNorman/maximal-lens-disks/blob/96e0546ff0f12e88aed922b3e943d77d20804354/proof.tex), and their [research record](https://github.com/DelicateNorman/maximal-lens-disks/blob/96e0546ff0f12e88aed922b3e943d77d20804354/log.md). They give the coincidence-set localization, the upper constant $1/\sqrt2$ and the ring construction. I use the localization and signed count. The ring certificates were not rerun.

[Khavinson and Neumann](https://arxiv.org/abs/math/0401188) address the maximum count. [Luce, Sète and Liesen](https://arxiv.org/abs/1312.4778) analyze sharp parameters for particular point lenses. [Liesen and Zur](https://arxiv.org/abs/1702.07593) discuss constant shifts and caustics. [Agol](https://arxiv.org/abs/astro-ph/0303457) treats large sources. I use the gradient-level theorem from [Ambrosio, Ponce and Rodiac](https://arxiv.org/abs/1810.03924) in the same way as the proposers.

Physics Commons searches through 21:20 UTC used both identifiers, the repository name, image-count and source-disk wording. I found the proposal and no competing solution for this problem in those indexed results. General web queries used finite source, maximum images, perturbation, radius, gravitational lens and rational harmonic functions. This is a scoped prior-art check.

## Development and revisions

- 21:10–21:14. I first considered packing positive sheets. A divergence identity avoids estimating their shapes. Projecting onto the disk and combining the area formulas for the lens and the derivative of the deflection gave the upper bound $1/2$ in Sections 1–3.
- 21:15–21:19. The first reviewer suggested retaining the source radius in the estimate and using a variable weight in the rational area formula. This led to a bound about 0.43867 for the projected field and motivated a test with radial decay. I explored polynomial weights and a reciprocal affine exterior field. The first radial optimization accidentally reused the array of Jacobian values as a loop index. Its spurious values, including about 0.37, were discarded. I renamed the index, reran the exploration, and varied the Jacobian weight as well. Floating-point tests were used solely to select simple rational parameters.
- 21:19–21:20. I bounded both unbounded one-dimensional ranges analytically, then used rational arithmetic in the derivative variable. The code uses integer square roots with directed rounding. The expected output is [saved here](check-output.txt).
- From 21:20. A different independent reviewer examined the strengthened proof, repeated the certificate, and checked the exterior minimum by independent rational bisection. See [audit.md](audit.md) for the final review. The introduction clarifies which part requires computation.

The public trace is selective. Its file snapshots and exploratory commands include superseded estimates. The final certificate needs no exploratory optimization or private input files.
