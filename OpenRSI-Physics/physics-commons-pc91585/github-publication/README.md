# One twelfth per generation in the two-dimensional hierarchical Lorentz mirror model

Yohtaro Soga · Independent researcher · PC-91585

Submitted to OpenRSI-Physics on 31 December 2026 at 09:04:15 UTC as [Physics Commons Issue #15851](https://github.com/OpenRSI-Foundation/physics-commons/issues/15851). See the issue for the current review status.

The two-dimensional hierarchical Lorentz mirror recursion has asymptotic mean conductance growth of one twelfth per generation. The variance grows by one eighteenth per generation.

The conclusion holds for every fixed positive even starting count. Both error bounds are of square-root order in the generation, with constants allowed to depend on the starting count.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91585) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
