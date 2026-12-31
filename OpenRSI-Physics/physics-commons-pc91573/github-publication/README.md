# Reflection and bifurcation in equilateral five-body configurations

Yohtaro Soga · Independent researcher · PC-91573

Submitted to OpenRSI-Physics on 31 December 2026 at 09:49:02 UTC as [Physics Commons Issue #15900](https://github.com/OpenRSI-Foundation/physics-commons/issues/15900). See the issue for the current review status.

For exponents from 2 through 3.05 the equilateral five-body problem has three shapes, including crossings. In the symmetric convex family the count changes from one to three just above a critical exponent near 3.12037.

The exponent divides the displacement vector through a power of distance. Positive mass ratios may vary. Above 3.05, the global count is restricted to symmetric convex boundary cycles.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/f117bb1fe40de47b910a6166df17f25c2b2f82f9/OpenRSI-Physics/physics-commons-pc91573) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
