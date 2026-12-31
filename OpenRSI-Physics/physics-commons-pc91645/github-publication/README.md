# Nondegenerate outer billiard orbits in a C^{3,9/20} neighborhood of each ellipse

Yohtaro Soga · Independent researcher · PC-91645

Submitted to OpenRSI-Physics on 31 December 2026 at 16:33:19 UTC as [Physics Commons Issue #16395](https://github.com/OpenRSI-Foundation/physics-commons/issues/16395). See the issue for the current review status.

Every ellipse has a neighborhood in the C³ Hölder norm with exponent 9/20 where every nonellipse has an outer billiard orbit without multiplier +1 at its least period.

The theorem ensures at least one orbit. The general C² case and the optimal regularity threshold remain open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trace/session.jsonl) with their [scope](submitted-materials/trace/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
