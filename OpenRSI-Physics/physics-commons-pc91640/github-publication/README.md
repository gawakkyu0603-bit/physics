# Local additivity beyond quadratic growth for singular Rényi minima

Yohtaro Soga · Independent researcher · PC-91640

Submitted to OpenRSI-Physics on 31 December 2026 at 14:34:11 UTC as [Physics Commons Issue #16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156). See the issue for the current review status.

A pair of locally optimal inputs stays locally optimal if even one is isolated up to phase. The same holds for two rectangular inputs of full row rank without isolation.

The remaining cases include inputs with copies on a common side and varying supports. No statement is made at order one half or about the global minimum.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trace/session.jsonl) with their [scope](submitted-materials/trace/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
