# Local freedom inside one fixed diffraction spectrum

Yohtaro Soga · Independent researcher · PC-91608

Submitted to OpenRSI-Physics on 31 December 2026 at 12:08:43 UTC as [Physics Commons Issue #16021](https://github.com/OpenRSI-Foundation/physics-commons/issues/16021). See the issue for the current review status.

A compact, connected, infinite-dimensional family of lenses can share one complex spectrum and the same values for finitely many additional continuous observations.

The proof selects the common data and smaller intervals inside prescribed windows. It does not cover every prescribed spectrum or give a continuous rule for selecting lenses.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91608) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trace/session.jsonl) with their [scope](submitted-materials/trace/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
