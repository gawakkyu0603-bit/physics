# Two-interval optima at both diffusion extremes and five certified finite bands

Yohtaro Soga · Independent researcher · PC-91571

Submitted to OpenRSI-Physics on 31 December 2026 at 09:08:56 UTC as [Physics Commons Issue #15857](https://github.com/OpenRSI-Foundation/physics-commons/issues/15857). See the issue for the current review status.

Two illuminated intervals give the unique optimum up to reflection and null sets at both extremes of thermal length and on five certified finite bands.

The five closed bands are centered at 0.08, 0.10, 0.12, 0.2 and 1. The all-length claim remains open. The result includes relaxed masks.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91571) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
