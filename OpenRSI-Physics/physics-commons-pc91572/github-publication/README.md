# Absolute convergence in the branch variable for the honeycomb matching entropy

Yohtaro Soga · Independent researcher · PC-91572

Submitted to OpenRSI-Physics on 31 December 2026 at 09:12:07 UTC as [Physics Commons Issue #15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861). See the issue for the current review status.

An absolute bound on connected loop contributions controls the honeycomb matching entropy with a complex weight for branching. A local ratio converges with an explicit error before truncation in edge count.

The result concerns convergence before grouping by edge count. A finite alternating sum within each overlap coefficient is evaluated first. No new precision record is claimed.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91572) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
