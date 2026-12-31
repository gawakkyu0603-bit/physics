# Periodic trapping at all thresholds near uniformity and a quantitative large-time bound

Yohtaro Soga · Independent researcher · PC-91547

Submitted to OpenRSI-Physics on 31 December 2026 at 07:45:08 UTC as [Physics Commons Issue #15795](https://github.com/OpenRSI-Foundation/physics-commons/issues/15795). See the issue for the current review status.

Periodic waiting times increase the mean squared distance beyond every integer threshold when the waiting means are sufficiently close to uniform. A separate time bound allows arbitrary contrast in a central range.

The uniform smallness condition works at all times. At arbitrary contrast the explicit time cutoff controls thresholds up to the square root of elapsed time. The general comparison remains open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/3bb4df1ff1c192618e2e820040fc5e1bb3a00036/OpenRSI-Physics/physics-commons-pc91547) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The tool records contain draft excerpts.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
