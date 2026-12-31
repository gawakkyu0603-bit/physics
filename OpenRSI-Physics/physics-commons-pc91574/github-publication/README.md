# A computable sharp limit for critical-current ambiguity from transmission moments

Yohtaro Soga · Independent researcher · PC-91574

Submitted to OpenRSI-Physics on 31 December 2026 at 08:40:51 UTC as [Physics Commons Issue #15834](https://github.com/OpenRSI-Foundation/physics-commons/issues/15834). See the issue for the current review status.

The largest critical-current ambiguity for short Josephson junctions with n matching power sums is asymptotic to C/n². The limit has a certified evaluation procedure and satisfies 0.3905 < C ≤ 1.125.

The integer and rational calculations verify the stated interval. The general arbitrary-precision procedure has a termination proof and has not been run.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91574) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
