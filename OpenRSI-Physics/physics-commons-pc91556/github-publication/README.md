# Sharp wave-packet participation at the square of the hopping range

Yohtaro Soga · Independent researcher · PC-91556

Submitted to OpenRSI-Physics on 31 December 2026 at 10:14:19 UTC as [Physics Commons Issue #15915](https://github.com/OpenRSI-Foundation/physics-commons/issues/15915). See the issue for the current review status.

At time R squared, optimal wave-packet participation exceeds one half by a term asymptotic to log R divided by πR.

The posted question was revised. The theorem concerns its fixed-time limit. It does not require averaging over time or settle an earlier question about a universal optimizer.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91556) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
