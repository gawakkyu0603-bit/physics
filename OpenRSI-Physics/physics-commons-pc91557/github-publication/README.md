# Five stiff layers and heat bounds for a chain with one damper

Yohtaro Soga · Independent researcher · PC-91557

Submitted to OpenRSI-Physics on 31 December 2026 at 10:39:32 UTC as [Physics Commons Issue #15941](https://github.com/OpenRSI-Foundation/physics-commons/issues/15941). See the issue for the current review status.

Five stiff layers improve the guaranteed decay rate of a chain with one damper. A four-time estimate limits any further gain.

The limiting rate is determined for each fixed stack defined in the paper. For unrestricted designs neither the sharp value nor agreement of the two extremal limits follows.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/f11840727e08ce01279b9fe970c3b10436442aae/OpenRSI-Physics/physics-commons-pc91557) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
