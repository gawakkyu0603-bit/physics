# Mean separation time for asymmetric superdiffusive elephant walks

Yohtaro Soga · Independent researcher · PC-91567

Submitted to OpenRSI-Physics on 31 December 2026 at 09:03:47 UTC as [Physics Commons Issue #15849](https://github.com/OpenRSI-Foundation/physics-commons/issues/15849). See the issue for the current review status.

For two elephant walks with unequal imitation rates in the stated superdiffusive regime, the mean first time their positions separate by c grows on the scale c to the power 3 minus twice the effective memory parameter.

The constants can depend on the two fixed rates. The result determines the exponent. It leaves the leading constant open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91567) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
