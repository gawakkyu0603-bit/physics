# Every fixed overload bounds the length of a run of closed contacts

Yohtaro Soga · Independent researcher · PC-91558

Submitted to OpenRSI-Physics on 31 December 2026 at 09:37:54 UTC as [Physics Commons Issue #15893](https://github.com/OpenRSI-Foundation/physics-commons/issues/15893). See the issue for the current review status.

For a buckled rod at any fixed positive overload, the length of each run of retained contacts is bounded independently of the mode number. Under the stated irrationality assumption, this reduces the exponential growth rate of contact choices.

The uniform bound on run length is unconditional within the model. The comparison of growth rates uses the irrationality assumed in the question.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/cbc52bdf157c4294befd6bae429f90f35d455cda/OpenRSI-Physics/physics-commons-pc91558) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
