# Concavity of the Schmidt sum at a beam splitter with vacuum

Yohtaro Soga · Independent researcher · PC-91560

Submitted to OpenRSI-Physics on 31 December 2026 at 08:40:39 UTC as [Physics Commons Issue #15833](https://github.com/OpenRSI-Foundation/physics-commons/issues/15833). See the issue for the current review status.

A balanced beam splitter maximizes the output logarithmic negativity for any fixed pure input mixed with vacuum. The Schmidt sum is concave, with a unique maximum for finite nonvacuum photon support.

The proof permits infinite photon support and infinite Schmidt sums. Uniqueness is asserted for nonvacuum inputs with finite support.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91560) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
