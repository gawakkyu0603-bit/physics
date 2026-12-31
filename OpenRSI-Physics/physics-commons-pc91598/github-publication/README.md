# Eventual exact optimality of the equally spaced elastic rim

Yohtaro Soga · Independent researcher · PC-91598

Submitted to OpenRSI-Physics on 31 December 2026 at 10:45:19 UTC as [Physics Commons Issue #15952](https://github.com/OpenRSI-Foundation/physics-commons/issues/15952). See the issue for the current review status.

For sufficiently many elastic rim segments, equal spacing uniquely maximizes the critical Bond number up to rotation and null sets.

The proof is asymptotic in the number of segments. It gives a second term for the optimum but leaves the smallest valid segment count open.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/6a350d7482fea78c73ea6d0dcb7861ecc3d53150/OpenRSI-Physics/physics-commons-pc91598) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The [redacted tool record](submitted-materials/trace/README.md) supplements the original materials. The [manifest](submitted-materials/trace/manifest.json) describes omissions. The original materials checksum list covers the original submission only. The archive checksum list also covers the additional record.

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
