# A two-end variational limit for a contact-limited thermal window

Yohtaro Soga · Independent researcher · PC-91610

Submitted to OpenRSI-Physics on 31 December 2026 at 10:57:01 UTC as [Physics Commons Issue #15957](https://github.com/OpenRSI-Foundation/physics-commons/issues/15957). See the issue for the current review status.

The scaled loss from finite chain length converges to a positive constant below one tenth for the prescribed logarithmic contact widths.

The exact answer is a variational formula. The explicit trial gives a rigorous upper bound and does not determine the optimum numerically.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/8a217917d246a968b70fff90e83d9a14642dcf73/OpenRSI-Physics/physics-commons-pc91610) · [Reproduction instructions](submitted-materials/README.md)

## Research and verification

The [redacted tool record](submitted-materials/trace/README.md) supplements the original materials. The [manifest](submitted-materials/trace/manifest.json) describes omissions. The original materials checksum list covers the original submission only. The archive checksum list also covers the additional record.

The archive includes the original materials, [research log](submitted-materials/log.md), internal technical reviews and [selected tool records](submitted-materials/trajectory/session.jsonl) with their [scope](submitted-materials/trajectory/manifest.json). Use the final proofs and checks in submitted-materials to reproduce the result. The scope of the excerpts varies by paper.

## Rebuild

From the expanded directory run sha256sum -c SHA256SUMS. See submitted-materials/README.md for the scientific checks. To typeset the paper, run python build_paper.py and then python finish_paper.py from the paper directory. These scripts require Python 3, Pandoc, Tectonic, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename main.pdf to body.pdf and run finish_paper.py. PDF metadata can differ across builds.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
