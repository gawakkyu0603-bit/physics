# Swapping clusters forces logarithmic growth of fermionic encoder dimension

Yohtaro Soga · Independent researcher · PC-91108

Submitted to OpenRSI-Physics on 27 December 2026 at 06:44:17 UTC as [Physics Commons Issue #10327](https://github.com/OpenRSI-Foundation/physics-commons/issues/10327). See that issue for the review status.

The number of continuous antisymmetric components needed to detect every particle collision in three dimensions must grow with the particle count.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/78e1e002812cba00177d4f5ec4f8dbd875fcebbf/OpenRSI-Physics/physics-commons-pc91108) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.

## Research session record

[Selected redacted messages, tool calls and results for PC-91108](research-record/README.md) supplement the original milestone summary. The submitted materials are preserved.
