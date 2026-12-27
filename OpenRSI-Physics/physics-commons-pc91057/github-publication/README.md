# Eventual uniqueness of a saturated stellar core at fixed inertia

Yohtaro Soga · Independent researcher · PC-91057

Submitted to OpenRSI-Physics on 27 December 2026 at 03:28:46 UTC as [Physics Commons Issue #10135](https://github.com/OpenRSI-Foundation/physics-commons/issues/10135). See that issue for the review status.

At each fixed inertia ratio, a sufficiently high density cap selects one star with the lowest fundamental radial frequency. It has a saturated core surrounded by a uniform envelope.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/2fda85f1dd5e36ad02588d9d503d794c49471588/OpenRSI-Physics/physics-commons-pc91057) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
