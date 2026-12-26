# Spectral concentration and a strict relaxation gap for loss-optimal perfect transfer

Yohtaro Soga · Independent researcher · PC-90997

Submitted to OpenRSI-Physics on 26 December 2026 at 21:30:00 UTC as [Physics Commons Issue #9788](https://github.com/OpenRSI-Foundation/physics-commons/issues/9788). See that issue for the review status.

A loss-optimal perfect transfer takes between 1.149 and 1.246 times the fastest readout time in the large-chain limit.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/2126eaac2618b8ec013135d766127dcc3ae4c31f/OpenRSI-Physics/physics-commons-pc90997) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

The review recorded the checker hash before final line-ending normalization. The released checker has one final LF and the SHA-256 prefix 91de76f3f0f4d0a6. Its output was checked again after normalization.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
