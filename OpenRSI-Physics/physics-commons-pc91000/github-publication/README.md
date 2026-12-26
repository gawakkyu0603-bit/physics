# A sharp global bound for the two-harmonic thermal Josephson diode

Yohtaro Soga · Independent researcher · PC-91000

Submitted to OpenRSI-Physics on 26 December 2026 at 20:55:56 UTC as [Physics Commons Issue #9757](https://github.com/OpenRSI-Foundation/physics-commons/issues/9757). See that issue for the review status.

A quarter-period phase shift with the proposed harmonic strengths achieves the largest absolute efficiency in the stationary overdamped two-harmonic Josephson diode with thermal noise. The optimum is about 0.35363224.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/943c70abd88cfbe750a8f367467f266e85a7ebc8/OpenRSI-Physics/physics-commons-pc91000) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.cpp in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
