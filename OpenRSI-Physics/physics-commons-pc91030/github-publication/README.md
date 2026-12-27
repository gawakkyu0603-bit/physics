# A negative constant in the large-d gap between static capacity growth and sound

Yohtaro Soga · Independent researcher · PC-91030

Submitted to OpenRSI-Physics on 27 December 2026 at 02:46:05 UTC as [Physics Commons Issue #10117](https://github.com/OpenRSI-Foundation/physics-commons/issues/10117). See that issue for the review status.

In the large-dimension comparison with sound, the leading approximation to the absolute gap overshoots by a constant approaching 1.10054.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/4a27f9768ecf94054b10329a1662fd27c012bc38/OpenRSI-Physics/physics-commons-pc91030) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
