# Uniform rotation is the unique optimal waveform for a repulsive quadratic trap

Yohtaro Soga · Independent researcher · PC-91002

Submitted to OpenRSI-Physics on 26 December 2026 at 20:41:34 UTC as [Physics Commons Issue #9737](https://github.com/OpenRSI-Foundation/physics-commons/issues/9737). See that issue for the review status.

Uniform rotation minimizes the mean-square drive required for one bounded orbit throughout the specified range of repulsion.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/ecffb0886cc978aa9c643a5abbf716e412b7e453/OpenRSI-Physics/physics-commons-pc91002) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
