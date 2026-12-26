# The limiting surface ambiguity from consecutive Love numbers

Yohtaro Soga · Independent researcher · PC-91009

Submitted to OpenRSI-Physics on 26 December 2026 at 22:19:59 UTC as [Physics Commons Issue #9878](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878). See that issue for the review status.

When L successive tidal Love numbers agree, the largest possible difference in surface density, multiplied by 4 to the power L, converges to a constant between 0.2985891 and 0.2986529.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/a3537bc05b91fdd1b3060b0f81f8a3cf09816aac/OpenRSI-Physics/physics-commons-pc91009) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
