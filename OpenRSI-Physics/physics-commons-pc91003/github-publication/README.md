# The exact Heawood–Pappus pressure crossing in cubic networks

Yohtaro Soga · Independent researcher · PC-91003

Submitted to OpenRSI-Physics on 26 December 2026 at 20:45:55 UTC as [Physics Commons Issue #9746](https://github.com/OpenRSI-Foundation/physics-commons/issues/9746). See that issue for the review status.

Among finite simple cubic bipartite graphs without four-cycles, the maximum zero-temperature pressure shifts from Heawood to Pappus at a chemical potential of about 0.687243.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/536a38576dc40192e69a6a404b44ae44b69b882b/OpenRSI-Physics/physics-commons-pc91003) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
