# Counting activated spin clusters in an ordered field sweep

Yohtaro Soga · Independent researcher · PC-91008

Submitted to OpenRSI-Physics on 26 December 2026 at 22:46:06 UTC as [Physics Commons Issue #9918](https://github.com/OpenRSI-Foundation/physics-commons/issues/9918). See that issue for the review status.

The survival probability in a magnet with two spins per site follows the exponential law through step 1565. On the return legs, each step from 2201 through 2499 can be the first interruption with a probability bounded away from zero in the large-system limit.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/69898eca3853615817f582a0989a13bd4099ea73/OpenRSI-Physics/physics-commons-pc91008) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
