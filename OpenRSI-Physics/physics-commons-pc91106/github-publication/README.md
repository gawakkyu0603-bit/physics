# Two global classes of detunings satisfying the axial polarization bound

Yohtaro Soga · Independent researcher · PC-91106

Submitted to OpenRSI-Physics on 27 December 2026 at 06:37:49 UTC as [Physics Commons Issue #10314](https://github.com/OpenRSI-Foundation/physics-commons/issues/10314). See that issue for the review status.

Two classes of changes to an elastic medium leave its best axially symmetric circular polarization unbeaten.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/9e6d3cc95d7cb370097370f77856b2add0cf2e97/OpenRSI-Physics/physics-commons-pc91106) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Run both check.py and the compiled C++ verifier according to Section 7 of the paper.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
