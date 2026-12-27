# Sparse expansion of a quadratic-residue Fermi sea

Yohtaro Soga · Independent researcher · PC-91100

Submitted to OpenRSI-Physics on 27 December 2026 at 06:16:45 UTC as [Physics Commons Issue #10303](https://github.com/OpenRSI-Foundation/physics-commons/issues/10303). See that issue for the review status.

The scaled minimum in the proposed density-correlation bound has lower limit zero. A construction at prime grid sizes makes the gap decay faster than the proposed scale.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/cee013bf3b43bee5100085657d6d6afb50c9c96a/OpenRSI-Physics/physics-commons-pc91100) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, pdfLaTeX, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with the job name body and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
