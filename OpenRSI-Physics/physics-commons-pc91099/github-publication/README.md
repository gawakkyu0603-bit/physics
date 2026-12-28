# Bounds and computability for the exchange of independent giant atoms

Yohtaro Soga · Independent researcher · PC-91099

Submitted to OpenRSI-Physics on 27 December 2026 at 06:16:30 UTC as [Physics Commons Issue #10302](https://github.com/OpenRSI-Foundation/physics-commons/issues/10302). See that issue for the review status.

Partial result. The sharp exchange U lies between 0.264847 and 0.354680 and is computable in principle. Its high-precision value and explicit optimal profiles remain open. The two-sided approximation theorem gives a stopping test for every positive tolerance. The finite programs have not been run to high accuracy and do not narrow the displayed interval in practice.

**Revision of 28 December 2026.** This is a partial result. The sharp exchange is computable in principle. Its high-precision value and explicit optimal profiles remain open. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91099/github-publication). The submitted Issue text and research records retain their original dates.

[Paper](paper/main.pdf) · [Revised text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/cee013bf3b43bee5100085657d6d6afb50c9c96a/OpenRSI-Physics/physics-commons-pc91099) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the revised materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, Tectonic, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
