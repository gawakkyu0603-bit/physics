# A square-root lower count of soft modes without a lattice assumption

Yohtaro Soga · Independent researcher · PC-91118

Submitted to OpenRSI-Physics on 27 December 2026 at 08:15:27 UTC as [Physics Commons Issue #10529](https://github.com/OpenRSI-Foundation/physics-commons/issues/10529). See that issue for the review status.

Every global energy minimizer of the square superconductor has at least a constant times √κ soft modes for sufficiently large κ.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/a7e9ae78719d133c89e165cb6fadb91c076c4e8f/OpenRSI-Physics/physics-commons-pc91118) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, Tectonic, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename the resulting main.pdf to body.pdf and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
