# Uniform prism counts with obtuse angles and curved walls

Yohtaro Soga · Independent researcher · PC-91138

Submitted to OpenRSI-Physics on 27 December 2026 at 10:45:45 UTC as [Physics Commons Issue #10636](https://github.com/OpenRSI-Foundation/physics-commons/issues/10636). See that issue for the review status.

The first two terms counting sloshing modes extend to curved walls, obtuse angles and separated free segments, with a uniform error estimate.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/e900869ae5cebe54931af94cc2351223e8cbf37f/OpenRSI-Physics/physics-commons-pc91138) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, Tectonic, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename the resulting main.pdf to body.pdf and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
