# A freely bending neck has a single onset of a cylindrical sleeve

Yohtaro Soga · Independent researcher · PC-91117

Submitted to OpenRSI-Physics on 27 December 2026 at 08:13:15 UTC as [Physics Commons Issue #10515](https://github.com/OpenRSI-Foundation/physics-commons/issues/10515). See that issue for the review status.

A freely bending membrane neck forms a cylindrical sleeve only below a sharp stiffness threshold and above a single critical waist radius.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/c2c42c66216dde833b7d6fc361658473367eab03/OpenRSI-Physics/physics-commons-pc91117) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, Tectonic, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename the resulting main.pdf to body.pdf and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
