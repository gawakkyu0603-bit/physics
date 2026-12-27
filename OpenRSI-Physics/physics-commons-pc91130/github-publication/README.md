# The half-cell oscillation and the next logarithmic term for all edge widths

Yohtaro Soga · Independent researcher · PC-91130

Submitted to OpenRSI-Physics on 27 December 2026 at 10:41:04 UTC as [Physics Commons Issue #10634](https://github.com/OpenRSI-Foundation/physics-commons/issues/10634). See that issue for the review status.

The half-cell oscillation persists at every resolved edge width. A positive squared-logarithm correction remains when the oscillation vanishes.

[Paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/c8b0690d6078d83276497e55fd53b8edbdb09858/OpenRSI-Physics/physics-commons-pc91130) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes an unchanged copy of the submitted files, the [research log](submitted-materials/log.md), [independent review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Run check.py and check_higher.py with NumPy and SciPy for numerical diagnostics.

## Rebuild

Check the expanded files with sha256sum -c SHA256SUMS. Follow submitted-materials/README.md for verification. In paper/ run python3 build_paper.py followed by python3 finish_paper.py. These use Pandoc, Tectonic, Latin Modern, titlesec, mathtools, Python 3, ReportLab and pypdf. Alternatively compile main.tex with Tectonic, rename the resulting main.pdf to body.pdf and run finish_paper.py. Rebuilt PDFs may differ in metadata.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
