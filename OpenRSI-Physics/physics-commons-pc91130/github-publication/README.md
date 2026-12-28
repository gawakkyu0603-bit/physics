# The half-cell oscillation and the next logarithmic term for all edge widths

Yohtaro Soga · Independent researcher · PC-91130

Submitted to OpenRSI-Physics on 27 December 2026 at 10:41:04 UTC as [Physics Commons Issue #10634](https://github.com/OpenRSI-Foundation/physics-commons/issues/10634). See that issue for the review status.

The half-cell oscillation persists at every resolved edge width. A positive squared-logarithm correction remains when the oscillation vanishes.

**Revision of 28 December 2026.** The decomposition used for the next term is in Section 6 of the first part of the combined paper. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91130/github-publication). The submitted Issue text and research records retain their original dates.

[Revised paper](revised-paper/main.pdf) · [Original paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/c8b0690d6078d83276497e55fd53b8edbdb09858/OpenRSI-Physics/physics-commons-pc91130) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Run check.py and check_higher.py with NumPy and SciPy for numerical diagnostics.

## Rebuild

Run `sha256sum -c SHA256SUMS` from the expanded archive. The [reproduction instructions](submitted-materials/README.md) apply to the revised files in `submitted-materials/`. To build the revised paper, work in a copy of `revised-paper/` and run `python3 build_paper.py` followed by `python3 finish_paper.py`. Use Pandoc, Tectonic, Python 3, ReportLab and pypdf. The generated PDF metadata may differ. The original PDF and TeX source remain in `paper/` for existing citations. To reproduce that earlier edition from Markdown, use the previous release linked above.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
