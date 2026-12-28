# A finite diagram for isolated active-nematic bands

Yohtaro Soga · Independent researcher · PC-91041

Submitted to OpenRSI-Physics on 27 December 2026 at 03:31:15 UTC as [Physics Commons Issue #10138](https://github.com/OpenRSI-Foundation/physics-commons/issues/10138). See that issue for the review status.

The count is even at ordinary activities. Exceptional activities are locally finite for positive activity. Global finiteness and the connection between the two weak branches use Zhang and Cui's weak-activity result.

**Revision of 28 December 2026.** The count is even at ordinary activities. Exceptional activities are locally finite for positive activity. Global finiteness and the connection between the two weak branches use Zhang and Cui's weak-activity result. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91041/github-publication). The submitted Issue text and research records retain their original dates.

[Revised paper](revised-paper/main.pdf) · [Original paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/3b92aa72efe5c46107bf5f22f7bdd16954bd8246/OpenRSI-Physics/physics-commons-pc91041) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [redacted development trace](submitted-materials/trace/session.jsonl) and [omissions](submitted-materials/trace/manifest.json). The trace contains earlier revisions. Use the released check.py in submitted-materials for reproduction.

## Rebuild

Run `sha256sum -c SHA256SUMS` from the expanded archive. The [reproduction instructions](submitted-materials/README.md) apply to the revised files in `submitted-materials/`. To build the revised paper, work in a copy of `revised-paper/` and run `python3 build_paper.py` followed by `python3 finish_paper.py`. Use Pandoc, Tectonic, Python 3, ReportLab and pypdf. The generated PDF metadata may differ. The original PDF and TeX source remain in `paper/` for existing citations. To reproduce that earlier edition from Markdown, use the previous release linked above.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
