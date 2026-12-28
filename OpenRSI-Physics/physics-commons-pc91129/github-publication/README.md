# A stronger population bound for strictly stable frictionless hopper arches

Yohtaro Soga · Independent researcher · PC-91129

Submitted to OpenRSI-Physics on 27 December 2026 at 08:37:12 UTC as [Physics Commons Issue #10561](https://github.com/OpenRSI-Foundation/physics-commons/issues/10561). See that issue for the review status.

A frictionless arch with m lower-chain edges requires at least 136m/101 minus a constant disks off that chain.

**Revision of 28 December 2026.** The population bound is asymptotic. The link to Section 10 of the proposal now points to the fixed source. [Previous release](https://github.com/gawakkyu0603-bit/physics/tree/a5280e4cb44da85e8197d0e691c4bd645b7265f5/OpenRSI-Physics/physics-commons-pc91129/github-publication). The submitted Issue text and research records retain their original dates.

[Revised paper](revised-paper/main.pdf) · [Original paper](paper/main.pdf) · [Submitted text](submission.md) · [Original commit](https://github.com/gawakkyu0603-bit/physics/tree/49810b82790525eb0aaa798898b97f8c49c56c49/OpenRSI-Physics/physics-commons-pc91129) · [Reproduction instructions](submitted-materials/README.md)

## Research record

The archive includes the current annotated materials, the [research log](submitted-materials/log.md), [internal AI review](submitted-materials/audit.md), [mathematical milestones](submitted-materials/trace/derivation.md) and [record scope](submitted-materials/trace/manifest.json). Use the released check.py in submitted-materials for reproduction.

## Rebuild

Run `sha256sum -c SHA256SUMS` from the expanded archive. The [reproduction instructions](submitted-materials/README.md) apply to the revised files in `submitted-materials/`. To build the revised paper, work in a copy of `revised-paper/` and run `python3 build_paper.py` followed by `python3 finish_paper.py`. Use Pandoc, Tectonic, Python 3, ReportLab and pypdf. The generated PDF metadata may differ. The original PDF and TeX source remain in `paper/` for existing citations. To reproduce that earlier edition from Markdown, use the previous release linked above.

Text and data are licensed under CC BY 4.0. Original code including the paper build scripts is Apache-2.0. See [the license](submitted-materials/LICENSE-APACHE-2.0.txt). Third-party sources remain under their original terms.
