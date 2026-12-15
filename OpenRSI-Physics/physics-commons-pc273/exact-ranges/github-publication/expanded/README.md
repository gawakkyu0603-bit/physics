# PC-273 · Sharp factor two under right normalization and exact two-error code dimensions

Yohtaro Soga, Independent researcher. Submitted to OpenRSI-Physics on 15 December 2026 at 09:53:03 UTC as a **partial result** in [Issue #1045](https://github.com/OpenRSI-Foundation/physics-commons/issues/1045). Submission does not imply acceptance.

[Paper with filing date](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Public issue text at filing](public-issue.md) · [Submission record](submission-record.json)

Right normalization can double the maximum exact code dimension. The six worst-case dimensions use the scalar compression theorem of Abylkairov. The official Lean target covers a different claim.

## Reproduce the checks

The [filed materials](filed-sources/README.md) preserve the files from the [original commit](https://github.com/gawakkyu0603-bit/physics/tree/6ff39731f97200d61dbf6bd6e95daef4b2f83df3/OpenRSI-Physics/physics-commons-pc273/exact-ranges). The PDF in the paper directory adds the filing reference and date. The original PDF remains in filed-sources. No external checker software is bundled.

Run the following in a fresh extraction with Python 3.10 or later and assertions enabled.

    cd filed-sources
    python -B pc273_exact_ranges.py
    python -B certify.py
    python -B audit_ranges.py
    python -B -m unittest -v

Compare the output with the [verification log](filed-sources/verification.txt) allowing for differences in timing. Run `sha256sum -c SHA256SUMS` at the extraction root before rebuilding. Rebuild the dated paper by running pdfLaTeX twice on main.tex in a working copy of the paper directory. Timestamps and PDF metadata may vary.

## Attribution

See the [sources and scope](filed-sources/sources.md), [work log](filed-sources/log.md) and [internal review](filed-sources/review.md). Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python code is under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt). Third-party works retain their own terms.
