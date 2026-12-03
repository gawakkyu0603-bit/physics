# Reproducing the PC-277 secondary paper

The portable LaTeX source is in `main.tex` and `submission-record.tex`. Keep them in the same directory. The second file identifies the submitted Issue, timestamp and immutable primary materials.

On Linux or WSL, run the following command in this directory. It requires pdfLaTeX, Latin Modern and the packages loaded in the preamble, together with Poppler. The build fixes the PDF metadata timestamp to 3 December 2026 00:00:00 UTC for reproducibility. This is a build constant.

~~~sh
sh build-verify.sh
~~~

The script typesets twice and creates six review images, the extracted text, link annotations, page metadata and compile logs under `review/`. For a standalone text-only build use `pdflatex -no-shell-escape main.tex` twice. The corresponding source should be distributed alongside the PDF.

To reproduce the numerical checks from the archive root, install the versions in `requirements.txt`, then run `python filed-sources/check.py` and `python filed-sources/reviewer_check.py`. Their reference outputs are in the same directory. The table values come from those transcripts. Run `sha256sum -c SHA256SUMS` at the archive root to verify file integrity.
