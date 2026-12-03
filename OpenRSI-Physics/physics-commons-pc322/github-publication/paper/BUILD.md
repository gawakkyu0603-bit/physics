# Build the typeset paper

Keep `main.tex`, `witness-table.tex`, `submission-record.tex` and `build-verify.sh` together. The table comes directly from the 34 vectors in the filed `rays.json`. The record file identifies the filing and the pinned primary materials.

On Linux or WSL, with pdfLaTeX, Latin Modern, standard LaTeX math packages and Poppler installed, run:

~~~sh
sh build-verify.sh
~~~

The script runs pdfLaTeX twice, checks the compiler log and writes six page images, extracted text, links and PDF metadata into `review/`. It fixes the PDF metadata date to 3 December 2026 00:00 UTC for reproducibility. The actual filing date appears on the title page. Text and data use CC BY 4.0. The build script is released under Apache-2.0.
