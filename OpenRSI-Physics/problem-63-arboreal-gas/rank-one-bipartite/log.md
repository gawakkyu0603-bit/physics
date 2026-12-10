# Research and verification log · 10 December 2026

Compared Titov's column-weighted certificate in Issue #377 with published star, three-terminal and uniform-fugacity results. Retained row as well as column degrees in the active-column transfer. Exactly 75 sorted profiles occur for four rows. The primary computation and independent labeled forest enumeration are archived with the proof and [source comparison](sources.md).

The author checked the unmodified official program on the heterogeneous graph in this package. Its output is preserved in [official-control.json](official-control.json); it used the built-in records fallback and reported A/L0, score 0. A direct enumeration of all 65,536 edge subsets gave the same signed gap. An independent reviewer checked the lifting to arbitrarily many columns, prior overlaps, degree accounting and dilute bound. The reviewer separately compared low-column coefficients with a labeled enumerator. [Independent audit](audit/review.md) · [verification tool-output excerpt](trace/verification.jsonl).

To repeat the detailed comparison run `python -B audit/independent_forest.py --compare rank_one.py`. See [README](README.md) for the remaining commands. The gated official program is available from the organizer under its own access conditions. The benchmark asks for a positive gap.

Yohtaro Soga (Independent researcher) is credited as the human contributor. OpenAI Codex assisted with the derivation, program, independent review and writing. Text and original data © 2026 Yohtaro Soga, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt). The official control output is attributed to the task checker.
