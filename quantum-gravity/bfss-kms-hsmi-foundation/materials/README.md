# Research materials — OSTQD Paper 11

[Paper overview](../README.md) · [Citation metadata](../CITATION.cff) · [Reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-bfss-kms-hsmi-foundation/index.html)

## Manuscript and provenance

- [Original PDF](paper/main.pdf), 74 pages; [TeX source](paper/main.tex); [bibliography](paper/references.bib), 210 entries.
- [Prior-art analysis](PRIOR_ART.md), [verification report](VERIFICATION.md), [formal-to-claim map](lean4/FORMAL_TO_CLAIM_MAP.md), [checksums](SHA256SUMS).
- Four original vector PDFs in [paper/figures](paper/figures/), with accessible figures in the reading guides.
- [Lean 4 project](lean4/), [Python scripts](scripts/) and [numerical results and audit manifests](data/).

The supplied report records 138 audited Lean declarations (90 theorems and 48 definitions) and 86 checks (84 computational and 2 figure checks). These are author-supplied audit results, not an independent rerun by the website publisher. The manuscript distinguishes formal algebraic cores, conditional implications, finite-dimensional numerical evidence and unresolved continuum hypotheses. Some author-side governance records referenced in the supplied audit are not included in this distribution.

## Reproduction

Verify the distributed original files before regenerating results:

```bash
sha256sum -c SHA256SUMS
cd lean4
lake exe cache get
lake build OSTQD_P11
cd ..
```

The pinned Lean toolchain and lake manifest are included. For Python use the environment and dependencies described in the verification report; see the scripts for imports and parameters. Individual computations can be run with `python scripts/<script.py>`, and the audit harness supports `python scripts/audit_harness.py <script.py> [--out <json_path>] [--manifest <manifest.json>]`. Rebuild the supplied figures and PDF using:

```bash
python -B -W error scripts/generate_figures.py
bash scripts/build_pdf.sh
```

Regenerated files may differ in byte-level metadata. The published manuscript, TeX, bibliography, Lean code, numerical data, scripts and original figures retain their supplied bytes. Only editorial publication wording in VERIFICATION.md is adjusted, as recorded in the checksum-pinned import manifest. One editorial-only file is excluded.
