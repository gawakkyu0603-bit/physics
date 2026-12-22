# Reproducing the BFSS equivalence-map calculations

Start here in a disposable working copy of the materials. Check the published files first. The hash list covers all 53 supplied files, including the public verification record. That record inventories the other 52 files.

```sh
sha256sum -c SHA256SUMS
```

## Run the checks

Use Python 3.12.3 and the pinned packages for the closest comparison. The paper build requires TeX Live, BibTeX and Poppler. Lean requires the toolchain and Mathlib versions pinned in [lean4](lean4/).

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B -W error scripts/run_p13_verification.py
python3 -B -W error scripts/generate_p13_figures.py
bash scripts/build_pdf.sh
(cd lean4 && lake exe cache get && lake build OSTQD_P13 OSTQD_P13.AxiomsCheck && lake env lean audit_lean_kernel.lean && lake env lean OSTQD_P13/AxiomsCheck.lean)
```

The [verification record](VERIFICATION.md) describes the reference environment, accuracy limits and clean builds. Compare the [script results](results/p13_master_verification_manifest.json), [figure hashes](results/p13_figures_manifest.json) and [Lean log](lean4/CLEAN_BUILD_LOG.txt). Floating-point outputs and typeset bytes can depend on the environment.

The [formalization map](lean4/FORMAL_TO_CLAIM_MAP.md) relates the finite and algebraic statements to the analytic arguments. See [prior work](PRIOR_ART.md) and [the manuscript](paper/main.pdf) for physical assumptions and open questions.
