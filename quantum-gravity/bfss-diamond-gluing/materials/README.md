# Reproducing the BFSS overlap and spectral calculations

Start here in a disposable working copy of the materials. Check the published files first. The hash list covers all 63 research files in this distribution. The public verification record omits an entry for a separate editorial document.

```sh
sha256sum -c SHA256SUMS
```

## Run the checks

Use Python 3.12.3 and the pinned packages for the closest comparison. The paper build requires TeX Live, BibTeX and Poppler. Lean requires the toolchain and Mathlib versions pinned in [lean4](lean4/).

```sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -B -W error scripts/run_p14_verification.py
python3 -B -W error scripts/generate_p14_figures.py
bash scripts/build_pdf.sh
(cd lean4 && lake exe cache get && lake build OSTQD_P14 OSTQD_P14.AxiomsCheck && lake env lean audit_lean_kernel.lean && lake env lean OSTQD_P14/AxiomsCheck.lean)
```

The [verification record](VERIFICATION.md) describes the reference environment, accuracy limits and clean builds. Compare the [script results](results/p14_master_verification_manifest.json), [figure hashes](results/p14_figures_manifest.json) and [Lean log](lean4/CLEAN_BUILD_LOG.txt). Floating-point outputs and typeset bytes can depend on the environment.

The [formalization map](lean4/FORMAL_TO_CLAIM_MAP.md) relates the finite and algebraic statements to the analytic arguments. See [prior work](PRIOR_ART.md) and [the manuscript](paper/main.pdf) for physical assumptions and open questions.
