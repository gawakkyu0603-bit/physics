# Reproducing the BFSS estimates

Run these commands from this directory on a clean working copy. Check hashes before building.

```sh
sha256sum -c SHA256SUMS
bash scripts/build_pdf.sh
python3 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 -u -B -W error scripts/run_p12_verification.py --out /tmp/ostqd12-results.json
(cd lean4 && lake exe cache get && lake build)
```

Use [the reproduction commands](VERIFICATION.md#6-independent-reproduction-commands) for the two-pass numerical run and figure generation. The standalone runner skips an optional internal hygiene scan. Compare the per-script hashes in [the numerical manifest](results/full_24_sha256.json). TeX installations can differ in their fonts and PDF bytes.

Consult [the formal map](lean4/FORMAL_TO_CLAIM_MAP.md), [the recorded build](lean4/CLEAN_BUILD_LOG.txt) and [the prior work comparison](PRIOR_ART.md). Analytic limits and the physical identification of observable algebras require separate arguments.
