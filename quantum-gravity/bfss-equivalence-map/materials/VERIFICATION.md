> **Manuscript build.** The accompanying [PDF](paper/main.pdf) has 136 pages and SHA-256 `d019014e3b3e149e9a19d4879f374c8e5cccb6db3a319d373a50832241cd2e8f`. Its bibliography and internal cross-references were checked after typesetting. The verification record below accompanies the earlier source build. Its pagination, build digests and run counts apply to that build. Use [SHA256SUMS](SHA256SUMS) for the present files.

# Reproducibility, Formal Verification, and Cryptographic Audit Ledger

This document records the complete deterministic verification, machine-checked auxiliary-lemma build, publication-build, and cryptographic audit ledger for:

*Equivalence-Map Consistency, Modular-Time Formulation, and Nonperturbative Obstructions in Sixteen-Supercharge $SU(N)$ BFSS Matrix Quantum Mechanics* (`paper/main.pdf`, `134` pages, `302/302` BibTeX bijection, `ZERO_WARNINGS`, `BIB_CLEAN`, `OVER_535 = 0` with `max_xMax_pt = 532.926` pt, `76/76` compiled equations unchanged, two-run bitwise-identical PDF SHA-256).

---

## 1. Execution Environment and Determinism Controls

- **Operating System & Kernel**: Linux x86_64 (Ubuntu 24.04 LTS on WSL2)
- **Python Runtime & Exact Pinned Packages (`requirements.txt`)**: Python `3.12.3` invoked portably via `sys.executable -B -W error` (strict warning-as-error mode, zero `.pyc` caches, single-threaded BLAS/OMP: `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`, `PYTHONHASHSEED=0`), pinned via exact `==` versions in `requirements.txt` (`numpy==2.2.6`, `scipy==1.17.1`, `mpmath==1.3.0`, `sympy==1.13.1`, `matplotlib==3.10.1`, `cvxpy==1.9.4`, `clarabel==0.11.1`). Zero external computer-algebra-system dependency (Singular is not required; all classical 4D GR sections and formulas were excised). Bitwise floating-point reproducibility of JSON outputs holds strictly on this pinned reference toolchain and BLAS stack.
- **Theorem Prover & Library Pin**: Lean `v4.36.0` (`leanprover/lean4:v4.36.0`), Mathlib4 `v4.36.0` (verified in `lean4/lake-manifest.json`), native Lean 4 `module` system, with standalone kernel reflection audit script bundled at `lean4/audit_lean_kernel.lean`.
- **Typesetting Toolchain**: TeX Live 2023/Debian (`pdflatex`, BibTeX 0.99d, `SOURCE_DATE_EPOCH=1700000000`, `FORCE_SOURCE_DATE=1`, `TZ=UTC`, `LC_ALL=C`), 4-pass deterministic build (`scripts/build_pdf.sh`).
- **Reproducible Deterministic Verification Suite Guarantees**: All 9 verification scripts are strictly `stdout`-only (never mutating `results/*.json`, with all `--write-result` flags and inline `assert` crashes removed so each check genuinely records `0`/`1` while the runner evaluates pass/fail), executed inside an isolated `tempfile.TemporaryDirectory()` by `scripts/run_p13_verification.py`, which reads pre-existing `results/verify_*.json` SHA-256 digests prior to execution. All scripts enforce zero AST literal booleans (`0`/`1` integers only), zero wall-clock or nondeterministic API calls, explicit fixed RNG seeds wherever Monte Carlo sampling occurs, and pure ASCII / pure LF / no BOM across all Python, TeX, BibTeX, Shell, Lean source, JSON, and Markdown governance files (noting in Section 4 that the unedited raw `lean4/CLEAN_BUILD_LOG.txt` preserves Lake's 8 native UTF-8 progress glyphs verbatim).

---

## 2. Frozen Artifact Cryptographic Inventory (Verified Against Disk)

### 2.1 Monograph, Bibliography, Figures, Governance, and Environment Pin

- `paper/main.tex` -- `628,353` B, `2,989` L, SHA-256 `af216b4b347126fbb9d1da6c8febc6f8c3b2655e1d26ce396697f460ea0aaa81` (pure ASCII, LF, 0 BOM)
- `paper/references.bib` -- `121,542` B, `3,523` L, SHA-256 `779fe987fa632ec4b337280ebcdbbf6f32599065e5e5de395bba406108e98cbe` (`302/302` bijection, pure ASCII, LF, 0 BOM)
- `paper/main.pdf` -- `2,064,262` B, SHA-256 `80ca56ead234bdb934ed59864d1633640bd7a531d5985ad603981202e972589a` (`134` pp., 2-run bitwise-identical)
- `PRIOR_ART.md` -- `101,853` B, `137` L, SHA-256 `31e09fc1bbbee4ed39fe78b889453bf2a595eb7cf43046f2f6fbc7e23aa67ca4` (pure ASCII, LF, 0 BOM)
- `requirements.txt` -- `489` B, `12` L, SHA-256 `a51a928bf56bde373f70ff871db4c8e8c344e3ffadaaed3a98519c7382ebbf5e` (exact `==` pins, pure ASCII, LF, 0 BOM)
- `paper/figures/fig1_modular_map_lp_evap.pdf` -- `45,155` B, SHA-256 `9616878bde9e133e97b42e94ccf5edc6740bd12f0f3033a9ef57727bdb1c16e4`
- `paper/figures/fig1_modular_map_lp_evap.png` -- `326,285` B, SHA-256 `2fb252b9cdb42e1f743ec4b12cbfe7c1595e45f735a63eae5d8229749c90eb2d`
- `paper/figures/fig2_susy_3k3_stieltjes.pdf` -- `48,124` B, SHA-256 `b5071e471625976688de93d3cab6b13612c66797a9addd5fc082534d99bd9c84`
- `paper/figures/fig2_susy_3k3_stieltjes.png` -- `390,247` B, SHA-256 `52b18dad13ebd4778c54974c8e903f23b22e1384c90d097094a76095f2f1c9e5`
- `paper/figures/fig3_pfaffian_d6_fredholm.pdf` -- `45,985` B, SHA-256 `da512b1b2f2b2628f37fa208fbffe7d76cea2102519de402bb796ebd2ca07181`
- `paper/figures/fig3_pfaffian_d6_fredholm.png` -- `391,127` B, SHA-256 `05a74d176b9e3ac6ccb1e30894e01bce98d8f88bea55717e3a7d3595425cb0ac`
- `paper/figures/fig4_fuzzys3_connes_radial.pdf` -- `43,666` B, SHA-256 `7eb2ea12cad98b4d8282327c01c71ab35f99e0f741f29317e10a49002f910b22`
- `paper/figures/fig4_fuzzys3_connes_radial.png` -- `379,170` B, SHA-256 `be2a7979c1c3de3117c923d558b665eca05c1c6941c106e1ecbe245090c7f87f`
- `paper/figures/fig5_valley_complex_scaling_bic.pdf` -- `47,800` B, SHA-256 `ecbef4f4d3732e766e5bc4a83454a3b5cdc3e4eb8b9a4ff95d0cf2bc9816e53e`
- `paper/figures/fig5_valley_complex_scaling_bic.png` -- `353,427` B, SHA-256 `8a06030e7adfaba9ab68ad1b776bcc9bfbf44b19d46936b7e9959586a5ef20a5`

### 2.2 Machine-Checked Auxiliary Lemmas in Lean 4.36.0 (`lean4/OSTQD_P13`)

- `lean4/lean-toolchain` -- `25` B, `1` L, SHA-256 `582a63f8f9c5128067b688778c1051cf1464c3ca9d57b9325025c051c29b774a`
- `lean4/lakefile.toml` -- `228` B, `11` L, SHA-256 `022f7025683bb7f3caba7de95ff2d635101e795ee63bdc70564105df545bed98`
- `lean4/lake-manifest.json` -- `3,147` B, `96` L, SHA-256 `c3df07ba26ad9560966fe6bdfc6492533471bd6de09d1381d4d3092f2f9fb341`
- `lean4/CLEAN_BUILD_LOG.txt` -- `104,955` B, `1,668` L, SHA-256 `8e32d2fcb4d25ecf5ab2c334618ec13e470f36811fa8a6891618752f6d485642` (100% unedited raw stdout+stderr; 8 native Lake UTF-8 glyphs preserved)
- `lean4/audit_lean_kernel.lean` -- `6,806` B, `169` L, SHA-256 `40369232b75bc17680069b480d99f9062966d1871f54864b881b3bf2d2e831cd` (bundled kernel reflection auditor)
- `lean4/FORMAL_TO_CLAIM_MAP.md` -- `215,434` B, `458` L, SHA-256 `2f1f94fe8dfaafbbc4c737e13a89d7aa9d82b58e32c8b57083fbbbe30a131df0` (4-column map, 340/340 exact order)
- `lean4/OSTQD_P13.lean` -- `2,666` B, `42` L, SHA-256 `4c8b24ced8cb164884ff532a954f6d6d8e3aef37b37c36b167b7341d79fefd5b`
- `lean4/OSTQD_P13/AxiomsCheck.lean` -- `30,556` B, `373` L, SHA-256 `7ee7927189a814a840d02d7be071d0bdd5d0e29d1b53fd366247273dbf1eac6b`
- `lean4/OSTQD_P13/MasterEquivalence.lean` -- `304,870` B, `4,974` L, SHA-256 `d531212a8c3f3816920e30021c895cfbdeffdbf2a99344f2614b17b89211e945`
- `lean4/OSTQD_P13/Z2LocalLPAndEvaporation.lean` -- `217,513` B, `3,529` L, SHA-256 `6f918c1df0cbe6435eb5086a0597d3273e65486a43db7ba1936401b20afbc099`
- `lean4/OSTQD_P13/NonStar3K3AndStieltjes.lean` -- `187,565` B, `3,054` L, SHA-256 `89d615d42f30c1daf57d9bd2e476e3a159a49a1eba5719b354b24afc1674fa60`
- `lean4/OSTQD_P13/SpectrumMourreGaloisValley.lean` -- `313,001` B, `4,893` L, SHA-256 `075bb1b2feebf819d1900ce06d2195c9162c688db6a695bea6619a2384782fcc`
- `lean4/OSTQD_P13/PfaffianLeeYangAndHaar.lean` -- `141,182` B, `2,263` L, SHA-256 `1bbb145c35dd34dc9277b61d813540a33c9635fb4e2a99c2a7eda702382e8806`
- `lean4/OSTQD_P13/DynamicEvapRotKMSFuzzyS3.lean` -- `238,816` B, `3,638` L, SHA-256 `888faadfbb54b7cce038c7c867f4f491015beaa36851fc9a623734c82c84c6c7`

### 2.3 Build Script, Deterministic Runner, Figure Generator, and Manifests

- `scripts/build_pdf.sh` -- `2,937` B, `89` L, SHA-256 `558b5f97fd2eaaccf9d0f520610e520344a7ff287037da9bd63395a107599c84`
- `scripts/run_p13_verification.py` -- `13,707` B, `333` L, SHA-256 `6402d6a5262eafcb450b8b34e89b3e431198f4dac990c6caaa8d00d2bc36fbc8`
- `scripts/generate_p13_figures.py` -- `38,040` B, `855` L, SHA-256 `baf23ebda853c10f548bf75453c885193028742e95cce6b11eefedac168c3863`
- `results/p13_master_verification_manifest.json` -- `9,695` B, `250` L, SHA-256 `bdeba5092ba07ba26226e57fbb38ca41d9967155e80548d08685ffa4ee0b76a9`
- `results/p13_figures_manifest.json` -- `1,514` B, `41` L, SHA-256 `30368e0ab8a5ae98252ca7479d7cea25aa88ac2fb6af2cdc56ce0a1ffa4879b8`

---

## 3. Nine-Script Reproducible Deterministic Verification Suite (`116` Independent + `28` Algebraic = `144/144` Checks)

Executed via `scripts/run_p13_verification.py` (nine pure-Python `stdout`-only failure-recording numerical and symbolic modules; zero Singular dependency; zero `--write-result` flags; zero inline `assert` crashes; pre-existing `results/verify_*.json` SHA-256 digests recorded prior to execution; two consecutive independent runs per script inside an isolated temporary directory; empty stderr on both runs; bitwise-identical raw and canonical JSON SHA-256; `scripts/__pycache__` absent). Suite aggregate SHA-256: `5229d35f28e71edca770081e352bfbb8b91c47a6123a7f70273c8e494821de9e`.

*(Numbering note, matching Appendix A.2 of `paper/main.tex`: Active scripts retain their original numbering `verify_01`--`verify_04` and `verify_06`--`verify_10` for checksum stability; exploratory slots `verify_05` and `verify_11`, which held classical 4D Kerr and charged-horizon benchmarks excised during single-platform $(0+1)$D scope consolidation, are intentionally retired and left unassigned.)*

| Script (`scripts/`) | Checks (Ind.+Alg.) | Script SHA-256 (prefix) | Result JSON (`results/`) | 2x Raw Output SHA-256 (full) | 2x Canonical SHA-256 (prefix) |
|---|---|---|---|---|---|
| `verify_01_equiv_map_local_lp_evap.py` | 31/31 (26+5) | `97d28e04ce70` | `verify_01_equiv_map_local_lp_evap.json` | `0c3ba2826a00a18eec32106783e44815732b2f85eb33d753ce582faf9b9b5d0a` | `2aba7208758f` |
| `verify_02_pfaffian_d6_leeyang_envelope.py` | 21/21 (19+2) | `750d3e270f10` | `verify_02_pfaffian_d6_leeyang_envelope.json` | `689e9b75890f4d74b50690bf403e386b1fae4f4ba1bcf5b972197685791aaea3` | `2a3744135775` |
| `verify_03_nonstar_3k3_mehler_stieltjes.py` | 22/22 (17+5) | `e1c8c11d71d2` | `verify_03_nonstar_3k3_mehler_stieltjes.json` | `48636d5689be59bf365b7020747e2fccc76f961c3178bf892beeae20060bd99c` | `8937d80cf29d` |
| `verify_04_valley_complex_scaling_galois.py` | 15/15 (14+1) | `f361f9824583` | `verify_04_valley_complex_scaling_galois.json` | `82a29d5ca6e2d6f7b36ba4cdbf7317620c16bf2f5b138892bb250839a30fbc60` | `7b800fd19572` |
| `verify_06_ch2_clocks_cocycle_bundle.py` | 12/12 (8+4) | `4ca372cf4348` | `verify_06_ch2_clocks_cocycle_bundle.json` | `b9053251009e1c8b839c2e764be5be211ea10f8e10d56fdcac2798581622bda8` | `bb41dfd76f06` |
| `verify_07_ch3_kms_susy_cs_sdp_k9.py` | 12/12 (8+4) | `1a129370023a` | `verify_07_ch3_kms_susy_cs_sdp_k9.json` | `c2048d1507ccd12de19ebf39bda937778db140d95471d4dc01c8e9b443d2c05e` | `21f62d9dc056` |
| `verify_08_ch4_hsmi_mourre_hypoelliptic_yukawa.py` | 9/9 (7+2) | `8648fa43fab1` | `verify_08_ch4_hsmi_mourre_hypoelliptic_yukawa.json` | `d367511849f08bd8093610d6034935aba368cb1607672ae30436bfaf367c1f6a` | `aef8df1de3a6` |
| `verify_09_ch5_pfaffian_4tier_s9_leeyang.py` | 9/9 (5+4) | `bd089fa93583` | `verify_09_ch5_pfaffian_4tier_s9_leeyang.json` | `2e775b1be9f55c0772fcf36a819ed7fd51c000ee5b8d24376aadbb017a8fc7d7` | `0f2a0d6edabf` |
| `verify_10_ch6_evap_rotkms_fuzzys3_berezin.py` | 13/13 (12+1) | `bae9b1bf9f4f` | `verify_10_ch6_evap_rotkms_fuzzys3_berezin.json` | `806b6cd966d17761cc91ec60f9c268177e10e8b9e1b8602d76a74db2973f1fbe` | `db4863580d0b` |

### Clean-Room Reproduction Commands

```bash
# 1. Verify all 9 pure-Python scripts (2x independent stdout-only runs vs. pre-existing JSONs)
python3 -B -W error scripts/run_p13_verification.py

# 2. Regenerate all 5 sequential vector PDF and 300 DPI PNG figures deterministically
python3 -B -W error scripts/generate_p13_figures.py

# 3. Rebuild the 134-page monograph twice (or 3x) via 4-pass deterministic pdflatex + BibTeX + OVER_535 + BIB_BIJECTION + PDF_SHA256
bash scripts/build_pdf.sh && bash scripts/build_pdf.sh

# 4. Clean-build Lean 4.36.0 auxiliary library (fresh .lake/build) and run kernel reflection + axioms audit (inside lean4/)
(cd lean4 && rm -rf .lake/build && lake build OSTQD_P13 OSTQD_P13.AxiomsCheck && lake env lean audit_lean_kernel.lean && lake env lean OSTQD_P13/AxiomsCheck.lean)

# 5. Verify all 52/52 Section 2 & Section 3 cryptographic digests and byte/line counts via sha256sum / wc
sha256sum paper/main.tex paper/main.pdf paper/references.bib PRIOR_ART.md requirements.txt scripts/* results/* lean4/FORMAL_TO_CLAIM_MAP.md lean4/OSTQD_P13.lean lean4/OSTQD_P13/*.lean lean4/audit_lean_kernel.lean lean4/CLEAN_BUILD_LOG.txt lean4/lean-toolchain lean4/lakefile.toml lean4/lake-manifest.json paper/figures/*
```

---

## 4. Lean 4.36.0 Clean-Build and Kernel Reflection Audit Summary (`lean4/OSTQD_P13`)

Recorded verbatim in `lean4/CLEAN_BUILD_LOG.txt`, audited by the bundled reflection script `lean4/audit_lean_kernel.lean`, and mapped declaration-by-declaration in the four-column table `lean4/FORMAL_TO_CLAIM_MAP.md`:

- **100% Unedited Raw Build Log (`lean4/CLEAN_BUILD_LOG.txt`)**: Captured directly from raw `stdout+stderr` (`104,955` B, `1,668` L, pure LF, `0` BOM) with zero manual header additions or post-processing. Accordingly, `lean4/CLEAN_BUILD_LOG.txt` preserves Lake's `8` native UTF-8 progress glyphs (`24` non-ASCII bytes) untouched, whereas every source file (`.tex`, `.bib`, `.py`, `.sh`, `.lean`), manifest (`.json`, `.toml`), and governance document (`PRIOR_ART.md`, `VERIFICATION.md`, `lean4/FORMAL_TO_CLAIM_MAP.md`) in the package is pure ASCII, pure LF, and `0` BOM.
- **Total Audited Public Auxiliary Declarations**: **340** (**254** theorems + **86** definitions/types; cumulative Papers 6--13 total **1,029**) across **6** core modules (**9** source files total, including `OSTQD_P13.lean`, `OSTQD_P13/AxiomsCheck.lean`, and `audit_lean_kernel.lean`):
  1. `MasterEquivalence`: `87` (`56` theorems / `31` defs; `261` audited kernel constants)
  2. `Z2LocalLPAndEvaporation`: `48` (`40` theorems / `8` defs; `236` audited kernel constants)
  3. `NonStar3K3AndStieltjes`: `49` (`40` theorems / `9` defs; `259` audited kernel constants)
  4. `SpectrumMourreGaloisValley`: `64` (`53` theorems / `11` defs; `415` audited kernel constants)
  5. `PfaffianLeeYangAndHaar`: `43` (`31` theorems / `12` defs; `143` audited kernel constants)
  6. `DynamicEvapRotKMSFuzzyS3`: `49` (`34` theorems / `15` defs; `247` audited kernel constants)
- **Unique Identifier & Kernel Reflection Bijection**: `340/340` exact `#print axioms` bijection verified via Lean 4 kernel `Environment` reflection (`AxiomsCheck.lean` and `audit_lean_kernel.lean`), `0` duplicate short names, **1,561** audited kernel constants total (`1,221` private/auxiliary kernel constants).
- **Axiom Purity & Clean Build**: Standard Lean foundations `{propext, Classical.choice, Quot.sound}` only; `0` `sorry`, `0` `admit`, `0` custom `axiom`, `0` `native_decide`/`unsafe`, `0` `partial` in verified modules (`OSTQD_P13/*.lean`); **`7,302`** Lake jobs, **`0 Replayed`**, **`0 warnings`**, **`0 errors`**.

---

## 5. Directly Reproducible Verification Metrics (Shipped Commands Only)

Every metric reported below is emitted directly by running the shipped commands listed in Section 3 (plus standard `sha256sum` / `wc` for the Section 2 and Section 3 cryptographic ledger; no excluded external audit scripts are cited):

- **4-Pass Deterministic PDF, BibTeX Bijection, Margin, and 2x Digest Build (`bash scripts/build_pdf.sh && bash scripts/build_pdf.sh`)**:
  - Output PDF: `134` pages (`2,064,262` B), with two consecutive independent runs printing identical `PDF_SHA256 = 80ca56ead234bdb934ed59864d1633640bd7a531d5985ad603981202e972589a`.
  - Direct end-of-script checks printed by `scripts/build_pdf.sh`: `BIB_CLEAN`, `ZERO_WARNINGS` (enforced fail-loud with exit `1` on any Pass-4 `Warning|Overfull|Underfull|Error|!`), `OVER_535 = 0 (max_xMax_pt = 532.926)`, and `BIB_BIJECTION = 302/302 (exact=1)`.
- **9-Script Reproducible Deterministic Python Suite (`python3 -B -W error scripts/run_p13_verification.py`)**:
  - `9/9` scripts verified (`all_scripts_verified = 1`), `144/144` checks passing (`116/116` independent numerical tests + `28/28` algebraic consistency checks), `0` stderr on both runs (`stderr_empty_both_runs = 1`), `2x` bitwise-identical raw stdout and canonical JSON digests matching pre-existing `results/verify_*.json` (`saved_json_untouched_by_script = 1`, `saved_json_pure_ascii = 1`, `saved_json_crlf_count = 0`), `scripts_pycache_exists = 0`, `run_cwd_leftovers = []`, suite aggregate SHA-256 `5229d35f28e71edca770081e352bfbb8b91c47a6123a7f70273c8e494821de9e`.
- **5-Figure Deterministic Generator (`python3 -B -W error scripts/generate_p13_figures.py`)**:
  - `5/5` sequential figures (`10/10` `.pdf` and `.png` files, `fig1`--`fig5`) matching all byte counts and SHA-256 digests in `results/p13_figures_manifest.json` (SHA-256 `30368e0ab8a5ae98252ca7479d7cea25aa88ac2fb6af2cdc56ce0a1ffa4879b8`).
- **Lean 4.36.0 Clean Build, Kernel Reflection, and Axioms Audit (`cd lean4 && rm -rf .lake/build && lake build OSTQD_P13 OSTQD_P13.AxiomsCheck && lake env lean audit_lean_kernel.lean && lake env lean OSTQD_P13/AxiomsCheck.lean`)**:
  - Clean build (`7,302` Lake jobs; `0 Replayed`, `0 warnings`, `0 errors`; zero info messages across the six core modules and root `OSTQD_P13`, plus the `340` intentional `#print axioms` info lines emitted by `OSTQD_P13/AxiomsCheck.lean`, matching `lean4/CLEAN_BUILD_LOG.txt`), `SUMMARY total_all_consts=1561 total_public_decls=340 (theorems=254, defs_types=86) nonstandard_axiom_hits=0`, `BIJECTION kernel_pub=340 axioms_check=340 missing_in_AC=0 extra_in_AC=0 dup_in_AC=false dup_short_names=0`, and `AXIOMS_UNION [propext, Classical.choice, Quot.sound]`.
- **Cryptographic Inventory Verification (`sha256sum` / `wc -c` / `wc -l`)**:
  - All `52/52` cryptographic SHA-256 entries listed in Sections 2 and 3 (`34` Section 2 frozen artifacts + `18` Section 3 scripts/result JSONs) are directly verifiable on disk via standard `sha256sum`, `wc -c`, and `wc -l`.

---

## 6. Explicit Catalog of Remaining Open Nonperturbative Frontiers and Mathlib4 Boundaries

To ensure transparent continuity for subsequent research, we catalog every genuine open nonperturbative and infinite-dimensional gap not closed in this monograph (matching Table 16 and Table 18 of `paper/main.tex` and Section 0 of `lean4/FORMAL_TO_CLAIM_MAP.md`):

1. **Equivalence Map, Bare Local LP, Evaporation & Singlet ETH (Section 2)**:
   - Untruncated $M\to\infty$ 9-matrix 16F continuous-time local LP closure and bare $m=0$ single-trace $\kappa_4^{\mathrm{QM}}=O(1/N^2)$ inside the non-convex $\mathfrak{g}_0$ core and at low temperature $T\ll\lambda^{1/3}$;
   - Interacting bare $SO(9)\times SU(N)$ singlet multi-time free ETH beyond representation-theoretic $Q_{12}$ vanishing and conditional H1--H3 reductions;
   - Microscopic scattering derivation of the planar 't Hooft $N^2$ EOS and isolated evaporation rates $(\dot\beta_k, \dot N)$ directly from $S_{\mathrm{BFSS}}$;
   - Infinite-dimensional weak-operator emergence of unlabeled local factors $\mathcal{M}_{\mathrm{obs}}$ and measurable direct-integral thermal-bundle transport directly from untruncated 16F $S_{\mathrm{BFSS}}$.
2. **Small-$\Omega_{\mathrm{reg}}$ Phase I KMS Existence & Auxiliary-Bath-Free $\Delta_B=1/10$ (Section 3)**:
   - Unconditional $\Omega_{\mathrm{reg}}\to 0^+$ existence of non-confining Phase I large-$N$ 16F KMS states (and existence of bare $\Omega_{\mathrm{reg}}=0$ finite-moment excited virial states);
   - Continuous noncommutative Gauss--Stieltjes lift to matrix operator moments and outer-saddle / physical-entropy UB certification;
   - Low-temperature quantum non-star forest bound $\Phi_{\mathrm{sph}}\ge 4.5\ln r$ and auxiliary-bath-free IMSY scaling ($\Delta_B=1/10$);
   - Unbounded non-convex bare pure-phase Duhamel radial susceptibility $\chi_{\mathrm{rad}}^{\mathrm{Duh}}=O(1)$.
3. **Continuum Type $\mathrm{III}_1$ HSMI & Interacting Multi-Matrix Spectrum (Section 4)**:
   - Strict interacting continuous-spectrum Type $\mathrm{III}_1$ half-sided modular inclusion on bare 16F BFSS thermal states;
   - Pure absolute continuity $\sigma_{\mathrm{sc}}(H_{\mathrm{BFSS}})=\emptyset$ and absence of embedded eigenvalues for the full 9-matrix coupled dynamical Hamiltonian (plus the physical non-local 2D valley tail);
   - Full arithmetic and complex geometric Galois surjectivity $\mathrm{Gal}_{\mathbb{Q}(X)}P(t^2)=\mathrm{Gal}_{\overline{\mathbb{Q}}(X)}P(t^2)=\mathrm{Gal}_{\mathbb{C}(X)}P(t^2)=W(D_{8d})$ strictly for **$N\ge 6$** (Conjecture 1; with both arithmetic and geometric equality for $N=3$ [$m=64$], $N=4$ [$m=120$], and $N=5$ [$m=192$] alongside exact $N=2$ $S_3\times C_2$ [order $12$] proved unconditionally and real Hermitian simple-spectrum loop root permutations proved strictly trivial in Theorem 10(b), cleanly distinct from local contractible-ball $U(1)^m$ real-loop eigenline holonomies);
   - Essential self-adjointness on singular gauge-orbit spaces and unbounded Mourre closure.
4. **Finite-$\beta$ Large-$N$ 16F Matsubara Pfaffian Phase (Section 5)**:
   - Nonperturbative control across the **large-$N$ Lee--Yang guarantee-loss regime $T/\lambda^{1/3}\lesssim N^{8/27}\to\infty$** (not merely fixed-$N$ $T\lesssim 1$), where fixed-background complex-coupling zeros pinch inside $|z_{\mathrm{LY}}|\le 1$;
   - Optimal constant, limit existence, and cutoff-uniformity for $N^{2/9}R_N$;
   - Continuum Fredholm Pfaffian reweighting penalty in the low-$T$ 10D Type IIA D0-brane black-hole phase beyond finite Matsubara cutoffs $m_{\mathrm{cut}}$.
5. **Dynamic Evaporation, Rotating KMS, Fuzzy Shells & 10D Holographic Target (Section 6)**:
   - Bare non-autonomous 16F MLSI generator closure, dynamical derivation of $h$ ($\operatorname{Lip}(h)<1$) with uniform time-interval control for evaporating membrane shells, and bare $L^2(\mathbb{R}^{9(N^2-1)})$ weak-Poincare algebraic decay beyond the quarantined Tier III 1D radial $t^{-9/2}$ Witten--Fokker--Planck proxy (Appendix B.2);
   - Complementary four-plane fluctuation modes (which can grow for $n\le 1+2(q/p)^2$), $n\ge 6$ exceptional ratios, and nonlinear evolution of rotating fuzzy $S^3_n$;
   - Stabilization of bare $\Omega_{\mathrm{reg}}=0$ rotating $H_{\mathrm{BFSS}}-\Omega_{\mathrm{rot}}J$ ($\Omega_{\mathrm{rot}}\neq 0$) unboundedness along flat Cartan valleys (and proving continuous $S(\omega)>0$ on $(0,m\Omega_{\mathrm{rot}}]$);
   - Microscopic emergence of the **10D Type IIA D0-brane black-hole geometry** directly from bare BFSS (while compactified 4D emergent gravity / classical 4D Kerr lies outside this monograph and is deferred to a separate study).
6. **Five Infinite-Dimensional Libraries Absent from Mathlib4 `v4.36.0` (Appendix A, Table 18)**:
   - (i) Von Neumann factor classification & direct-integral bundles; (ii) noncommutative $L^p$ preduals, infinite-dim QOT & continuous-time local LP semigroups; (iii) unbounded Tomita--Takesaki modular theory & interacting Type $\mathrm{III}_1$ HSMI; (iv) unbounded Schrodinger / Mourre scattering, nonperturbative KMS & Fredholm Pfaffians; (v) 10D Type IIA D0-brane holographic emergence & abstract 4-manifold Donaldson--Freedman topology.
