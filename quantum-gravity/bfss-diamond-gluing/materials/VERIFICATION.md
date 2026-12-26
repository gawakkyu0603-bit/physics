> **Manuscript build.** The accompanying [PDF](paper/main.pdf) has 111 pages and SHA-256 `31528337ad396c0d4ddfcf58df592410861fcb744dc5398d85eb4cb75596fac9`. Its bibliography and internal cross-references were checked after typesetting. The verification record below accompanies the earlier source build. Its pagination, build digests and run counts apply to that build. Use [SHA256SUMS](SHA256SUMS) for the present files.

# Reproducibility, Formal Verification, and Cryptographic Audit Ledger

This document records the complete deterministic verification, machine-checked Lean 4.36.0 auxiliary library build, four-pass publication PDF build, and cryptographic SHA-256 audit ledger for:

*Nonperturbative Spectral, Convex-Bootstrap, Pfaffian, and Multi-Overlap Gluing Architecture in Sixteen-Supercharge $SU(N)$ BFSS Matrix Quantum Mechanics* (`paper/main.pdf`, `110` pages, `1,930,469` bytes, `206/206` exact BibTeX bijection, `ZERO_WARNINGS`, `BIB_CLEAN`, `OVER_535 = 0` with `max_xMax_pt = 532.929` pt and 150-DPI pixel scan `OVER_535_PAGES = 0` with `max_ink_pt = 533.28` pt, `72/72` embedded fonts, `52/52` contiguous numbered equations, `46/46` clean outlines, Abstract fitting cleanly on page 1, two-run bitwise-identical PDF SHA-256 `3aab5148d773e4345cf8fb3a045b3016393b573b086d213938b8fbfcbef8d481`).

---

## 1. Execution Environment, Determinism Controls, and Build-Intermediate Policy

- **Operating System & Kernel**: Linux x86_64 (Ubuntu 24.04 LTS on WSL2)
- **Python Runtime & Exact Pinned Packages (`requirements.txt`)**: Python `3.12.3` invoked via `sys.executable -u -B -W error` (strict warning-as-error mode, zero `.pyc` caches, single-threaded BLAS/OMP: `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `NUMEXPR_NUM_THREADS=1`, `PYTHONHASHSEED=0`), pinned with exact `==` versions in `requirements.txt` (`numpy==2.2.6`, `scipy==1.17.1`, `mpmath==1.3.0`, `sympy==1.13.1`, `matplotlib==3.10.1`, `cvxpy==1.9.4`, `clarabel==0.11.1`, `qics==1.1.3`). Zero `networkx` or external CAS dependencies. Bitwise floating-point reproducibility of JSON outputs holds strictly on this pinned toolchain and BLAS stack.
- **Theorem Prover & Library Pin**: Lean `v4.36.0` (`leanprover/lean4:v4.36.0`), Mathlib4 `v4.36.0` (`lean4/lake-manifest.json`), native Lean 4 `module` system, with bundled standalone kernel `Environment` reflection auditor at `lean4/audit_lean_kernel.lean` and archived reflection output at `lean4/KERNEL_AUDIT_LOG.txt`.
- **Typesetting Toolchain & `paper/` Intermediate-File Policy**: TeX Live 2023/Debian (`pdflatex`, BibTeX 0.99d, `SOURCE_DATE_EPOCH=1700000000`, `FORCE_SOURCE_DATE=1`, `TZ=UTC`, `LC_ALL=C`), 4-pass deterministic build (`scripts/build_pdf.sh`). Generated LaTeX/BibTeX build intermediates (`paper/main.aux`, `paper/main.bbl`, `paper/main.blg`, `paper/main.log`, `paper/main.out`) are retained locally on disk immediately following `scripts/build_pdf.sh` so that bibliography bijection (`main.bbl`, `main.blg`), bookmark hygiene (`main.out`), and zero-warning diagnostics (`main.log`) can be audited directly without re-running TeX; they are explicitly excluded from the tracked source cryptographic inventory below because they are deterministically regenerated from `paper/main.tex` and `paper/references.bib` by `bash scripts/build_pdf.sh`.
- **Verification Hygiene**: All 11 verification scripts are strictly `stdout`-only (zero disk writes, zero `--write-result` flags, zero inline `assert` crashes, zero AST literal booleans), executed inside an isolated `tempfile.TemporaryDirectory()` by `scripts/run_p14_verification.py` against pre-existing `results/verify_*.json` digests with `scripts/__pycache__` strictly absent (`scripts_pycache_exists == 0`). All Python, TeX, BibTeX, Shell, Lean source, JSON, and Markdown files are pure ASCII, pure LF, and 0 BOM (except the unedited raw `lean4/CLEAN_BUILD_LOG.txt`, which preserves Lake's native UTF-8 progress glyphs verbatim). All 7 generated figure PDFs carry neutralized Matplotlib metadata (`Creator: Matplotlib`, `Producer: Matplotlib`, `CreationDate: None`). All Markdown tables pass `pandoc -f gfm+tex_math_dollars` with zero GFM table pipe errors.

---

## 2. Frozen Artifact Cryptographic Inventory (Verified Against Disk)

### 2.1 Monograph, Bibliography, Figures, Companion Reports, and Environment Pin

- `requirements.txt` -- `330` B, `10` L, SHA-256 `5c895321028aec9e7ed4fde989124ac5fa84ab35537f31c4b59f3b167cea3e0b` (pure ASCII, LF, 0 BOM)
- `paper/main.tex` -- `532,407` B, `2,270` L, SHA-256 `fca4db0915a3996fab2530b1bdcd53889511ef6cb8d88213045decea510ba1be` (pure ASCII, LF, 0 BOM)
- `paper/references.bib` -- `85,134` B, `2,430` L, SHA-256 `5b16942bd105c6fd514e4a30612ee1d42de30b58f6fb6cef1de1971702b47fd0` (`206/206` bijection, pure ASCII, LF, 0 BOM)
- `paper/main.pdf` -- `1,930,469` B, `110` pp., SHA-256 `3aab5148d773e4345cf8fb3a045b3016393b573b086d213938b8fbfcbef8d481` (2x bitwise-identical, `72/72` embedded fonts, `52/52` numbered equations, `46/46` clean outlines)
- `PRIOR_ART.md` -- `43,568` B, `72` L, SHA-256 `a7fd19a3e488749ac691dc5a85dd14809114ca27b1034c6bf1113483146bacf5` (pure ASCII, LF, 0 BOM)
- `paper/figures/fig1_k_ge_3_diamond_gluing_petz_firewall.pdf` -- `36,824` B, SHA-256 `9f406579fda8279c3634dfef9cc9c9b2ae748cc1d7335ecefc34edb8399d6aca`
- `paper/figures/fig1_k_ge_3_diamond_gluing_petz_firewall.png` -- `453,232` B, SHA-256 `9ce48165b5f9adece14cd72e800a6fadfb3cc80ca8b5d41e940c99aececed02f`
- `paper/figures/fig2_kms_sdp_corridor_imsy_farkas.pdf` -- `37,087` B, SHA-256 `f4aa4aa4ef318b7295b2bd2ffedbe322148646c16c50e759cbd05ddc2db9e1ea`
- `paper/figures/fig2_kms_sdp_corridor_imsy_farkas.png` -- `346,151` B, SHA-256 `a6aa496a35e54e0db43b876653d5d8aacad15e794916bfb39ab2897291e7c432`
- `paper/figures/fig3_galois_mourre_pieri76_lanczos.pdf` -- `38,899` B, SHA-256 `ac1f1e84a8e31cb224a0a2dc14513bf138f64172d8a17a1b944630bceb28a424`
- `paper/figures/fig3_galois_mourre_pieri76_lanczos.png` -- `314,351` B, SHA-256 `d34721a3ce1eb0bc27d41eb680c1a9f4fec2af723ea999991dcd3c4ff8d8d927`
- `paper/figures/fig4_pfaffian_dual_opencaps_hmc.pdf` -- `44,149` B, SHA-256 `049612f773e719c6e0573ec4723fe5aeb744576ae932d752077d14a2e6ffb58a`
- `paper/figures/fig4_pfaffian_dual_opencaps_hmc.png` -- `370,536` B, SHA-256 `77ddbf8e4bed97cd83f1e0aa1b11fbe8d1557bdef3ed2fbdd4939de6a61201cc`
- `paper/figures/fig5_rotating_fuzzys3_and_muckenhoupt_a2.pdf` -- `42,146` B, SHA-256 `9bc4ac0cff609e99283e439f041f9288a155839272dfdd4095e1b57e0c273314`
- `paper/figures/fig5_rotating_fuzzys3_and_muckenhoupt_a2.png` -- `380,489` B, SHA-256 `45b7515523cb3bcc6723ea231c628a10c7bb2aa338865ac620565c7110f2a6d4`
- `paper/figures/fig6_4tier_epistemic_dag_branching_map.pdf` -- `57,857` B, SHA-256 `f4e36c73a3380c7446f95c413f6e08082f481ad24f0ae4d35e64099d4e5ac7e0`
- `paper/figures/fig6_4tier_epistemic_dag_branching_map.png` -- `521,133` B, SHA-256 `401f42b9b493b02887b0cb0d1c8f530e2da890054d12bbf5090acbe381360aa0`
- `paper/figures/fig7_bandshell_onset_collar_evap.pdf` -- `60,513` B, SHA-256 `f6bf7b882c03bc639de4a3d409a09d1b6aba0bd248ac6c5394734fdecef37736`
- `paper/figures/fig7_bandshell_onset_collar_evap.png` -- `733,018` B, SHA-256 `ac58479502d6988d16b167f9b754dd7afeb8823c18018e9245dd454792e9d89e`

### 2.2 Machine-Checked Auxiliary Lemmas in Lean 4.36.0 (`lean4/OSTQD_P14`)

- `lean4/lean-toolchain` -- `25` B, `1` L, SHA-256 `582a63f8f9c5128067b688778c1051cf1464c3ca9d57b9325025c051c29b774a`
- `lean4/lakefile.toml` -- `236` B, `11` L, SHA-256 `eb24252e5739b52c3f3a77e3e88da54a8993b6517b7cd5d2c3ce13551d5aebad`
- `lean4/lake-manifest.json` -- `3,155` B, `96` L, SHA-256 `1c4b177f80a25c5d3f9b6d0dc33693adff34f6ebe7786e7e4a8ec164e366ef8b`
- `lean4/CLEAN_BUILD_LOG.txt` -- `27,097` B, `389` L, SHA-256 `2218bc2dd147c6c043369c0d16d8b0da075e04bf1f507f20f946ed7e654f1baf` (100% raw unedited clean-build log; `7,122` jobs, `0 Replayed`, `0 warnings`, `0 errors`)
- `lean4/KERNEL_AUDIT_LOG.txt` -- `971` B, `10` L, SHA-256 `593eba5924e14a09ee74abe00a428f86a79a895e13a7043382652fe94cf38d71` (verbatim `lake env lean audit_lean_kernel.lean` kernel reflection output)
- `lean4/audit_lean_kernel.lean` -- `6,861` B, `170` L, SHA-256 `5afa39450aa501ecf45c399b37fd152d11cad07eaa71843418278278ed156cff`
- `lean4/FORMAL_TO_CLAIM_MAP.md` -- `75,496` B, `160` L, SHA-256 `87d46bd3b1c521f0c2c0690268fe71766905f78759045b2ed784762606544f02` (`152/152` exact 4-column map, 0 GFM pipe errors)
- `lean4/OSTQD_P14.lean` -- `8,447` B, `109` L, SHA-256 `822572904b36d98cd7bed8d92793e8b316eb75ee7288cabd0494d541a8ca8c1a`
- `lean4/OSTQD_P14/AxiomsCheck.lean` -- `14,594` B, `177` L, SHA-256 `ff8e8b49ade5e5daed654b26ef2d8c16f30b3b852854809411752b11180d2748`
- `lean4/OSTQD_P14/DiamondGluingAndQRF.lean` -- `65,987` B, `1,308` L, SHA-256 `f16a81d9e91486c853158d3a78b287b77026e58280717407c05198422762c0cf`
- `lean4/OSTQD_P14/KMSSDPAndThermodynamics.lean` -- `125,400` B, `2,296` L, SHA-256 `be00aa018a978afe51945b258ab16fca5a665c95a2847241a870e354fddb61ed`
- `lean4/OSTQD_P14/GaloisMourreAndCascade.lean` -- `54,173` B, `1,031` L, SHA-256 `b62c1f5e14d3cb62c77c0e6b64ca540aa3002a1488f64fb58f910e41be208d01`
- `lean4/OSTQD_P14/PfaffianOpenCapsAndPhase.lean` -- `46,306` B, `878` L, SHA-256 `c0a13acc140aed261299cc8921de55782a279b28fac9c51a1661a2b51d142064`
- `lean4/OSTQD_P14/WeakPoincareA2AndFuzzyS3.lean` -- `77,085` B, `1,396` L, SHA-256 `167affdad45d080ebfcc4e9d789e05ff38a27f6cc07d073185dec46b75e6acbb`
- `lean4/OSTQD_P14/MicroscopicATGAndNoGo.lean` -- `25,731` B, `462` L, SHA-256 `0f21817658862d625c4e4e385eac292aaa8c8ca2afa35b9d64978e9b6542616a`
- `lean4/OSTQD_P14/EpistemicConjecturesAndIntegrity.lean` -- `112,567` B, `2,011` L, SHA-256 `539fba77ce14d732e036dcd232dda83816608d758a132e04604e5f6af7f20bd7`

### 2.3 Build Script, Deterministic Runner, Figure Generator, and Manifests

- `scripts/build_pdf.sh` -- `2,950` B, `90` L, SHA-256 `5ede055c95fcfcc8918d670ee6bc55dd85c47d4a1721c6866cc257b4a3cc2d21`
- `scripts/run_p14_verification.py` -- `13,741` B, `352` L, SHA-256 `779d88fb991961b012002ed09364f7248c4da0c98d8b2d0a2eccd192b33b6b7d`
- `scripts/generate_p14_figures.py` -- `49,763` B, `1,073` L, SHA-256 `ae37140b34b9f9cafffb7ad3ecb7344493230c7b8d1d94d37c97e4bbca096c6f`
- `results/p14_master_verification_manifest.json` -- `10,828` B, `268` L, SHA-256 `7301d53b40632452532842297b413a2b9c54bbe6eb5cfae3e612f1020bbf7a68`
- `results/p14_figures_manifest.json` -- `2,127` B, `55` L, SHA-256 `9f787c91aa15faab9a1d90e01e379c4d9567292ecd4adf48baadf34569323ab9`

---

## 3. Eleven-Script Reproducible Deterministic Verification Suite (`59` Independent + `17` Algebraic = `76/76` Checks)

Executed via `python3 -u -B -W error scripts/run_p14_verification.py` (11 pure-Python `stdout`-only scripts, 2 independent runs inside isolated `TemporaryDirectory`, `scripts/__pycache__` absent, empty stderr on both runs, bitwise-identical raw and canonical SHA-256). Suite aggregate SHA-256: `78ca7d1bf9a0650d8568e54024693f5660ad75469bfcfff699a1da9f2210e7a7`.

| Script (`scripts/`) | Checks (Ind.+Alg.) | Script SHA-256 (12) | Result JSON (`results/`) | 2x Raw Output SHA-256 (full) | 2x Canonical (12) |
|---|---|---|---|---|---|
| `verify_01_bgind_feshbach_ws_ktheory.py` | 8/8 (6+2) | `e5474cffc80e` | `verify_01_bgind_feshbach_ws_ktheory.json` | `d9ed48d5a4c36ec8187d556436454e78a3ab1d67b93b23749e1cb34f3e29eb37` | `1af1f44b5720` |
| `verify_02_k_ge_3_diamond_gluing_oaqec.py` | 7/7 (5+2) | `4247c99d9308` | `verify_02_k_ge_3_diamond_gluing_oaqec.json` | `e02f1228c919f28208e85436df6beab7ea91c36f5a29fa1152f859561231a9eb` | `404e04e782cb` |
| `verify_03_kms_carleman_duhamel_pb.py` | 6/6 (3+3) | `60e66ea291f0` | `verify_03_kms_carleman_duhamel_pb.json` | `15e8611cba029780bb460f421e11633e1cc362efc7202e80bac4ead3bb34df9a` | `684cda440468` |
| `verify_04_full9mat_kms_sdp_imsy.py` | 7/7 (6+1) | `b9f754aad3da` | `verify_04_full9mat_kms_sdp_imsy.json` | `658ce82ad14770848904f42cad562173605433e98c000e5ac5aced606eafc5f1` | `93ced4506e84` |
| `verify_05_galois_allN_esa_mourre.py` | 9/9 (8+1) | `6034621927b3` | `verify_05_galois_allN_esa_mourre.json` | `026674e5f96197ede39b64ad2e75946b467a74b46a7edda99edeeeda3a17c286` | `eae0e6e22a30` |
| `verify_06_entangled_pieri76_cascade_lanczos.py` | 10/10 (9+1) | `99bbb056fd8b` | `verify_06_entangled_pieri76_cascade_lanczos.json` | `a3f2dd677ca34e1510d1cb3eda8fcea621d86b01bb069c07a875c2687a20fde1` | `3dd806e9ce89` |
| `verify_07_pfaffian_uv_monodromy_opencaps.py` | 7/7 (6+1) | `9f75097be9d7` | `verify_07_pfaffian_uv_monodromy_opencaps.json` | `8b2ba5c4d3c49ef1b905ffc4d1beebec48ef36fa927e3152ba25ee9aaee9b501` | `6342f38e42f8` |
| `verify_08_thermal_hmc_phase_cumulant.py` | 5/5 (4+1) | `9d0e060bdd89` | `verify_08_thermal_hmc_phase_cumulant.json` | `3c540f34e6bf20d7b35c6f875615b00cf1b6e04140b011c3699c732d347181a6` | `1a2147f6edcc` |
| `verify_09_weak_poincare_a2_fuzzys3.py` | 6/6 (5+1) | `d7d59a91b681` | `verify_09_weak_poincare_a2_fuzzys3.json` | `73b7a34f2a994f977bd50da76ef63fa85acb43a60577f1df7663880668a25e16` | `eb1cee09d9c4` |
| `verify_10_epistemic_4tier_branching_dag.py` | 5/5 (2+3) | `2e7b80bb4202` | `verify_10_epistemic_4tier_branching_dag.json` | `f7436f442798c63907d412a83f9aa581aaf6a5412629a4a3ab80b75468f5afad` | `e16014d02f5f` |
| `verify_11_continuum_gluing_metastable_evap.py` | 6/6 (5+1) | `c095bc91ba96` | `verify_11_continuum_gluing_metastable_evap.json` | `554bfda54b682ed37c0d8e9fc32feb278ce1ca6362068574aaf01d76cc0fed16` | `06aaf1f5b340` |

---

## 4. Lean 4.36.0 Kernel Reflection & Clean-Build Summary

- **Clean Build Command**: `cd lean4 && rm -rf .lake/build && lake build OSTQD_P14 OSTQD_P14.AxiomsCheck 2>&1 | tee CLEAN_BUILD_LOG.txt`
- **Build Totals**: `7,122` Lake jobs completed, `0 Replayed`, `0 warnings`, `0 errors`.
- **Kernel Reflection Command**: `cd lean4 && lake env lean audit_lean_kernel.lean 2>&1 | tee KERNEL_AUDIT_LOG.txt`
- **Kernel Totals**: `858` total audited kernel constants across `7` core modules; `152` public user declarations (`109` theorems + `43` definitions/types/instances; cumulative BFSS-series total `1,029 + 152 = 1,181` across the present work and its immediate predecessor companion Lean modules); exact `152/152` bijection with `OSTQD_P14/AxiomsCheck.lean` (`missing_in_AC=0`, `extra_in_AC=0`, `dup_in_AC=false`, `dup_short_names=0`) and `lean4/FORMAL_TO_CLAIM_MAP.md`; `0` short-name collisions across all `122` frozen prior companion `.lean` source files (`2,092` explicit short declaration names) and all `143` prior repository `.lean` files (`3,173` explicit short declaration names); exact 56-node / 113-edge 7-tier registered DAG parity with `verify_10`; `AXIOMS_UNION [propext, Classical.choice, Quot.sound]` (`nonstandard_axiom_hits=0`).

---

## 5. Clean-Room Reproduction Commands

```bash
# 1. Verify all 11 deterministic pure-Python scripts (2x independent stdout-only runs vs frozen JSONs)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 \
  python3 -u -B -W error scripts/run_p14_verification.py

# 2. Regenerate all 7 vector PDF and 300 DPI PNG figures deterministically (2x bitwise check)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 \
  TZ=UTC LC_ALL=C.UTF-8 SOURCE_DATE_EPOCH=1700000000 \
  python3 -u -B -W error scripts/generate_p14_figures.py

# 3. Rebuild the 110-page monograph twice via 4-pass deterministic pdflatex + BibTeX + OVER_535 + BIB_BIJECTION
bash scripts/build_pdf.sh && bash scripts/build_pdf.sh

# 4. Clean-build Lean 4.36.0 auxiliary library (fresh .lake/build) and run kernel reflection audit
cd lean4 && rm -rf .lake/build && lake build OSTQD_P14 OSTQD_P14.AxiomsCheck \
  && lake env lean audit_lean_kernel.lean && lake env lean OSTQD_P14/AxiomsCheck.lean
```
