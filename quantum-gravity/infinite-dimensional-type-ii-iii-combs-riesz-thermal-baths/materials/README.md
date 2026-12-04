# Research materials

**Infinite-Dimensional Type II/III Relative-CPL Rigidity, Multi-Step Process-Tensor Combs, Covariant Operator-Valued Riesz Decompositions, and Large-N_BH Planar Yang–Mills–Yukawa Effective Thermal Baths**

Yohtaro Soga · December 4, 2026

[Research overview](../README.md) · [English reading guides](https://gawakkyu0603-bit.github.io/physics/en/quantum-gravity/ostqd-typeiii-comb-sym-bath/index.html)

| Resource | Contents |
| --- | --- |
| [Manuscript (PDF)](paper/main.pdf) | 40 pages, 102 cited references in the supplied build. |
| [LaTeX](paper/main.tex) · [Bibliography](paper/references.bib) · [Build script](scripts/build_pdf.sh) | Original text, four vector PDF figures, and portable build script. |
| [Lean project](lean4/README.md) · [Kernel and axiom log](lean4/VERIFICATION_LOG.txt) | 66 audited declarations across five substantive modules in the supplied Lean 4.36.0 record. |
| [Numerical code](scripts/verify_typeIII_comb_sym_bath.py) · [Pinned dependencies](scripts/requirements-lock.txt) · [Recorded results](docs/numerical_verification.json) | N1–N5; 10,108 scientific numeric fields, plus two metadata fields. |
| [Prior literature](PRIOR_ART.md) · [Verification scope](VERIFICATION.md) · [SHA-256 checksums](SHA256SUMS) | Scientific attribution, formal and analytical boundaries, and published file identities. |

## Reproduction

Work in a copy: the audit regenerates JSON and (unless disabled) the original plots. The supplied reproducibility record specifies Python 3.14.7, NumPy 2.4.2, SciPy 1.17.1 and Matplotlib 3.10.8.

```sh
python -m pip install -r scripts/requirements-lock.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=0 PYTHONDONTWRITEBYTECODE=1 python scripts/verify_typeIII_comb_sym_bath.py
```

Add `--no-figures` to regenerate the JSON without writing plots. Use the pinned Lean project and elan from `lean4/`:

```sh
lake exe cache get
lake build OSTQD_TYPEIII_COMB
lake env lean OSTQD_TYPEIII_COMB/AxiomCheck.lean
```

From the materials directory, with a suitable TeX installation, run `bash scripts/build_pdf.sh`. Use the stable [public PDF](https://gawakkyu0603-bit.github.io/physics/downloads/ostqd-typeiii-comb-sym-bath.pdf) for citation. The supplied verification record is not an independent reproduction by the site builder. The original scientific content and contribution disclosures are retained.
