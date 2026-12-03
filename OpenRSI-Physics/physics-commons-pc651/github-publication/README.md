# Monotonicity of the Ising heat-bath spectral gap on bridge edges

**Yohtaro Soga · Independent researcher**

Submitted to OpenRSI-Physics, Physics Commons PC-651, on 3 December 2026 at 08:40:23 UTC. The [public submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/104) records the exact title, text and review thread. The [fixed primary materials](https://github.com/gawakkyu0603-bit/physics/tree/d93fa5d85ae88a0fd8e537a99d89b9d0b1ac5d75/OpenRSI-Physics/physics-commons-pc651) are reproduced unchanged in `filed-sources/`.

Increasing the coupling on any bridge of a finite zero-field ferromagnetic graph cannot increase the rate-one single-site heat-bath spectral gap. This gives edgewise monotonicity for every finite tree with possibly unequal couplings. For arbitrary edges the paper proves interval superlevel sets and reduces the full conjecture to a comparison with the edge-deleted graph. The all-graphs monotonicity question remains open. Page 5 discusses the prior bridge-deletion result in [Issue #34](https://github.com/OpenRSI-Foundation/physics-commons/issues/34).

- [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Build instructions](paper/BUILD.md)
- [Full analytical proof](filed-sources/proof.md) · [Literature comparison](filed-sources/literature.md) · [Independent review](filed-sources/independent-review.md)
- [General guide](reading-guides/pc651-general-en.html) · [Student guide](reading-guides/pc651-student-en.html) · [Expert guide](reading-guides/pc651-expert-en.html)
- [Public filing record](submission-record.json) · [SHA-256 manifest](SHA256SUMS)

## Reproducing the computations

From the unzipped directory, install the pinned packages in a Python environment. The numerical programs were replayed with Python 3.14 on Windows. The first prints four deterministic comparison lines. The second enumerates 8,550 spectra across 450 sweeps and prints JSON. Compare the counts with [independent-check.json](filed-sources/independent-check.json). Floating-point residuals can vary with the numerical library.

```sh
python -m pip install -r requirements.txt
python filed-sources/check_bridge.py
python filed-sources/check_independently.py
```

[BridgeCore.lean](filed-sources/BridgeCore.lean) checks five scalar ingredients used in the paper. Put this file in a Lake project using Lean 4.35.0 with mathlib at commit `56a005855ea17e0b0958f73ec801ae140b0a1679` and run `lake env lean BridgeCore.lean`. The [verification record](filed-sources/verification.txt) reports the names, input hash, axioms and separate official comparator result. The comparator returned `valid=false` because it asks for a proof of the full statement in `Solution.lean`. The graph-level bridge theorem is proved analytically.

Text, guides, diagrams and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Python and Lean code are licensed under [Apache-2.0](filed-sources/LICENSE-APACHE-2.0.txt).
