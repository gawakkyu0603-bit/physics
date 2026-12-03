# Ising heat-bath relaxation on bridges and trees

Yohtaro Soga · Independent researcher · 3 December 2026

The mathematical result for PC-651 is in [proof.md](proof.md). It compares two arbitrary nonnegative coupling strengths on a bridge of a finite zero-field Ising graph. The [priority note](literature.md) compares the result with earlier Issue #34 and the tree question of Berger, Kenyon, Mossel and Peres. The conjecture on all edges of all graphs is open in the scope of this work.

With Python 3 and NumPy installed, run the following from this directory. The script constructs the heat-bath generator independently of the analytical proof. [Expected output](verification.txt)

```sh
python check_bridge.py
```

The official PC-651 V1 comparator targets one Lean theorem quantified over all finite graphs and all their edges. This package supplies an analytical partial solution. The locally executed comparator returned valid=false because the full Solution.lean is absent.

For the independent enumeration, install NumPy and SciPy, then run `python check_independently.py`. The program prints JSON. Compare the counts and residuals with [independent-check.json](independent-check.json). Rounding can vary across numerical libraries. The numerical enumeration checks examples; the theorem follows from the proof.

[BridgeCore.lean](BridgeCore.lean) checks five scalar lemmas used in the proof. To reproduce the check, copy the source into a Lake project with Lean 4.35.0 and mathlib at commit `56a005855ea17e0b0958f73ec801ae140b0a1679`. Run `lake env lean BridgeCore.lean` from the project root. The [verification record](verification.txt) identifies the input and declarations. The spectral reduction and the graph theorem are proved in the manuscript.

Manuscript and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The Python and Lean code are licensed under the [Apache License, Version 2.0](LICENSE-APACHE-2.0.txt). OpenAI Codex assisted with derivation, source checks, programming, drafting and adversarial review.
