# Reproducing the rank-one weighted forest calculation

The theorem covers every number of columns for four rows. Its finite proof and references are in [proof.md](proof.md) and [sources.md](sources.md). The code runs with Python 3.10 or later and its standard library.

1. Run `python rank_one.py 4`. Compare the JSON with [certificate.json](certificate.json). The three integer case labels denote marks in one column, marks in one row, and marks in different rows and columns. The program exits unsuccessfully if it finds any negative coefficient.
2. Run `python check_control.py`. Compare the result with [control.json](control.json). This enumerates every one of the 65,536 subsets of the 16 edges of a weighted $K_{4,4}$ and rejects cycles using a union-find data structure.
3. To reproduce the external scoring check, obtain the [registered task checker](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-arboreal-gas-correlation) and run `python3 /path/to/task/check.py submission` on a POSIX system. The original run used the unmodified checker with SHA-256 `0c20043a4318a50546b16a4739554091521f6a485993aefb872837d3db440960`; [official-control.json](official-control.json) preserves its output values. The checker's negative control is valid at A/L0 and scores zero.

The [control graph](submission/graph.json) uses row factors $(1,2,3,5)$ and column factors $(2,3,5,7)$. Rows are numbered 0-3 and columns 4-7. The designated edges $(0,4),(2,5)$ have independent weights 11 and 13 respectively. With these actual weights the scaled gap $Z_{ef}^{\rm incl}Z-Z_e^{\rm incl}Z_f^{\rm incl}$ equals $-11790867237193826496$. The signed difference in the theorem omits the two marked weights and equals $82453617043313472$. The two conventions satisfy $\mathrm{gap}=-11\cdot13\,\Delta$.

The forest calculation considers all connected-component counts with no additional root or component multiplicity. The numerical control illustrates the theorem on one graph. Its proof for unbounded size is the finite row-partition transfer and integer sign certificate.
