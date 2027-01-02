# PC-91580 · Two-qubit Wigner distance

[aiXiv](https://aixiv.science/abs/aixiv.270102.000011) · [aixiv.270102.000011v1.0](https://aixiv.science/abs/aixiv.270102.000011v1.0) · [Submitted PDF](https://gawakkyu0603-bit.github.io/physics/downloads/aixiv-20270102/PC-91580.pdf) · [Source and receipt](aixiv/v1.0/README.md)

Yohtaro Soga · Independent researcher

[Problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/15749) · [Proof](proof.md) · [Independent audit](audit.md) · [Work record](log.md)

**Answer.** The maximum distance is $\sqrt3/2$. Precisely 16 states attain it. They are products of two pure qubits whose individual Bloch vectors have equal absolute coordinates and negative sign product. Thus every entangled two-qubit state has strictly smaller distance in the specified frame.

The proof covers the continuous dual box by ordering the 16 coordinates. Within a region it gives one mixture of stabilizers that works simultaneously at all relevant prefix masks. The certificate records the subdivisions and integer mixture weights. It uses all 60 stabilizers, including entangled projectors.

## Verification

Keep [certificate.txt](certificate.txt) beside [check.py](check.py). Run the command below with Python 3.10 or newer and assertions enabled.

```text
python -I -B check.py
```

The [recorded run](check_output.txt) ends with `PASS`. Verification uses standard-library integer arithmetic, including exact signs in $\mathbb Z[\sqrt3]$. The [independent checker](audit.py) can be run with `python -I -B audit.py`. It reconstructs the stabilizer table from commuting Pauli pairs and checks positive semidefiniteness by principal minors.

## Optional reconstruction

[generate.py](generate.py) searches for the weights and subdivisions with NumPy. Run `python -B generate.py candidate.txt` from this folder, choosing a new filename. The search uses floating-point arithmetic, so its result must be verified. To test a new candidate, place a copy of it named `certificate.txt` beside a copy of the checker in a separate folder. The supplied certificate can be verified without NumPy or any optimization software.

Certificate SHA-256 is `33448b5cb821599f0956a05a92ed85a18f920348d5e4ecae917c02ec88545728` for the distributed LF text. The proof depends on the integer checks and coverage.


## Research record

OpenAI Codex assisted the analysis, implementation, independent technical review and writing. See the [independent audit](audit.md) and the [selected original tool excerpts](trajectory/session.jsonl) with their [scope](trajectory/manifest.json). These excerpts show a preliminary order comparison, rational weight recovery and an integer verifier draft. They are incomplete and refer to intermediate versions. See [the log](log.md) for the search and [the final checker](check.py) for reproduction.

Original text and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
