# Paper 1 · Interpretation and verification

The Hawking pair motivates a four-dimensional test of restricted control. Choosing exterior operations and identifying the auxiliary evolution parameter with a clock each require independent physical input. No gravitational clock conversion or semiclassical locality estimate is inferred.

The commutator with the observer Hamiltonian acts on the full matrix space. The admissible jumps lie in the chosen subalgebra. Vanishing of both adjoint generator moments on H and H² forces the positive sum of commutator squares to vanish. This applies separately to each observer and does not ensure invariance of the subalgebra under the clock. Remark 1 gives a counterexample. The double-commutator argument of Theorem 4(a) assumes Hermitian jumps. General non-Hermitian jumps can purify a state.

| Result | Starting point | Role in this paper |
|---|---|---|
| Theorem 1 | GKSL moment identities and weak-invariant fluctuations | Separates the variance response for labeled eigenstate preparations from the pooled state |
| Theorem 2 | Energy conservation tested by commutators | Minimizes the cost in the specified exterior algebra at fixed budget, with exact value 8ω²n(1−n), and gives the zero-cost interior control |
| Theorem 3 | Known asymmetric cloning region | Gives explicit attaining channels and applies the common-output test |
| Theorem 4 | Spectral pinching and decoherence-free subspaces | States the hypotheses on jumps and admissible energy windows |
| Theorem 5 | Unassisted single-shot compression | Gives a direct Kraus proof for a maximally mixed input |

Theorem 2 is the main model-specific quantitative result. It gives no universal improvement to a cloning or compression bound.

## Reproduction

Use the [original verification package](../v1/README.md) in a separate working copy. Its Python driver regenerates figures and data. The [Lean log](../v1/lean4/VERIFICATION_LOG.txt) covers 50 public declarations. The [numerical record](../v1/docs/numerical_verification.json) contains 484 baseline fields. The [verification notes](../v1/VERIFICATION.md) describe the limits. General long-time convergence is treated analytically in Appendix A. Earlier auxiliary stress tests outside the supplied driver cannot be reproduced from these commands alone.

~~~sh
cd ../v1
python -m pip install -r scripts/requirements.txt
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python scripts/verify_ostqd.py
cd lean4
bash verify_lean.sh
~~~

The [revised build](README.md) uses its own source, pagination and checksum.
