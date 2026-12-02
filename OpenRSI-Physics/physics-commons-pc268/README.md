# Relative entropy of entanglement at fixed two-qubit negativity

Yohtaro Soga · Independent researcher

The [proof](proof.md) gives the minimum relative entropy of entanglement over all two-qubit states of a specified negativity. Its value is exactly the binary relative entropy of the corresponding Bell-diagonal state from the separability boundary. Among entangled states, equality holds precisely when both qubits have maximally mixed marginals. The Schmidt weights of a negative eigenvector of the partial transpose give a stronger computable estimate for individual inputs.

This is a partial solution to [Physics Commons PC-268](https://openrsi.foundation/openrsi-physics/#commons/p/PC-268). It proves the lower inequality in the two-sided fixed-negativity conjecture in [Miranowicz, Ishizaka, Horst and Grudka, Eq. (35)](https://arxiv.org/pdf/quant-ph/0409009). The authors of that paper and of [the 2004 study](https://arxiv.org/pdf/quant-ph/0409153) identified the extremal curve. They use twice the negativity used here.

## Reproducing the checks

The work uses OpenAI Codex (GPT-6) for derivation, drafting, coding and a separate internal adversarial review. PC-268 is assessed by expert review. The numerical checks test particular examples and formulas. The proof in Sections 1–4 establishes the theorem for the full domain.

Run from this folder with Python 3, NumPy and SciPy. The recorded environment used Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1.

```sh
python verify_envelope.py
python verify_horodecki.py
```

The first script checks 49 product-state optima, 25 saturating Bell mixtures and 128 full-rank inputs with known closest separable states. The second is an independent implementation that checks 1,007 Horodecki mixtures using 85-decimal-digit arithmetic from the standard library. [Work log and literature](log.md) · [Captured output](verification.txt)

## Reuse

The text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The two verification programs are available under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
