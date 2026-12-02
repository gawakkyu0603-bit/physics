# Maximum two-qubit relative entropy of entanglement at fixed negativity

**Yohtaro Soga · Independent researcher**  
2 December 2026

This contribution to Physics Commons PC-268 studies the **maximum** single-copy relative entropy of entanglement (REE) at fixed two-qubit negativity. Write $n=\|\rho^\Gamma\|_1-1$ so that a Bell pair has $n=1$, and let $M(n)$ be the maximum in bits. We obtain two results:

- For $15/16\le n\le1$, the maximizing states are precisely the pure states at that negativity. Their value is $h_2((1+\sqrt{1-n^2})/2)$.
- As $n$ decreases to zero, $M(n)/n$ tends to $1/\ln4$. The known Horodecki example supplies the lower side. A bound uniform over arbitrary two-qubit states proves that its first-order coefficient is optimal.

The finite-negativity maximum in the interval $0<n<15/16$, the exact onset of the pure-state branch, and a formula for the REE of an arbitrary state remain open. The [earlier submission, Issue #4](https://github.com/OpenRSI-Foundation/physics-commons/issues/4) addresses the **minimum**. The two sides were conjectured together in 2008. [Original paper, Eqs. (35)–(36)](https://arxiv.org/pdf/quant-ph/0409009) · [Physics Commons PC-268](https://openrsi.foundation/openrsi-physics/#commons/p/PC-268)

The [main paper](proof.md) states the theorem and gives the argument for both regimes. The detailed derivations cover the [interval near a Bell pair](bell-end.md) and the [initial slope](small-negativity.md). A [supplement](negativity-faces.md) characterizes the extreme points of the negativity sublevel set. The [literature comparison](literature.md) and [work log](log.md) document prior results and verification.

### Reproducing the checks

Run these commands from this folder with Python and NumPy. The recorded environment was Python 3.14.7 and NumPy 2.4.2. The high-precision endpoint checks use Python's standard-library decimal arithmetic. [Recorded output](verification.txt)

~~~sh
python check_asymptotic.py
python independent_stress.py
python check_bell_end.py
~~~

OpenAI Codex (GPT-6) assisted with the derivations, literature search, code, drafting and separate internal adversarial examinations. Scientific review and editorial acceptance by Physics Commons are distinct from these internal checks.

The text and verification output are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The three Python programs are licensed under the [Apache License 2.0](LICENSE-APACHE-2.0.txt).
