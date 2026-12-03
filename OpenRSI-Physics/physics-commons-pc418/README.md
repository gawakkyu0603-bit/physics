# Local spin anisotropy in an SU(2)-invariant ladder at matched thermal energy

**Yohtaro Soga · Independent researcher**  
2 December 2026 · Research draft for Physics Commons PC-418

Can a local measurement retain a signal proportional to $N^{-1/2}$ after an isolated system of $N$ spins evolves, even though its energy and mean magnetization match a thermal state? Murthy and collaborators identified a possible mechanism: spin carried in spatially bound clusters. Their prediction depends on a linear spin-density term in the matrix elements of a two-spin quadrupole. [Physics Commons PC-418](https://openrsi.foundation/openrsi-physics/#commons/p/PC-418) · [Original prediction, Eq. (22)](https://arxiv.org/pdf/2206.05310)

We construct a finite-range spin ladder with an invariant family of mobile triplets. For $L=N/2$ rungs and $k\asymp\sqrt L$ occupied triplets, one nonstationary, zero-magnetization pure state has these two long-time averages:

| Local measurement | Exact long-time expectation |
| --- | --- |
| Two-spin anisotropy on one rung | $-k(k+1)/[2L(2k-1)]$, of order $L^{-1/2}$ |
| Anisotropy between neighboring rungs, averaged over their four spin pairs | The same value multiplied by $(k-1)/(L-1)$, of order $L^{-1}$ |

Both expectations vanish exactly in the full zero-field Gibbs ensemble. The fixed-spin, fixed-magnetization energy shell below is used to count states. On eight rungs the dephasing input at $k=3$ has negative matched inverse temperature; the positive six-rung value is a separate equal-amplitude preparation check. With a specified local triplet energy of $0.10$, along $k\asymp\sqrt L$ in the large-size limit, the energy-matched Gibbs inverse temperatures converge to a strictly positive finite limit. In the original ladder with zero triplet detuning, a separate, explicit equal-amplitude preparation gives the same-rung result at each time, and its finite-size positive inverse temperatures fall as $L^{-1/2}$ toward infinite temperature.

The states used here belong to a subspace whose relative dimension in the full fixed-spin sector is exponentially small. In the detuned model they are also exponentially rare after restricting to the same spin, magnetization and an energy window of width proportional to $\sqrt L$ around the preparation's mean energy, with sufficiently large proportionality constant. At the infinite-temperature energy, an exact sector trace from earlier work and a concentration bound restrict how a *typical* smooth linear term could arise. The level statistics test covers the moving triplets inside the selected subspace. Full-ladder nonintegrability and the predicted smooth ETH behavior in typical eigenstates remain open. [Patil and Rigol, Eq. (13)](https://arxiv.org/pdf/2503.01846)

The [proof](proof.md) gives the Hamiltonian, the preparations, the temperature limits and the precise smoothness hypothesis. The [literature comparison](literature.md) and [verification log](log.md) identify prior results and internal checks.

### Reproduction

From this directory run:

~~~sh
python verify.py
~~~

To rerun just the three two-observable dephasing rows, use `python verify.py --dephasing-only`. The program uses NumPy and SciPy. The recorded environment used Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. The largest full physical ladder diagonalized contains 12 spins. The remaining calculations include a 1,096-dimensional positional symmetry block. For the recorded run, both OPENBLAS_NUM_THREADS and OMP_NUM_THREADS were set to 1 before launching Python. Last digits can depend on the linear algebra library. [Program](verify.py) · [Recorded output](verification.txt)

OpenAI Codex (GPT-6) assisted with the literature search, derivations, programming, drafting and separate internal adversarial review. This is a research draft. The [text and recorded output use CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and the [Python program uses the Apache License 2.0](LICENSE-APACHE-2.0.txt).
