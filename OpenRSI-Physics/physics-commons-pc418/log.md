# Research and verification record

**Yohtaro Soga · Independent researcher**  
2 December 2026

The starting point was Physics Commons PC-418 and the two-spin observable in Murthy et al., Eq. (22). The independent literature comparison identified Patil and Rigol's exact finite-size formula as prior work. The central-window statement uses that formula and makes the required accuracy of a smooth ETH approximation explicit. [Original question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-418) · [Prediction](https://arxiv.org/pdf/2206.05310) · [Prior sector trace](https://arxiv.org/pdf/2503.01846)

The first construction realized the bound-cluster expectation on a rung and compared it with the average over the four spin pairs between two rungs. A three-rung scalar permits triplet creation or annihilation outside the selected family. This makes the conserved structure used in the calculation specific to the embedded states.

Separate internal scientific examination prompted several refinements:

- A product of two-rung test states bounds the finite-system pressure from below. Together with the upper bound it distinguishes the positive finite-size matching temperatures from the infinite-temperature limit of the undetuned model.
- An onsite detuning shifts the embedded dynamics by a scalar while shifting the bulk trace energy extensively. Finite-volume energy bounds and one-dimensional pressure analyticity then give a positive, finite limiting inverse temperature.
- Matching two projected observables within every energy eigenspace gives one nonstationary pure state realizing both time averages, including in the presence of degeneracies.
- Orthogonal seven-rung-cell configurations with controlled mean energy and variance lower-bound the dimension of a joint spin–magnetization–energy shell at the detuned band's energy. This provides a same-shell comparison of dimensions.
- The distinction between a selected-state signal and a typical-eigenstate ETH test remains explicit throughout. Level statistics are reported only for the positional block. The comparison with Yang's pair states and Bibikov's ladders identifies earlier uses of the occupancy counting and mobile triplets. [Literature comparison](literature.md)

### Checks in this draft

The [verification program](verify.py) reproduces the spin-projector traces, a full physical-space operator compression, an energy-matched Gibbs calculation at both detunings, simultaneous time averaging on a pure state, the shell trial-state arithmetic, and the symmetry-resolved gap-ratio calculation. Its [raw output](verification.txt) is included. All simulated values are finite-system calculations.

- For five rungs the largest full intertwining residual was $1.70\times10^{-15}$. The three-rung mixing term changed triplet number and commuted with total spin.
- The separate equal-amplitude preparation check by full, zero-field six-rung Gibbs diagonalization at $k=2$ returned $\beta=0.458908375$ and $0.504537093$ for detunings zero and $0.10$. The calculated thermal quadrupole had absolute value below $10^{-15}$ in both cases. These two numbers refer to six rungs.
- The shell counting example with $L=65536$ evaluates a combinatorial formula. The full physical ladder at that size was not diagonalized.

### Time averages across system sizes

At detuning $0.10$ and fixed $k=3$, the verification program constructs a nonstationary pure vector in each positional band and explicitly projects it onto all distinct energy eigenspaces. Both time averages in each row come from the same vector. Degeneracies are kept inside each spectral projector. An independent implementation reproduced the two averages to absolute error below $6\times10^{-17}$ against their exact values.

| Rungs $L$ | Band dimension | Distinct energies | Target mean energy $E_*$ | Matched $\beta$ sign | Energy variance | Rung time average | Neighbor time average |
| ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: |
| 7 | 35 | 20 | 2.107000000 | negative | 5.275551600 | −0.171428571 | −0.057142857 |
| 8 | 56 | 35 | 1.848857143 | negative | 5.694566122 | −0.150000000 | −0.042857143 |
| 9 | 84 | 47 | 1.655250000 | negative | 5.989776830 | −0.133333333 | −0.033333333 |

The comparator is the **full zero-field Gibbs ensemble** on all $4^L$ physical states. The fixed-spin, fixed-magnetization shell counts states when bounding the fraction occupied by the constructed family. For this dephasing preparation, $E_*=\lambda k+(J_1+J_2)k(k-1)/(L-1)$, while $E_{\beta=0}=3\lambda L/4$. Since $d\langle H_\lambda\rangle_\beta/d\beta=-\operatorname{Var}_\beta H_\lambda<0$, all three rows, including the eight-rung example, have negative matched inverse temperature. The finite positive limiting inverse temperature is a large-size result along $k\asymp\sqrt L$.

For the sequence $k=\sqrt L$, the next table evaluates the exact finite-size expressions algebraically. Multiplication by $\sqrt L$ on the rung and by $L$ on the neighboring rungs makes the two powers visible. The last column gives the prior exact trace of the two-spin anisotropy over the full fixed sector $s=k,m=0$. Each rescaled column tends to $-1/4$ for this sequence, although its unscaled decay powers differ. These rows use no spectral diagonalization.

| $L$ | $k$ | $\sqrt L$ × rung | $L$ × neighbor | $L$ × full-sector trace mean |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 4 | −0.35714286 | −0.28571429 | −0.32258065 |
| 64 | 8 | −0.30000000 | −0.26666667 | −0.28346457 |
| 256 | 16 | −0.27419355 | −0.25806452 | −0.26614481 |
| 1024 | 32 | −0.26190476 | −0.25396825 | −0.25793845 |
| 4096 | 64 | −0.25590551 | −0.25196850 | −0.25393725 |

OpenAI Codex (GPT-6) assisted with the calculations, literature search, writing and code. A separate AI reviewer independently checked the assumptions, prior literature and specialized calculations. This internal examination is distinct from an external scientific review. Text and verification output are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The code is licensed under [Apache 2.0](LICENSE-APACHE-2.0.txt).
