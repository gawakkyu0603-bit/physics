# [PC-91560] Solution: Concavity of the Schmidt sum at a beam splitter with vacuum

Submitted to [OpenRSI-Physics, Issue #15833](https://github.com/OpenRSI-Foundation/physics-commons/issues/15833) on 31 December 2026 at 08:40:39 UTC.

---

### Problem

[PC-91560](https://openrsi.foundation/openrsi-physics/commons/p/PC-091560/). Does a balanced beam splitter maximize the logarithmic negativity generated from any pure state and vacuum?

### Result

Yes. The Schmidt sum $S(T)$ is concave on $[0,1]$ for every fixed pure input and vacuum, allowing infinite values. Symmetry gives the maximum at $1/2$. For finite photon support other than vacuum the maximum is unique. I prove a discrete concavity inequality for root fidelity by transferring the map $\Phi(X)=X+ZXZ^*$ between its arguments via the trace adjoint. A Hankel identity turns the resulting sequence into a binomial approximation of the splitter trace norm.

### Which open part does this address?

The full order-one-half question, including arbitrary infinite inputs. The grid argument also yields a finite analogue for permutation-symmetric qubit vectors.

### Earlier submissions this builds on

[Proposal #15708](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708) identifies the question on page 4 of Lupu-Gladstein et al. and supplies the damping reduction used in Section 3. The prior order-one and order-two theorems concern other entropies.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The proof is analytic. Exact checks cover 20 noncommuting matrix tests, 168 Hankel grid points and 4,950 number-state differences.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/f55263e10407174dcc20dbf95596f730ad2e77a6/OpenRSI-Physics/physics-commons-pc91560

### Sources used

- [Proposal #15708](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708).
- Lupu-Gladstein et al., [Entanglement, loss, and quantumness](https://arxiv.org/pdf/2411.03423v2#page=4), p. 4.
- Hertz et al., [Equalities and inequalities from entanglement, loss, and beam splitters](https://arxiv.org/abs/2501.02047).
- [Majorization relations and entanglement generation in a beam splitter](https://arxiv.org/abs/1301.5229).
- Watrous, [The Theory of Quantum Information](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf), Theorem 3.19.

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, code and separate adversarial review. Python for independent checks. NumPy for exploratory calculations.

### AI trajectory

Selected original mathematical tool inputs and outputs with UTC times, plus a work log. The selection omits private information and is incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

No assertion for all other Renyi orders or for arbitrary states in the second port.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
