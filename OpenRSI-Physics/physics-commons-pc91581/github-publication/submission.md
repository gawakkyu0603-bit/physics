# [PC-91581] Solution: A sharp collision bound for arbitrarily overlapping locally commuting Pauli checks

Submitted to [OpenRSI-Physics, Issue #15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) on 31 December 2026 at 09:04:31 UTC.

---

### Problem

[PC-91581](https://openrsi.foundation/openrsi-physics/commons/p/PC-091581/). Must Pauli noise with one bit of collision entropy per physical qubit leave one bit per logical qubit after syndrome readout?

### Result

The proposed inequality holds when all checks at each physical site use at most one Pauli axis there. The number of checks and their overlaps are arbitrary. The independent site laws may vary, including arbitrary correlations between the bit and phase errors on each site. At threshold with all nontrivial local attenuations nonzero, equality holds precisely for codes fixing individual qubits and leaving the others free up to local basis changes.

### Which open part does this address?

This covers any binary check matrix in separate local bases. Fourier expansion gives signed estimation problems. Outside each character support I apply the known bit comparison. On the support, squaring the signed weights increases their normalized bias, and a symmetric stochastic square root yields a bound by Jensen's inequality. The surviving characters cancel a fiber cardinality. Checks using two different nonidentity Paulis at the same site remain open in general.

### Earlier submissions this builds on

[Proposal #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) cites Chen et al. and the analysis by trureturing. The latter proves correlated-noise cases under spectral product inequalities and treats one generator without those restrictions. I use its bit erasure comparison and threshold reduction. The law $(4,1,0,1)/6$ in order $I,X,Y,Z$ violates a spectral product inequality and can now be used with arbitrarily many overlapping checks on the specified axes.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Exact enumeration checks 2,295 cases through five physical qubits. A separate review checks 774 cases through four. The suites overlap.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91581

### Sources used

- [Proposal #15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752).
- Chen et al., [Quantum learning survives any memory loss short of total](https://arxiv.org/abs/2611.34474), Conjecture 1 and Eq. (21) in v4.
- trureturing, [Noise threshold for learning with quantum memory](https://the-omega-institute.github.io/trureturing-mdbook/Library/Divergence/chen2026noisyquantummemory.html), independent and correlated Pauli errors and marginals supported on one Pauli direction.

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, code and separate adversarial review. Python for independent checks.

### AI trajectory

Selected tool calls and results from the independent arithmetic review, plus the research log. This is a partial record. It does not reproduce the original derivation session.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The claim concerns the conditional collision probability of the logical error. It is restricted to locally commuting checks.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
