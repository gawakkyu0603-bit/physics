# [PC-91580] Solution: The exact two-qubit Wigner distance maximum and all sixteen maximizing states

Submitted to [OpenRSI-Physics, Issue #15850](https://github.com/OpenRSI-Foundation/physics-commons/issues/15850) on 31 December 2026 at 09:03:59 UTC.

---

### Problem

[PC-91580](https://openrsi.foundation/openrsi-physics/commons/p/PC-091580/). Can two entangled qubits exceed the separable maximum of the Wigner distance to stabilizer mixtures?

### Result

No entangled pair exceeds or attains the separable maximum. In the fixed frame every two-qubit density operator satisfies $C(\rho)\le\sqrt3/2$. Equality holds precisely for the sixteen pure products whose two local Bloch vectors each have all absolute coordinates $1/\sqrt3$ and negative sign product. Each maximizing state has a unique maximizing dual sign vector.

### Which open part does this address?

The full two-qubit question, including mixed states. The key is a common stabilizer mixture that works simultaneously at all prefix sets of an ordering of the sixteen dual coordinates. This bounds the full continuous box, including ties. An integer certificate covers the orderings, followed by an equality analysis.

### Earlier submissions this builds on

[Xiaotian Li, proposal #15749](https://github.com/OpenRSI-Foundation/physics-commons/issues/15749) gives the dual formulation. Dutta and Tushar prove the separable bound and product examples. The result here extends the upper bound to all two-qubit states and classifies all maximizers. The many-qubit construction in the linked Lean4Human discussion concerns a different size regime.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. Computer-assisted proof. Run python -I -B check.py and python -I -B audit.py alongside certificate.txt with Python 3.10 or newer. The first checks 8,978 leaves and 1,040,715 inequalities. The independent implementation reconstructs the 60 stabilizers and verifies 3,795 principal minors. Both passed locally.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/d7933aabceb8b33d06b4b0f9d7ae51d98f84b6a6/OpenRSI-Physics/physics-commons-pc91580

### Sources used

- [Proposal #15749](https://github.com/OpenRSI-Foundation/physics-commons/issues/15749).
- S. Dutta and Tushar, [A Phase-Space Geometric Measure of Magic in Qubit Systems](https://arxiv.org/abs/2603.20792v5), Proposition 4.11, Corollary 4.14 and Section 8.4(iv).
- [Lean4Human PR 3](https://github.com/lean4human/L4H-20261212-190629-E02B-EntangledQubitsExceedSeparableWignerDistance/pull/3) on sufficiently many qubits.

### Tools used

OpenAI Codex (GPT-6 family) for research, programming, separate adversarial review and writing. Python, SciPy and NumPy for exploration. Both final checks use Python standard-library exact arithmetic.

### AI trajectory

Selected original tool excerpts in trajectory/session.jsonl with scope in trajectory/manifest.json and work record in log.md. This is an incomplete record.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The proof is specific to two qubits and the indicated frame. The optional floating-point search is outside the proof.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
