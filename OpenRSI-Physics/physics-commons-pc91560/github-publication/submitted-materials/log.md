# Selected work record for PC-91560

UTC, 2026-12-31.

- **08:23.** Compared catalogue entry 91560 and [issue 15708](https://github.com/OpenRSI-Foundation/physics-commons/issues/15708). Examined the logarithmic-negativity conjecture on [page 4 of Lupu-Gladstein et al.](https://arxiv.org/pdf/2411.03423#page=4), the related [loss inequalities](https://arxiv.org/abs/2501.02047) and the [majorization paper](https://arxiv.org/abs/1301.5229). Searched the issue tracker and the web for balanced splitters and the logarithmic-negativity question. No resolution of this case was located in that search.
- **08:24–08:25.** Considered a determinant expansion using several copies and a direct derivative approach. Neither gave a general inequality. Examined a four-output comparison in which both balanced outputs are split again.
- **08:25–08:26.** Tested a proposed variational trace bound on random complex tensors invariant under exchanges of output factors. A partial-trace trial gave equality in sampled two-dimensional auxiliary factors and failed in higher dimensions. A general Schur-product inverse inequality also failed. The two-dimensional case led to a fidelity comparison using a map with two summands.
- **08:26–08:27.** Derived the complementary resolvent identity and the discrete midpoint inequality for arbitrary finite positive semidefinite matrices. The shift and a zero-padded Hankel matrix gave direct binomial approximations at fixed cutoff. This removed the need to approximate amplitudes by coherent-state sums.
- **08:27–08:28.** Checked the semidefinite limit, analyticity for finite nonvacuum support, and the damping passage to arbitrary input suggested in the question. Drafted the proof. Searched for fidelity variational and midpoint inequalities.
- **08:29.** Verified the variational formula against [Watrous, Theorem 3.19](https://cs.uwaterloo.ca/~watrous/TQI/TQI.3.pdf#page=25). Replayed the independent arithmetic examples on Python 3.14.11. The tests used 20 noncommuting-matrix examples in complex dimensions two through five, 168 Hankel grid points, and 4,950 strict finite differences for number states. All passed. The general proof is independent of these tests.

- **08:32.** Added the symmetric-qubit corollary after identifying the finite grid with splitting a pure vector in the Dicke basis. Checked the squared coefficient formula at 10,621 indices for 2 to 20 qubits by rational arithmetic.

The comparison with earlier results is limited to the sources inspected.
