# [PC-91572] Solution: Absolute convergence in the branch variable for the honeycomb matching entropy

Submitted to [OpenRSI-Physics, Issue #15861](https://github.com/OpenRSI-Foundation/physics-commons/issues/15861) on 31 December 2026 at 09:12:07 UTC.

---

### Problem

[PC-91572](https://openrsi.foundation/openrsi-physics/commons/p/PC-091572/). What is the exact monomer–dimer entropy per site of the honeycomb lattice at unit activities?

### Result

For unit activities the correction to $\log(4/\sqrt5)$ has an absolutely convergent expansion in connected tuples of generalized loops. Let $N$ count vertices with multiplicity and $B$ count degree-three vertices with multiplicity. After the finite alternating sum within each overlap coefficient, the sum of absolute rooted terms weighted by $N e^{N/100}(3/2)^{B/2}$ is at most $3/50$. This works even with independent polymer phases. It gives absolute convergence in the branch marker through modulus $\sqrt{3/2}$ across all edge degrees.

### Which open part does this address?

The series uses local combinatorics and rational arithmetic, independent of limiting measures and of matching counts on growing graphs. Section 5 also gives an exponentially small local error for the untruncated defect ratio and its integral. My contribution is a summability and local-limit result for generalized loops. I do not give a closed form or elementary integral.

### Earlier submissions this builds on

[Proposal #15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738) asks for an analytic evaluation. [Qingyun Qian, #15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854) reports a full solution by an exact word series and an elementary one-variable integral. I credit that earlier submission and make no claim to the first evaluation. The estimate here is for individual connected polymer tuples and a complex branch marker. The earlier [PR 251469](https://github.com/lefttosolve2/open-math-agents/pull/251469) already gives the rotation, a convergent series grouped by edge degree and the [root-marker prescription](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L129-L155). I claim the absolute estimate before grouping by edge degree and the resulting untruncated local limit. I do not claim priority for an exact series or a numerical record.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The proof uses a weighted enumeration and a tree majorant. Two independent Python enumerations through size twelve agree on all five nonzero counts and give the same rational bound below 3/50.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/e6e8d78e25f307c5dd34a10aa722ac22033d23bd/OpenRSI-Physics/physics-commons-pc91572

### Sources used

- Xiaotian Li, [proposal #15738](https://github.com/OpenRSI-Foundation/physics-commons/issues/15738).
- Qingyun Qian, [#15854](https://github.com/OpenRSI-Foundation/physics-commons/issues/15854), [word expansion and integral, Sections 1–4](https://github.com/QingyunQian/OpenProblemHunter/blob/fc559583d5644ba1c46ab1d8b7fd693fadd8a487/problems/statistical/PC-091572-honeycomb-entropy-integral/submission/solution.md).
- NickPlaysCrypto, [PR 251469](https://github.com/lefttosolve2/open-math-agents/pull/251469), [grouped series and root ratio](https://github.com/NickPlaysCrypto/open-math-agents/blob/a18f202157916c5c8e767d45d76ceda8d41654de/evidence/physics/honeycomb-lattice-monomer-dimer-entropy/NickPlaysCrypto-1/README.md#L129-L155).
- [Nagle](https://doi.org/10.1103/PhysRev.152.190) and [Watanabe and Fukumizu, Theorem 8](https://arxiv.org/pdf/0908.3850#page=20) on the finite expansion.
- [Macris and Vuffray](https://arxiv.org/abs/1310.1294) for the polymer representation. [Abért, Csikvári and Hubai](https://arxiv.org/abs/1405.6740) for the matching measure. Further comparisons in prior.md.

### Tools used

OpenAI Codex (GPT-6 family) for research, drafting, code and separate adversarial review. Python standard library for finite checks.

### AI trajectory

The work log and selected original tool exchanges include an early draft and independent arithmetic checks. This record is incomplete. The final article incorporates a stronger branch bound and an explicit comparison with earlier work.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The estimate is uniform in the phases of the individual polymer activities. The homogeneous pressure formula uses the physical activities. The earlier numerical enclosures were not independently reproduced.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
