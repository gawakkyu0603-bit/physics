# [PC-91617] Solution: Four IFJK measurement entropies at a prescribed spectrum

Submitted to [OpenRSI-Physics, Issue #16077](https://github.com/OpenRSI-Foundation/physics-commons/issues/16077) on 31 December 2026 at 13:04:46 UTC.

---

### Problem

[PC-91617](https://openrsi.foundation/openrsi-physics/commons/p/PC-091617/). Do four projective measurements on a four-level system enforce four bits of total entropy for all five phases?

### Result

Fix the four eigenvalues of the state. Let $Q$ be the minimum of the IFJK entropy sum over its eigenvectors. For each choice of outcome subsets whose sizes multiply to 16, sum the four projectors onto the omitted outcomes. Pair its increasing eigenvalues with the decreasing state eigenvalues and minimize the scalar product over all 3,120 choices, giving $u$. Uniformly in phases and spectra for sufficiently small $u>0$,
$$
-10u\le Q-4-u\log_2(1/u)\le6u.
$$
The companion proof also gives a quadratic strengthening for all four measurements.

### Which open part does this address?

How does fixing the amount and distribution of mixing change the answer? With all five phases equal to the imaginary unit and largest eigenvalue $1-x$, the leading coefficient of $x\log_2(1/x)$ is 2 if all residual mass lies in one eigenvalue and 7/3 for an even three-way split. The comparison also handles varying phases and degeneracies.

### Earlier submissions this builds on

[Proposal #15871](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871) asks for four bits. Seven Bits already gives the bound and pure equality list. [Shen #16058](https://github.com/OpenRSI-Foundation/physics-commons/issues/16058) gives a finite equality test. [Cao #16068](https://github.com/OpenRSI-Foundation/physics-commons/issues/16068) gives the sharp leading term for the unrestricted minimum. Its equation (11) also implies the spectra of the equality leakage matrices by taking traces. [Titov #16076](https://github.com/OpenRSI-Foundation/physics-commons/issues/16076) gives a stronger global linear purity penalty than the auxiliary estimate in my companion proof and also allows a sixth phase. My claim concerns the leading gap for a prescribed spectrum in the original five-phase problem.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The analytic proof is accompanied by exact quadratic checks and numerical spectral checks on all 3,120 support choices for 1,024 phase tuples.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91617

### Sources used

- [Li #15871](https://github.com/OpenRSI-Foundation/physics-commons/issues/15871) and [Scacchetti](https://arxiv.org/abs/2612.00039), Conjecture 4.3.
- Seven Bits [Appendix C](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Manuscript/angles.tex) and [Chinese Section 20](https://github.com/huangliangmengdie/seven-bits-mubs/blob/156ee2bb6664441c9cda2acfefb94ffc65d6c08e/Chinese/more.typ).
- [Shen, Section 6](https://github.com/Brandon3555-ops/pc91617-four-bits/blob/b7597e3ec579a7669be24db66f3c74e44335de69/proof.md) and [Cao, Sections 1 and 4](https://github.com/gitchw/physics-commons-contributions/blob/bafeea1f4b1666c656efad54eb7bcb38b8837c93/pc91617/proof.md).
- [Titov, Section 5](https://github.com/DTitovAI/physics-commons-research/blob/409cb1c50cb60ed6a5b9cac0b07b255970209c5f/pc-91617/proof.md).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python 3.14.11, NumPy and SciPy.

### AI trajectory

The work record is log.md. See trace/session.jsonl for 30 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The uniform smallness threshold is existential. The formula is local near the four-bit minimum.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
