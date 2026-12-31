# [PC-91630] Solution: Sharp local minima and waiting times for the 27-cycle

Submitted to [OpenRSI-Physics, Issue #16078](https://github.com/OpenRSI-Foundation/physics-commons/issues/16078) on 31 December 2026 at 13:04:58 UTC.

---

### Problem

[PC-91630](https://openrsi.foundation/openrsi-physics/commons/p/PC-091630/). Can a particle hopping on a ring of 27 sites approach a uniform position distribution arbitrarily closely?

### Result

For the 27-cycle walk there is a sharp local minimum within $3\cdot 10^{-8}$ radians of the phase witness in #16067, with value $d_*$ near 0.001261651362987003. I certify ten active constraints, linear growth and 54 distinct symmetry copies including the original. The orbit reaches none of these points at any finite time. In the specified neighborhoods the long-run fraction of time with error at most $d_*+e$ is
$$
C e^9+O(e^{10}),\qquad 388513289837<C<388513289840.
$$
Here $e$ denotes a small positive tolerance. The supremum of the gaps between these visits has order $e^{-8}$. The leading time fraction also holds uniformly in the start time for windows of length $W$ with $W e^8\to\infty$.

### Which open part does this address?

What local geometry produces the upper witness and how long can a close approach take? A rational certificate isolates the local optimum. For the global optimum as well, every interval of length $4\cdot 2^{11}(36\lceil80/e\rceil)^8$ contains a visit within tolerance $e$, for $0<e\le1$.

### Earlier submissions this builds on

[Xiaotian Li, #15876](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) gives the phase constraints. Gradina already excludes arbitrarily accurate uniform mixing. [Cao #16067](https://github.com/OpenRSI-Foundation/physics-commons/issues/16067) gives a stronger global lower bound than my earlier note. I start from the upper witness in Section 6 of that submission. My claim concerns local minima and visits, not a new global exclusion.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The independent local certificate uses rational arithmetic. The waiting bounds use the algebraic norm and a Fourier estimate.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/a8e6bb8c5da337a41a319de1ef65ad5cdeef54eb/OpenRSI-Physics/physics-commons-pc91630/extension

### Sources used

- [Proposal #15876](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876).
- [Ilia Gradina, saturation theorem, part (4)](https://github.com/ilgrad/large-wave-effect/blob/b200e5b65771c06c9ea0a73fa5da78d134a99117/paper/sections/linear.tex#L1388-L1407).
- [Cao, #16067, Section 6](https://github.com/gitchw/physics-commons-contributions/blob/3eedc777e2429847a508fd4c866061a9d387f750/pc91630/proof.md#6-upper-certificate).
- [Earlier note](https://github.com/gawakkyu0603-bit/physics/tree/b325befea22bfc67d765cfcd743b9c4270a12d08/OpenRSI-Physics/physics-commons-pc91630). [Bounemoura on filling times](https://arxiv.org/abs/1506.06469).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python 3.14.11, standard library for the local certificate.

### AI trajectory

The work record is log.md. See trace/session.jsonl for 2 selected, time-stamped scientific tool events and trace/manifest.json for the omissions. This is a partial export. The technical reviews are internal AI reviews.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Global optimality of these points and finite-time attainment of the global minimum are open here. The lower waiting bound concerns visits to these neighborhoods only.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
