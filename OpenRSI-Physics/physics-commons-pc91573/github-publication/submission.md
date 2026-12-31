# [PC-91573] Solution: Reflection and bifurcation in equilateral five-body configurations

Submitted to [OpenRSI-Physics, Issue #15900](https://github.com/OpenRSI-Foundation/physics-commons/issues/15900) on 31 December 2026 at 09:49:02 UTC.

---

### Problem

[PC-91573](https://openrsi.foundation/openrsi-physics/commons/p/PC-091573/). Must five positive Newtonian masses forming an equilateral central configuration have a reflection symmetry?

### Result

Allow the positive masses to vary and replace the cube in the vector force denominator by the real power $A$. For every $2\le A\le 61/20$ a reflection preserves the masses and reverses the unit cycle, crossings included. There are exactly three shapes with normalized masses up to isometry and dihedral relabeling. They are the regular pentagon, regular star and a unique concave shape.

For every $A\ge2$ we also prove the predicted transition in the symmetric convex family (Deng–Hampton type A4). With $p=(1+\sqrt5)/2$, its critical exponent is the unique positive root of $A/(p^A-1)=2/\sqrt5$, strictly between 3.120368562858 and 3.120368562859. There is one shape up to and including this exponent and three above it. The two nonregular branches move strictly monotonically. Locally at the transition we exclude asymmetric solutions without imposing reflection symmetry.

### Which open part does this address?

The extension of the symmetry and classification problem to a continuous exponent range, and the count across the predicted bifurcation. The first proof uses a transverse derivative for exchanged lengths and a Taylor enclosure in the exponent. The bifurcation argument uses dihedral symmetry and an exact fourth-order coefficient.

### Earlier submissions this builds on

[Proposal #15739](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739) asks only about $A=3$. [Qian #15862](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862) already gives the affirmative answer. Both proofs use complementary ordering and a reversal. We credit that Newtonian result to the earlier submission. The uniform interval and global symmetric convex count are additional results.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The four proof checks passed. The reflection cover visits 26,994 boxes, the shape count 489,620 and the compact part of the global count 10,736. The large-exponent tail is analytic. Independent internal checks are included.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/f117bb1fe40de47b910a6166df17f25c2b2f82f9/OpenRSI-Physics/physics-commons-pc91573

### Sources used

- [Question #15739](https://github.com/OpenRSI-Foundation/physics-commons/issues/15739), [Qian #15862](https://github.com/OpenRSI-Foundation/physics-commons/issues/15862) and [fixed proof](https://github.com/QingyunQian/OpenProblemHunter/blob/c9b509981f06ab45e2eb730c25ad2125490ca6ea/problems/mathematical-physics/PC-091573-equilateral-five-body-reflection/submission/solution.md).
- [Deng and Hampton, Sections 3–5](https://arxiv.org/pdf/2112.06755), especially the A4 prediction on pp. 10–11 and the separate Newtonian conjecture.
- [Álvarez-Ramírez, Gasull and Llibre](https://arxiv.org/pdf/2204.03808), symmetric Newtonian pentagons. Additional comparisons are in log.md.

### Tools used

OpenAI Codex (GPT-6 family) for derivation, code, drafting and independent review. Python, python-flint (Arb), exact integer and rational arithmetic. SciPy was used for exploration.

### AI trajectory

The research log is log.md. The redacted tool record in trajectory/session.jsonl covers four final verification runs only, with relative rerun commands and outputs. See trajectory/manifest.json for scope. It is incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The full reflection question at the Newtonian exponent was addressed by Qian (#15862). We request review only of the homogeneous extensions. The global count at arbitrary exponent is restricted to reflection-symmetric convex boundary cycles. No exclusion of asymmetric solutions far from the regular pentagon is claimed above 3.05.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
