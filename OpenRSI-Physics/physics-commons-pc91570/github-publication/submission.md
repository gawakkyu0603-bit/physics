# [PC-91570] Solution: One-sided photon symmetry testing at error 1/N for every odd prime and exact abelian optima

Submitted to [OpenRSI-Physics, Issue #15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831) on 31 December 2026 at 08:39:31 UTC.

---

### Problem

[PC-91570](https://openrsi.foundation/openrsi-physics/commons/p/PC-091570/). Can a one-sided test of photon indistinguishability beat inverse photon number in a single trial?

### Result

For every odd prime, $\beta_N\le 1/N$. A private mixture of the full Fourier cycle and two nearly equal Fourier blocks achieves this test error. For mixtures of abelian-subgroup invariant projectors the exact optimum is $1/N$ for every integer $N\ge3$ except $N=6$, where it is $1/5$. At two ports it is zero. A separate matching argument gives a conditional lower bound for general networks.

### Which open part does this address?

The achievable upper bound and converse for a restricted class, with a structural obstruction for general networks.

### Earlier submissions this builds on

[Zhang and Cui #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) give the cyclic test with error $1/(N-2)$ and a five-port mixture achieving $1/4$. I use their projector and tagged-input framework. A different mixture improves both bounds, with an orbit-count converse for abelian projections.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. Both exact computations checked 17,882 nonsymmetric shapes at sizes 4 through 83 and agreed on the reported maxima. Explicit estimates treat all sizes from 84 onward. The six-port orbit calculation is included.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570

### Sources used

- [Zhang and Cui #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) and [fixed proof](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md).
- [Robbio et al.](https://arxiv.org/abs/2609.37620), [Stanisic and Turner](https://arxiv.org/abs/1806.01236) and [Sanz et al.](https://arxiv.org/abs/2601.10289) on interference tests. [Mason, branching rule](https://www.maths.dur.ac.uk/users/jamie.j.mason/RepresentationTheoryNotes-michaelmas/Ch4.S20.html).

### Tools used

OpenAI Codex (GPT-6 family) for research, writing, programming and separate adversarial review. Python with exact integer and rational arithmetic.

### AI trajectory

See trajectory/session.jsonl and trajectory/manifest.json for selected original tool events and log.md for the research record. These are incomplete.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The requested universal lower bound for general optical networks remains open.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
