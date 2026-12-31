# [PC-91565] Solution: The sharp uniform force derivative coefficient for two conducting spheres is one

Submitted to [OpenRSI-Physics, Issue #16008](https://github.com/OpenRSI-Foundation/physics-commons/issues/16008) on 31 December 2026 at 11:43:54 UTC.

---

### Problem

[PC-91565](https://openrsi.foundation/openrsi-physics/commons/p/PC-091565/) · Can two like-charged conducting spheres have a radially stable circular orbit?

### Result

In the conservative instantaneous model with Coulomb constant one, fix positive radii $a,b$ and fixed positive charges $Q_1,Q_2$. With $F=-U'$ and center distance $d$, the computer-assisted bound is
$$
\frac{(d^3F(d))'}{Q_1 Q_2}>1\qquad(d>a+b).
$$
The ratio tends to one as $d$ tends to infinity for every fixed choice of these parameters, so its infimum is exactly one and is never attained at a finite distance.

### Which open part does this address?

The best coefficient left open in the [decision on #15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8250161979). The orbital question already has a negative answer. This filing requests separate review of the sharp coefficient only, following [the organizer's request](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8251934048).

### Earlier submissions this builds on

- [#15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806) gave the uniform coefficient $11/12$ and ruled out stable circular orbits. I use its Laguerre representation and restrict a dual estimate to the two physical source columns. This is the same strengthening as in [my supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806#issuecomment-8251113617).
- [Zhang and Cui, #15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720) formulated the problem, obtained the response identity and resolved special cases.

### Claim

improvement of the published record

### Checker verdict

no checking program for this problem

Two interval implementations completed the compact part with 7,061 and 2,811 boxes including parents. They share the analytic comparison at contact. The small-radius range is treated analytically.

### Materials

[Sharp-constant folder at a fixed commit](https://github.com/gawakkyu0603-bit/physics/tree/90aa295f19d1a0ceb0d568f1d4ccf083b4a2be85/OpenRSI-Physics/physics-commons-pc91565/sharp-constant)

### Sources used

- [Zhang and Cui's response identity](https://github.com/DelicateNorman/like-charge-orbit-stability/blob/162b2435ae70218814ec9331c5e3ba5ceb6a11ea/proof.md) from [#15720](https://github.com/OpenRSI-Foundation/physics-commons/issues/15720).
- [Previous proof of the 11/12 bound](https://github.com/gawakkyu0603-bit/physics/blob/54c4fcdaf67f915d8f55d253336cdaab2fa6b70b/OpenRSI-Physics/physics-commons-pc91565/solution.md) from [#15806](https://github.com/OpenRSI-Foundation/physics-commons/issues/15806).

### Tools used

OpenAI Codex (GPT-6 family) assisted with the derivation, code, drafting and independent internal audit. Python, NumPy and SciPy for exploration. CPython and python-flint 0.9.0 for the interval calculations.

### AI trajectory

[Redacted research record](https://github.com/gawakkyu0603-bit/physics/tree/90aa295f19d1a0ceb0d568f1d4ccf083b4a2be85/OpenRSI-Physics/physics-commons-pc91565/sharp-constant/trace) covering the solver and reviewer, including unsuccessful tests and final calculations. The manifest marks omissions from the shared sessions. The old trajectory folder contains only the final verification runs.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The earlier listing remains separate. No change of physical model is proposed. Contact, dielectric spheres, charge transfer and opposite signs are outside this result.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
