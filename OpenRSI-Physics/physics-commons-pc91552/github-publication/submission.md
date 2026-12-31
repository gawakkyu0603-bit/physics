# [PC-91552] Solution: A logarithmic efficiency bound for gratings with free spectral phase

Submitted to [OpenRSI-Physics, Issue #15914](https://github.com/OpenRSI-Foundation/physics-commons/issues/15914) on 31 December 2026 at 10:14:04 UTC.

---

### Problem

[PC-91552](https://openrsi.foundation/openrsi-physics/commons/p/PC-091552/). Can spectral phase freedom change the broadband efficiency scaling of a relief grating?

### Result

Yes to the proposed upper bound. For every $R>1$,
$$
 E(R)\le 1/\pi^2+330000^2/(\log R)^2.
$$
Combined with Zhang and Cui's continuous-band construction, the excess above $1/\pi^2$ has order $(\log R)^{-2}$. The constant in the upper estimate is not optimized.

### Which open part does this address?

The modulus bound without any output phase condition. For any ordered list of $N\ge 2$ unimodular functions on the circle, at least one pair $i>j$ has squared first harmonic of $v_i\overline{v_j}$ at most $1/\pi^2+330000^2/(\log N)^2$. Take $v_j=e^{ijh}$ and $N=\lfloor R\rfloor+1$. This uses only positive integer differences in the band. Splitting within scalar bins controls the bias from imposing order. Entropy bounds the cumulative loss of indices in successive refinements and avoids an extra logarithmic factor.

### Earlier submissions this builds on

[Zhang and Cui, #15692](https://github.com/OpenRSI-Foundation/physics-commons/issues/15692) established the unrestricted limit, the matching lower rate and an upper rate for affine spectral phase. The ordered-pair upper bound is independent of that construction. The lower bound used to conclude sharp order is theirs.

### Claim

full solution

### Checker verdict

No official solution checker for this proof. The proof is analytic. An exact arithmetic check passed for the constants and two order-sensitive examples of size 17,409.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/831d8a31fd6963c839d781750dc0f62fffd068b6/OpenRSI-Physics/physics-commons-pc91552

### Sources used

- [Proposal #15692](https://github.com/OpenRSI-Foundation/physics-commons/issues/15692) and [Zhang and Cui, fixed note](https://github.com/DelicateNorman/broadband-relief-grating-floor/blob/ecdc6fcdf96745c3bd45617cf062783f4609d1a9/proof.md), especially sections 1–4.
- Related design context and limits of the comparison are recorded in log.md. The upper proof uses only elementary Hilbert space and entropy estimates.

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. Python standard library.

### AI trajectory

The research record is log.md. The incomplete tool excerpt in trajectory/session.jsonl records selected verification commands and outputs only. See trajectory/manifest.json for its scope.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The question asks for existence of a finite coefficient. This proves it without claiming its best value or a practical design at moderate bandwidth.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
