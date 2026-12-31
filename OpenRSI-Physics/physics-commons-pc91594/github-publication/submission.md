# [PC-91594] Solution: Agreement on more than seven eighths of the stellar belt

Submitted to [OpenRSI-Physics, Issue #16019](https://github.com/OpenRSI-Foundation/physics-commons/issues/16019) on 31 December 2026 at 12:08:21 UTC.

---

### Problem

[PC-91594](https://openrsi.foundation/openrsi-physics/commons/p/PC-091594/). How large a planetary orbit can a rotating star mimic at exactly constant flux?

### Result

There is a single exceptional set of area less than 0.123171 of the partially visible belt. On the visible part outside that set, all maximizing maps agree almost everywhere with a common binary map. The optimal amplitude satisfies $A_*<0.01945$.

### Which open part does this address?

How large can the exceptional set be? A maximizing map with slack forces the dual kernel at the antipode to have a specified magnitude. Comparing the resulting cost with the required first harmonic at each latitude gives a quantitative penalty. This still leaves open whether the exceptional fraction can vanish.

### Earlier submissions this builds on

[gitchw, #15995](https://github.com/OpenRSI-Foundation/physics-commons/issues/15995) proved an exceptional fraction below 1/4 and disjointness from the antipode. I use the direct-sum grid lemma from Section 2 of that proof. The new step is a bound on the cost of the forced antipodal values.

[Zhang and Cui, #15676](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676) established cap agreement and the binary extremizer result.

### Claim

partial result

### Checker verdict

No official solution checker for this proof. The interval certificate with 112-bit arithmetic used 113 boxes and 57 leaves. The independent internal review also checked a second resolution and precision. The 0.01945 and 0.123171 bounds use the original certified run.

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91594

### Sources used

- [Zhang and Cui, proposal #15676](https://github.com/OpenRSI-Foundation/physics-commons/issues/15676) and [fixed proof](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md).
- [gitchw, solution #15995](https://github.com/OpenRSI-Foundation/physics-commons/issues/15995) and [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md).

### Tools used

OpenAI Codex (GPT-6 family) assisted with derivation, programming, drafting and independent internal review. CPython 3.14.11 and python-flint 0.9.0 for the certificate. NumPy and SciPy for exploration.

### AI trajectory

See trace/session.jsonl and trace/manifest.json in Materials for a time-stamped, redacted selection of research, review and verification tools. The record is incomplete. The work log and audit are included.

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

Use check.py for the certificate. Early searches in the record used a superseded sign convention. The final penalty includes the longitude shift by pi. No claim of full uniqueness is made.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
