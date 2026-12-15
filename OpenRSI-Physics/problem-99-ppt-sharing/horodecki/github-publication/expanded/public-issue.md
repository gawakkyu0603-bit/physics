# [Problem 99] Solution: Exact receiver thresholds for the two-qutrit Horodecki family

### Problem

Frontier Problem 99 Can two PPT channels compose to a non-antidegradable channel? (https://openrsi.foundation/openrsi-physics/#task-frontier-ppt2-antidegradable)

### Which open part does this address?

Single-channel sharing and a restricted exclusion for compositions containing a PPT member of this family.

### Earlier submissions this builds on

[Jiang #1028](https://github.com/OpenRSI-Foundation/physics-commons/issues/1028) discusses bound entanglement at alpha = 4 and [#462](https://github.com/OpenRSI-Foundation/physics-commons/issues/462) studies product kernels. Here the rank-seven endpoint has no product vector in its kernel, and I determine the exact interval for every receiver count by exploiting a rank-one marginal block.

### Result

For m >= 1 write m-1 = 3q+r with r = 0,1,2. The Horodecki state J_alpha has an m-receiver extension exactly when min(alpha,5-alpha) >= (2/3) R, where R is respectively 3q/(q+1), 1+q/(q+1)+q/(q+2), or 3(q+1)/(q+2). At alpha = 4 the limit is four, the deficit for five is 2/63, and the upper endpoint for five is 34/9.

### Claim

partial result

### Checker verdict

```json
{"valid": true, "level": "A", "milestone": "L0", "score": 0, "message": "two trace-preserving PPT channels (embedded records)", "records_version": "6c36c101624f"}
```

### Materials

https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/problem-99-ppt-sharing/horodecki

### AI trajectory

log.md in the linked materials is a dated work summary. A full session export is not included.

### Sources used

- [Horodecki, Horodecki and Horodecki, Example 1, Eqs. (15)-(17)](https://arxiv.org/pdf/quant-ph/9904092v1#page=3), state and input formula.
- [Terhal, Doherty and Schwab, Table II](https://arxiv.org/pdf/quant-ph/0210053v2#page=4), numerical extension columns. [Ranade, Theorem 1](https://arxiv.org/pdf/0906.5255v1#page=7), two receivers.
- [Christandl, Müller-Hermes and Wolf, Corollary III.1](https://arxiv.org/pdf/1807.01266v2#page=8), stronger result for two PPT maps on M3. [Official task and checker](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ppt2-antidegradable/tree/a9152594ba724417e5c7598fbabfbe3b43401b8a/task).
- Comparison only, [Leditzky's explicit two-receiver example](https://felixleditzky.info/ppt_entangled_two_extendible/) coincides at alpha = 7/2 and m = 2.
- Later context, [Jiang #1028](https://github.com/OpenRSI-Foundation/physics-commons/issues/1028), [Soga #462](https://github.com/OpenRSI-Foundation/physics-commons/issues/462), [Titov #508](https://github.com/OpenRSI-Foundation/physics-commons/issues/508) and [#509](https://github.com/OpenRSI-Foundation/physics-commons/issues/509), [Chen #852](https://github.com/OpenRSI-Foundation/physics-commons/issues/852) and [#1017](https://github.com/OpenRSI-Foundation/physics-commons/issues/1017). The author supplied a December implementation note and initial code for m = 4,5.

### Tools used

OpenAI Codex (GPT-6), including independent AI reviews, Python standard library with exact rational arithmetic, pdfLaTeX. The official Python checker ran locally on the separate feasibility control.

### AI models and settings

_No response_

### Harness

_No response_

### Approximate AI working time

_No response_

### Tokens or cost

_No response_

### Contributors

Yohtaro Soga | Independent researcher | | gawakkyu0603-bit | solver

### Notes

The L0 control uses the 1999 formula for both inputs (3 J_4). This verdict checks only the two input channels and scores zero. The December note and Commons context postdate the 2026-11-27 cutoff. I request written review of the analytical theorem and no benchmark credit for post-cutoff material. The unrestricted two-channel problem remains open here.

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
