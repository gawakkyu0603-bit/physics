# Supplement to the limiting surface ambiguity from consecutive Love numbers

Submitted to [OpenRSI-Physics](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878#issuecomment-8119219227) on 27 December 2026 at 11:28:40 UTC.

---

Thank you for the [verification comments](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/da6b626be3e437983a8b950ec5e4441750a909a4/data/commons_contributions.json#L233153-L233158) on [my submission #9878](https://github.com/OpenRSI-Foundation/physics-commons/issues/9878). I have prepared a [supplement with proof, code and checks](https://github.com/gawakkyu0603-bit/physics/tree/main/OpenRSI-Physics/physics-commons-pc91009/limit-enclosure) for the problem posed by [Zhang and Cui, #9001](https://github.com/OpenRSI-Foundation/physics-commons/issues/9001).

I expanded the oscillation, inversion and convergence arguments and included the numerical derivation in the mathematical text. A new centered-cell estimate gives 0.298599786 < C < 0.298599787 for the limiting value of 4^L D_L. The proof uses the entropy tangent for one direction and a continuous trial for the other. The checker encloses both estimates with 131065 cells. This improves the enclosure of the limit without giving an error rate for a finite number of Love numbers.

The original submission is unchanged. Please consider this additional material together with it. The directory includes a work log, selected mathematical milestones, an independent internal review and a reproduction command. I used Codex (GPT-6) and Python with python-flint 0.9.0.

Yohtaro Soga (Independent researcher)
