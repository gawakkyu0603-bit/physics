# PC-91594 · Work record and scope

1 January 2027 UTC. Targeted internal review and refinement of [#16019](https://github.com/OpenRSI-Foundation/physics-commons/issues/16019) with OpenAI Codex (GPT-6 family).

I checked the geometry against [Zhang and Cui](https://github.com/DelicateNorman/constant-flux-false-orbit/blob/6eb88a9b6b1d4d89f0e4d6385232bdaa543c460a/proof.md) and identified the [fixed earlier result of 曹皓玮](https://github.com/gitchw/physics-commons-contributions/blob/d08661c10cdf29fbd98394c285eafb868174854a/pc91594/proof.md) used in the original proof. The phase-grid argument remains an input. The original [proof and program](https://github.com/gawakkyu0603-bit/physics/tree/fa96393a0711037f4acde962b092f310f885b2b9/OpenRSI-Physics/physics-commons-pc91594) matched Git blobs a3babf4295fc742bae7778d4ce577d7cfaf97cf5 and cbaf689967e9452c8fb502247e52d09e41698746. The original 112-bit computation reproduced its recorded output.

[The supplement](supplement.md) details the real quotient-space duality and the integrable endpoint terms in the second derivative estimate. The original penalty permitted latitude-dependent tests. I used exploratory floating-point sums to select a new threshold and test candidates. The rigorous check uses a latitude trapezoid for the shortfall and a second convexity argument on each parameter box. Its validity requires only that the chosen tests be admissible.

Run [the modified program](check_supplement.py) with Python 3.10 or later and python-flint 0.9.0.

~~~text
python -I -B check_supplement.py
~~~

I used CPython 3.14.11 on Windows with the existing python-flint 0.9.0 library directory supplied to runpy. The [112-bit output](check_supplement_output.txt) records 163 boxes, 82 leaves and depth 15. I repeated the computation at 150 bits, with the same counts and strict inequalities. In that run I also compared the sorted-prefix shortfall calculation with direct integer positive-part sums for all 78 weights at the six scaled arguments corresponding to $0,\eta,2\eta,9\eta,1/2,1$. All 468 comparisons agreed.

This bounds a common exceptional set. The argument gives no positive lower bound on its area and leaves full uniqueness open. The two precision runs share the mathematical method. No literature priority or assessment outcome is claimed.
