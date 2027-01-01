# PC-91645 · Supplement work record and limits

1 January 2027 UTC. This is a targeted mathematical review and extension with OpenAI Codex (GPT-6 family). The recorded review of [#16395](https://github.com/OpenRSI-Foundation/physics-commons/issues/16395) asked for confirmation of the uniformity of §§1–4 at exponent $9/20$.

## Scope and sources

I checked [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/15976), [#16177](https://github.com/OpenRSI-Foundation/physics-commons/issues/16177) and #16395 through GitHub. I checked the tangent action in [Bo Chen, #8856, §1](https://github.com/bochencs/pc12481-outer-billiard-coexisting-rational-curves/blob/831b69975e86dc60e15e8da0ef5696f36ea647f6/PROOF.md), Git blob 404da4494ca50786abe9fbb8a641d49881386947. Local copies of the following materials matched the Git blob IDs at the linked revisions.

- [曹皓玮, fixed proof §§1–2](https://github.com/gitchw/physics-commons-contributions/blob/794b5ead567bbb8de063417474c24adc87ad6d8a/pc91645/proof.md), e6f504895aa2bfad504a4d25ea2c1ffbe865eac3.
- [Yohtaro Soga, fixed #16395 revision](https://github.com/gawakkyu0603-bit/physics/tree/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645), main proof 4077ffafa1f6cfba03e7af809dc437a915a45f45, lower-regularity note 3ea8a23511fb3c2d251309cc6e3b0d8da4170ece and grid program e832e334b3d9015c0ce1f88e85b8dddce227e28e.

## Review and additions

1. [The supplement](supplement.md) replaces the compressed passage to $9/20$ with explicit estimates and a sufficient radius. Exact affine covariance in the width coordinate permits finite-dimensional normalization in the full Hölder space. The edge calculation separates the two bounds on the second derivatives and the half-turn cancellation on the array.
2. The original grid inequality has enough slack to give a slope bound. Using the same corrected reference coefficient in the transverse determinant and the mixed edge product then bounds the absolute difference of the actual least-period return trace from two, uniformly relative to the stated Fourier scale.
3. A separate resonant-tail condition yields both signs without the grid. The lacunary family satisfies this condition for infinitely many prescribed odd periods on a single table. The general neighborhood theorem guarantees one sign or the other.

## Reproduction and limits

Run both commands in this folder using Python 3.9 or later. No third-party package or network is needed.

~~~text
python -I -B grid.py
python -I -B check_supplement.py
~~~

I ran the programs on CPython 3.14.11 on Windows, both normally and with optimization enabled. The [original grid program](grid.py) reproduced [the 3,801-node certificate](grid_output.txt), including the same exact maximum at node 748. The proof of the rounding, Lipschitz and tail allowances remains in [the original note](https://github.com/gawakkyu0603-bit/physics/blob/b6f529f9e854b674e72272f3a519130d3e52bf7f/OpenRSI-Physics/physics-commons-pc91645/lower.md).

The [additional exact checks](check_supplement.py) use the cited grid bound as an input. They test scalar comparisons and verify the determinant sign, the factor of $q$ in the Schur complement and the trace identity against direct transfer matrices on 42 rational examples. See [the output](check_supplement_output.txt). These matrices are algebraic tests. They do not compute a billiard orbit or formally verify the infinite-dimensional estimates. The radius is very conservative, and this work makes no claim of optimality, general $C^2$ coverage, literature priority or assessment outcome.
