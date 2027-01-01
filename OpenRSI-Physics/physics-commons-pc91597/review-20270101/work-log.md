# PC-91597 · Supplement work record and limits

1 January 2027 UTC. This is a summary of a targeted internal review with OpenAI Codex (GPT-6 family). The original answer and its earlier verification record remain at [the fixed #16046 revision](https://github.com/gawakkyu0603-bit/physics/tree/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91597).

## Scope and sources

The recorded review of [#16046](https://github.com/OpenRSI-Foundation/physics-commons/issues/16046) raised two concrete issues. It left analytic limits imported from [#15974](https://github.com/OpenRSI-Foundation/physics-commons/issues/15974) conditional, and the old program labeled a downward distance as the minimum phase without its direction. I checked both issue texts and retrieved the full fixed source files through GitHub. These materials were read directly rather than inferred from any checker verdict.

- Zhang and Cui, [physical model and geometry](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/proof.md) and [spectral inverse](https://github.com/DelicateNorman/zonal-wind-line-moments/blob/b1b98d8a3ba9beabb7c04da89ae4e32363193e31/spectral.md), Git blobs `c2f1e9d6b7fe65c1c7b3ce9d48acf60f303fb6d2` and `2c1efd562ec657b25d85b29ad1dfff69cfb5bb75`.
- 曹皓玮 (gitchw), [proof of nonconvergence](https://github.com/gitchw/physics-commons-contributions/blob/451c3867b2ec761375307c9c4d6ebcc3fd0ca12d/pc91597/proof.md), Git blob `07facd7b0951626430e85c52d945e650bca18509`.
- Yohtaro Soga, [phase paper](https://github.com/gawakkyu0603-bit/physics/blob/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91597/proof.md) and [certificate](https://github.com/gawakkyu0603-bit/physics/blob/84b468afb6fde03ce7491d4ca4c6f5fb2a2be17d/OpenRSI-Physics/physics-commons-pc91597/certificate.md), Git blobs `76c8813387a49438d626141586947110177ded18` and `996fe25611f1120039244d8c4be71df0adecd8aa`. I matched these against the working copies. I also matched the original program and output to Git blobs `dd91dc8c2aa0c70a8688feecb7d22b118b4367a0` and `5b02c49044ec88ce8b9e2847e8843e192eaac4b4`.

## What was checked

1. I returned to the paired raw kernels and spectral normalization, including the sign of the second jet. A difference of nonnegative Fejér kernels isolates the real inner amplitude even if the unmodulated data have a nonzero weak limit.
2. For outer recovery, a bound on the inverse alone need not exclude concentration near a belt endpoint. I used the fourth difference of a cubic to get a finite-band operator with convergent diagonals. Commuting shifts modulo compact operators then extracts a factor $1-X^2$ in physical space. Equation (F) in [the supplement](supplement.md) supplies the resulting uniform endpoint control on each fixed finite set of modes.
3. I checked that the exact nonlinear correction has determinant $-D_0(z_0)^2g_P$ at its positive limiting root. Taking the maximizing problem at a slightly smaller multiplier provides a strict margin before the inverse limit. This proves the required lower bound for the optimum without using the stronger realization statement for coefficients with an outer norm deficit.
4. I preserved the existing interval arithmetic, series truncations and root bracket. The final lines of [check.py](check.py) now print both the phase with increasing log error and the downward distance. The downward representative is explicit for the multiplier. Every previously printed numerical interval was unchanged on replay. The extra interval is obtained by outward subtraction from one.
5. I wrote [check_reduction.py](check_reduction.py) to test the auxiliary inverse algebra against direct rational polynomials. It independently generates Legendre and kernel coefficients from their power series recurrences, checks the four possible offsets, the low coefficients and endpoints, and compares the squared norm of the compact remainder by direct polynomial integration and by Legendre expansion.

## Reproduction

Run these commands in the supplement directory with Python 3.9 or later. No additional package or network access is needed.

~~~text
python -I -B check.py
python -I -B check_reduction.py
~~~

I ran both on CPython 3.14.11 on Windows, and repeated both with `-O`. Their outputs matched [the interval transcript](check_output.txt) and [the exact finite checks](check_reduction_output.txt) after newline normalization. The finite checks cover 45 kernel coefficients, 32 order-four expansions, 64 endpoint values, 128 low coefficients and 29 defect norms. They also compare ten sampled powers of two for the normalized defect.

## Limits

The limit theorem is an analytic argument subject to mathematical review. The finite calculations neither establish compactness nor implement a formal proof. The physical assumptions are those of Zhang and Cui. The derivation uses classical annulus uniformization, reflection, harmonic measure and standard Hilbert space and Fourier analysis. The phase extremum itself still uses §§4–5 of the fixed phase paper. The interval enclosures use the formulas and remainder bounds in its certificate. The proofs take limits for fixed finite Laurent support and give no error rate uniform over growing degrees. No new literature priority or assessment outcome is claimed.
