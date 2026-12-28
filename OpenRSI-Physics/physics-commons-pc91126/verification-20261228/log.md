# PC-91126 · Verification log

Work on 2026-12-28 UTC, in response to the [follow-up request](https://github.com/OpenRSI-Foundation/physics-commons/issues/10523#issuecomment-8128502346).

* I checked [the problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/9773), [the original solution](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91126/solution.md), its Section 10 integer verifier and the earlier independent audit. I consulted [Zhang and Cui's fixed proof](https://github.com/DelicateNorman/capped-stirring/blob/be4d5615ddd8a6cf4a91809c2d0ed022842a4959/proof.md), particularly Sections 3–9, through GitHub. For the energy-only background I checked [Gebhard's journal article](https://doi.org/10.1088/1361-6544/adffd9).
* The first lower bound used only the area at each time. I instead differentiated a weighted integral of the difference between the profile and the moving boundary value. Its spatial integration by parts and two completed squares yield the space-time upper bound for the terminal area.
* I explored piecewise linear coefficients of even polynomials in the scaled position, using Python, NumPy and SciPy L-BFGS-B with numerical Gauss–Legendre quadrature. I tested 22, 44 and 88 intervals with two or three coefficients. The 44-interval constant-plus-quadratic weight suggested a lower value near 0.126955. Only the rounded integers in TABLE enter the proof. Reproducing an optimizer or any floating-point result is unnecessary.
* I checked positivity at the endpoints, differentiated at fixed physical position in the scaled interval, used a polynomial upper bound for the reciprocal square, and integrated the resulting monomials exactly. I separately checked the algebra of the direct finite-interval join, including the slope slack approaching the moving interface. I wrote out recovery from a Lipschitz averaged path with both budgets and weak convergence throughout the final stages.
* I ran the lower check alone and then ran the complete [check.py](check.py) with Python 3.14.11 and assertions enabled. The upper function agrees with the accepted verifier. The [captured output](check-output.txt) gives the area cap 7658160801/5000000000 and the same join fraction as before. The width is (12963−12695)/100000 = 0.00268.

To repeat the certificate, run the following from this directory.

~~~
python -B check.py
~~~

The verifier needs only the standard library. It checks inequalities by integer and rational arithmetic. It does not verify the analytic recovery theorem in a proof assistant. The new numerical result concerns the lower bound. The upper path, the existence of the limit and the underlying recovery construction retain their earlier attribution.
