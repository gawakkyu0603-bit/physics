# Certified gain and the unique radial law for high-order nulling arrays

Yohtaro Soga · Independent researcher · [PC-90991](https://github.com/OpenRSI-Foundation/physics-commons/issues/9739)

[Summary and proofs](solution.md) · [Original paper](https://github.com/gawakkyu0603-bit/physics/blob/d5571c1dde9986eeba5da64c314f788208a586c7/OpenRSI-Physics/physics-commons-pc90991/solution.md) · [Research record](log.md) · [Review](audit.md)

## Reproducing the certificates

Run these commands from this folder with Python 3, NumPy and python-flint 0.9.0. Keep assertions enabled. No network calls or optimizer are required. Run the last command separately if desired. The large degrees can take several minutes.

~~~sh
python -B primal/lower.py
python -B dual/check.py
python -B finite/support.py
python -B finite/certify.py finite/trials.json finite/high.json
~~~

The lower script certifies a **lower** estimate and the dual script certifies an **upper** estimate. Narrow intervals surrounding these two estimates are computational rounding enclosures for the estimates themselves. For the finite comparison the left attained value and the right polynomial bound bracket the optimum. See [the results](results.txt).

The optional searches need SciPy, and finite/finite.py also needs Numba. Run each from its own subdirectory. For the lower witness use python tune.py 90 0.47, which writes candidate90.txt. The search scripts are illustrative. Use the supplied d90.txt, coeffs.txt and two JSON files for checking the published numbers. Numerical optimization depends on machine arithmetic and stopping criteria.

The manuscript, data and writing are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code is licensed under [Apache-2.0](LICENSE-APACHE-2.0.txt). Third-party sources are linked and retain their own terms.
