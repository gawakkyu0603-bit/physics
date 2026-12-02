# Reproducing the continuum and spectral calculations

The environment used Python 3.14.7, NumPy 2.4.2 and SciPy 1.17.1. The optional figure also uses Matplotlib. Run these programs in the directory containing the manuscript.

~~~sh
python check.py
python reviewer-check.py
python figure.py
~~~

## Continuous kernel

The first program computes the cutoff approximation by the even/odd sums and separately inverts the full finite quadratic form, including its constant mode, after enforcing both boundary traces in a numerical nullspace. At 10, 40 and 100 nonconstant modes, the largest discrepancies on the grid were $6.66\times10^{-16}$, $6.00\times10^{-15}$ and $2.18\times10^{-14}$. A quadrature test of the weak identity with a smooth forcing and mixed-parity test function had residual $2.00\times10^{-15}$. A separate saddle-point solve in the independent reviewer program found maximal difference $2.28\times10^{-16}$ over 25 pairs with 14 nonconstant modes. [Main output](results.txt) · [Independent output](reviewer-output.txt)

For $t=p/q$, the coefficients $\cos(\pi m t)$ have period $2q$. Summing the infinite cosine series by residue classes gives

$$
C(t)=(2q\pi)^{-3/2}\sum_{j=1}^{2q}\cos(\pi j p/q)\,
       \zeta\!\left(\frac32,\frac{j}{2q}\right).
$$

This is an independent reference for the cutoff error, and supplies the [figure](kernel-figure.png) and the [vector PDF for typesetting](kernel-figure.pdf). In double precision, the kernel has $G(1/4,3/4)=0.278982879904$ and $G(1/2,1/2)=0.857804703723$. The exact midpoint also follows by summing just the frequencies $2\bmod4$. With the ordinary exponent one, the counterpart is $\min(x,y)-xy$; the program checks this independent normalization at a pair of points.

## Secondary Green–Kubo identity

With 80 odd modes, the first program diagonalizes the finite energy form on the sum-zero hyperplane, then inserts its normalized eigenvectors into the published spectral expression. Across six exponents from 0.501 to 1.49, the largest absolute error against the finite projection result was $6.80\times10^{-12}$. Each finite-to-infinite difference stayed within the derived analytic bound. At $\beta=0.501$ convergence is slow; the 80-mode number is $0.123919873$, compared to the infinite $0.001570405$.

The independent program uses 55-decimal arithmetic and obtains the modes from the secular equation by 155 steps of bisection between adjacent poles. At 12 odd modes it reproduced the finite result to $4.8\times10^{-47}$ or better for five exponents between 0.501 and 1.499. At the physical exponent $\beta=3/4$, the infinite value is $0.412160704014317\ldots$. These checks exercise different numerical paths through the finite identity. Neither computation uses finite-chain covariance data. [Main program](check.py) · [Independent program](reviewer-check.py)
