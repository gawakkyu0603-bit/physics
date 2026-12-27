# Rigorous finite-order comparisons for PC-90991

The fixed-order coefficient is (1) of [the support theorem](support.md). The certified columns below enclose $n(F_n-2)$ strictly. The final two columns are rounded descriptive statistics of the **trial** probability $\mu$ used for the lower certificate. Here $c_n=\sqrt n\int(1-s)\,d\mu(s)$ and $w_{\rm rim}=\mu(\{1\})$. The variational limit in equation (2) of the earlier solution is a statement about $n\to\infty$. No finite entry on its own bounds that limit.

| $n$ | Lower | Upper | $c_n$ | $w_{\rm rim}$ |
|---:|---:|---:|---:|---:|
| 199 | 1.393743413 | 1.393743414 | 0.64356941 | 0.64365169 |
| 200 | 1.396435338 | 1.396435339 | 0.64420159 | 0.64379407 |
| 299 | 1.427251854 | 1.427251856 | 0.65278331 | 0.67358262 |
| 300 | 1.428853996 | 1.428853998 | 0.65315642 | 0.67370660 |
| 399 | 1.446593177 | 1.446593179 | 0.65808933 | 0.69501446 |
| 400 | 1.447700598 | 1.447700601 | 0.65834589 | 0.69511836 |
| 599 | 1.468671960 | 1.468671968 | 0.66413949 | 0.72487504 |
| 600 | 1.469329458 | 1.469329462 | 0.66429083 | 0.72495089 |
| 799 | 1.481254216 | 1.481254224 | 0.66758745 | 0.74549642 |
| 800 | 1.481708319 | 1.481708326 | 0.66769156 | 0.74555512 |
| 1024 | 1.490671792 | 1.490671803 | 0.67015564 | 0.76270106 |
| 1200 | 1.495720383 | 1.495720394 | 0.67154507 | 0.77341009 |
| 1600 | 1.503635182 | 1.503635215 | 0.67372751 | 0.79214807 |

Use `python certify.py trials.json high.json` with Python and python-flint 0.9.0. The data are integer lists of squared radii and masses in units of $2^{-80}$. The reported balls are for the candidate's attained scaled gain and a global upper bound, respectively. Read the first ball's lower end and the second ball's upper end. The order-1600 calculation took about 137 seconds in one local run. The independent code `python support.py` checks the small finite exclusions of the support theorem using the Python standard library only. That structural theorem is unnecessary for validating the numerical table.

## One reversed moment sequence for all harmonics

The radial variational reduction and the nonnegative flattening polynomial are from [Zhang and Cui, §§2 and 9](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/proof.tex). The proposal reports finite orders through 200. We replace the separate linear solves by a single recurrence. In a separate comparison this verifier also reproduced all 34 prior brackets from their [original data](https://github.com/DelicateNorman/high-order-nulling/blob/7eb93db690cdccfc18567b6d0f8081e5b79f5346/designs.json) using their original integer scale $10^{17}$ and precision $12n+240$.

Set $d=\lfloor n/2\rfloor$ and $M_j=\int s^j\,d\mu$. On polynomials in $x$ through degree $n-1$ define the truncated linear functional $\mathcal L(x^j)=M_{n-1-j}$. It is positive definite on squares through degree $2d-2$, since there are at least $d$ distinct positive nodes. Let $\pi_k$ be the monic degree-$k$ polynomial orthogonal for $\mathcal L$ to all lower powers, for $0\le k\le d$. In (1) the optimal monic polynomial for mode $k$ is
$$
 p_k(s)=\frac{s^k\pi_k(1/s)}{\pi_k(0)}.
$$
Indeed the equation against $s^j$, $0\le j<k$, is proportional to $\mathcal L(\pi_k x^{k-j-1})=0$. This is a polynomial identity in moments and includes a node at zero without evaluating a reciprocal there. The reverse has nonzero leading coefficient, also explicitly checked by the verifier. Otherwise this nonzero reverse would be an adjustment polynomial orthogonal to itself in a positive definite Gram matrix.

Write $I_{k,j}=\mathcal L(\pi_k x^j)$ for $k\le j\le n-1-k$. The monic three-term recurrence is
$$
 \pi_{k+1}=(x-a_k)\pi_k-b'_k\pi_{k-1},
 \quad
 a_k=\frac{I_{k,k+1}}{I_{k,k}}-\frac{I_{k-1,k}}{I_{k-1,k-1}},
 \qquad b'_k=\frac{I_{k,k}}{I_{k-1,k-1}},
$$
with absent terms zero. These coefficients enforce orthogonality at $j=k-1,k$, with lower tests automatic. Consequently
$$
 I_{k+1,j}=I_{k,j+1}-a_k I_{k,j}-b'_k I_{k-1,j}.
$$
The checker updates whole rows with polynomial shifts. The activation of the origin in the even-order terminal step is already included through $M_0$.

As in §9 of the proposal let
$$
 R=\sum_{k=0}^d b_k s^{n-2k}p_k^2,\qquad
 G=\binom{2n}{n}(1-s)\prod_{s_i<1}(s-s_i)^{e_i},
$$
with $e_i=1$ at zero and $2$ otherwise. Then $\int R\,d\mu\le F_n\le\max R\le\max(R+G)$. The first quantity uses the attained minimum, and the same polynomials are trials for every other law. The nonnegative $G$ cancels the leading coefficient and vanishes at the nodes. The code evaluates the Laurent polynomial $(R+G)((2+z+z^{-1})/4)$ by shifted Horner steps. On the unit circle a constant plus twice the sum of the absolute negative-index coefficients gives the stated upper bound, since coefficients at opposite indices agree.

## How the trial laws were obtained

The separate floating-point optimizer uses NumPy, SciPy and Numba. Its output is optional because the stored integers suffice. It starts from the Jacobi quadrature pattern of §6 of the proposal, or from interpolation of an order-799 or order-800 design for higher orders. Node angles $\theta_i$ satisfy $s_i=(1+\cos\theta_i)/2$. The weighted orthogonal basis at the lowest angular frequency $\ell=n\bmod 2$ is initialized by QR of $\sqrt{w_i}\cos((j+\ell/2)\theta_i)$. Increasing $\ell$ by two multiplies the weighted columns by $s_i$. The corresponding multiplication matrix is tridiagonal by orthogonality. Givens rotations update the basis while discarding the last column. This avoids monomial conditioning in the search. A Newton iteration varies the free masses and interior angles. The relaxed Hessian subtracts the Schur terms from minimizing over the modal adjustments. In physical nodal coordinates the differences of consecutive monic residuals of degree $n$ span the nested lower-degree spaces and are mutually orthogonal, which lets the implementation accumulate the projection matrices one column at a time.

To search for fresh witnesses, run `python search.py fresh.json 199 200 400 800` or specify higher orders with the archived trials.json present. Different hardware, stopping criteria or rounding may change the output. The displayed values use only the archived witnesses, with the certificate run after optimization.
