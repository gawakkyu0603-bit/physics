# A quantitative obstruction to mixing on the 27-cycle

**Theorem.** For the continuous adjacency walk of [PC-91630](https://github.com/OpenRSI-Foundation/physics-commons/issues/15876) let $D(t)=\max_{0\le j<27}|p_j(t)-1/27|$. Then
$$
 \boxed{\quad 0.00019846 < \inf_{t\ge0}D(t) < 0.001261652 .\quad}
$$
In particular the infimum is positive. There is also a uniform bound on the sum of squared probability deviations, given in (6).

**Prior result.** The negative answer already follows from Ilia Gradina, [*Large-wave amplification on periodic discrete lattices*, linear part, theorem on saturation of $B_N$, part (4)](https://github.com/ilgrad/large-wave-effect/blob/58f536e64d5568821aa2a9456df69b342e7141ee/paper/sections/linear.tex), dated 13 October 2026. That proof explicitly rules out a flat point for $N=27$. The use there of the ring Laplacian only changes the phases by a common phase and conjugation. The present result gives a narrow interval for the probability error in the question. We reuse Gradina's [integer certificate](https://github.com/ilgrad/large-wave-effect/blob/58f536e64d5568821aa2a9456df69b342e7141ee/exact/pari/b27_psatz_cert.gp.gz). The new lower bound depends on splitting each of its 13 multipliers across pairs of monomials and verifying a larger positive block matrix. This controls the total squared correlations even away from a common zero. We also give a rational-phase witness for the upper bound. The [verification program](check.py) checks the required facts directly from the integers.

## 1. Fourier formulation

Index coordinates of $\mathbb Z^9$ by $0,\ldots,8$. Put $\mu_k=2\cos(2\pi k/27)$ and $u=(1,\mu_1,\ldots,\mu_8)$. As in Gradina's parametrization, $\mu_k=c(k)\cdot u$ for integer row vectors
$$
 c(0)=2e_0,\quad c(r)=e_r\ (1\le r\le 8),\quad c(9)=-e_0,\quad
 c(9+i)=-e_i-e_{9-i}\ (1\le i\le4),\quad c(-r)=c(r).
$$
These relations follow by adding the phases on each coset modulo nine. The coordinates of $u$ are rationally independent since $\mu_1$ has degree $\varphi(27)/2=9$ and $\mu_k$ is a monic degree-$k$ polynomial in $\mu_1$ for $k\ge1$. Indeed a primitive 27th root satisfies a quadratic over $\mathbb Q(\mu_1)$ and is nonreal. Kronecker's theorem gives density of $(e^{-itu_j})_{j=0}^8$, $t\ge0$, in the nine-torus.

For $X\in\mathbb T^9$ write $z_k=X^{c(k)}$. Diagonalizing the adjacency matrix, with $\zeta=\exp(2\pi i/27)$, gives the continuous functions
$$
 p_j(X)=\left|\frac1{27}\sum_{k=0}^{26}z_k\zeta^{jk}\right|^2,\qquad
 R_l(X)=\sum_{k=0}^{26}z_{k+l}\overline{z_k}
       =27\sum_{j=0}^{26}p_j(X)\zeta^{-jl}.
$$
All indices on the ring are read modulo 27. Thus the infimum is the minimum of $D(X)=\max_j|p_j(X)-1/27|$ on the torus. Since $z_{-k}=z_k$, $R_{-l}=R_l=\overline{R_l}$. By Parseval and $R_0=27$,
$$
 2\sum_{l=1}^{13}R_l^2=27^3\sum_j(p_j-1/27)^2
                  \le 27^3\cdot26\,D(X)^2.                       \tag{1}
$$
For the last inequality, 27 real numbers in $[-1,1]$ summing to zero have sum of squares at most 26. A maximum may be taken at a vertex of this section of the cube. At least 26 entries then equal $\pm1$, so the remaining one is an even integer and hence zero. Apply this after scaling if $D(X)>0$.

## 2. A block certificate for the probability error

Let $F=\{0\}\cup\{\pm(c(j)-c(0)):1\le j\le13\}$ and $B=F+F+F$, of respective sizes $27$ and $3139$. Use lexicographic order on $B$, and put $m=(X^b)_{b\in B}$. The following data come from Gradina. The verification below includes the residual check. For a real symmetric matrix $Q$ on $B$, real Laurent coefficients $g_l$ and $\kappa=21/4096$,
$$
 \rho=m^*Qm+\sum_{l=1}^{13}g_l(X)R_l(X)+\kappa,\qquad
 \|\rho\|_{\rm coeff,1}=613102/4096<150.                          \tag{2}
$$
Here $\|\cdot\|_{\rm coeff,1}$ is the sum of absolute Laurent coefficients, bounding the uniform norm on the torus.

The additional certificate is a real matrix $A$ of size $351\times3139$, with entries in $2^{-12}\mathbb Z$, satisfying
$$
 g_l(X)=\sum_{f\in F,\,b\in B}A_{(l,f),b}X^{f+b}
 \quad (1\le l\le13),                                              \tag{3}
$$
and, with $\tau=17/2$, $\gamma=390000$,
$$
 W=\begin{pmatrix}
        Q-\tau I & A^{\mathsf T}/256\\
        A/256 & (\gamma/256^2) I
    \end{pmatrix}\succeq0.                                        \tag{4}
$$
Section 4 describes how the program generates and certifies the entries. The freedom to redistribute each Laurent coefficient in (3) is essential to the quality of this estimate.

Indeed set $y_{l,f}=R_l X^{-f}$, so $y^*Am=\sum g_l R_l$ and $\|y\|^2=27\sum R_l^2$. Apply (4) to $(m,128y)$ and take real parts. The cross term is exactly $\operatorname{Re}(y^*Am)$. Using (2) gives
$$
 150>\operatorname{Re}\rho \ \ge\
       \tau |B|+\kappa-\frac{27\gamma}{4}\sum_{l=1}^{13}R_l^2.       \tag{5}
$$
Thus (1) gives for every point on the torus
$$
 \sum_j(p_j-1/27)^2 >
   \frac{8(\tau\cdot3139-150)}{27^4\gamma},\qquad
 D(X)^2 > \frac{8(\tau\cdot3139-150)}{27^4\cdot26\gamma}
           > (19846/10^8)^2 .                                    \tag{6}
$$
This is a uniform quantitative obstruction. In particular the lower bound holds for the minimum on the compact torus.

## 3. A witness on the torus

Use $X_j=\exp(2\pi i v_j/10^{10})$ for
$$
 \begin{split}
 v=(&-8326591257,\ 7345582579,\ 5388667410,\ 9020702384,\ 7366741638,\\
    &5956398479,\ 2242383277,\ 4230580409,\ 408724503).
 \end{split}
$$
The routine **upper** checks $D(X)<1261652/10^9$. For each $j=0,\ldots,13$ it reduces the 27 rational turns to $[-1/2,1/2)$ before multiplying by twice an approximation to $\pi$ accurate to $10^{-15}$, checked by Machin's formula and alternating series. It evaluates the exponential through degree 32 over the Gaussian rationals. The error in each term, hence also in the averaged amplitude, is at most $\eta=10^{-15}+4^{33}/33!$ by the real-variable integral remainder. Since the true amplitude has modulus at most one the squared-modulus error is at most $3\eta$. The other 13 sites follow from reflection. Density suffices to transfer this strict upper bound to the time infimum.

## 4. How to check the finite lower certificate

Use Python 3.11 or later with NumPy and SciPy. Download only [the pinned data file](https://raw.githubusercontent.com/ilgrad/large-wave-effect/58f536e64d5568821aa2a9456df69b342e7141ee/exact/pari/b27_psatz_cert.gp.gz) and run the command below with it next to [check.py](check.py). The program accepts a different data location as its first argument. It verifies SHA-256 **15d0e34e0cb90b5d5e18d494ee19b5db23cf20f23e6734aa66eb4c2b46a96598** before parsing the compressed ASCII as integer lists. See [check_output.txt](check_output.txt).

```text
python -I -B check.py
```

**Data conventions.** Let $T$ be the row action $e_0 T=e_0$, $e_jT=c(2j)$ for $1\le j\le8$. The 18 transformations are $\pm T^a$ for $0\le a<9$. For $Q$, use one integer divided by 4096 per orbit of ordered pairs in $B^2$ under simultaneous transformation and interchange. Sort orbits by their least pair. The integer lists marked 1 supply these 274636 entries. Each row marked 2 with fields $(j,e,w)$ adds $w/4096$ to the coefficient at $\pm eT^a$ in $g_l$ for each sign and each $a$, where $l$ is the representative of $\pm 2^aj$ in $[1,13]$. There are 14075 rows. The script collects all terms of (2) by exponent, including the constant. It uses the linear base-64 key of the nine signed coordinates. This is injective for digits of magnitude below 32 by reduction modulo 64 one digit at a time. Differences of two members of $B$ have coordinates of magnitude at most 18, and the multiplier exponents have magnitude at most 20 before adding a correlation term of magnitude at most 4 per coordinate.

**Finding (3).** Begin by dividing a multiplier coefficient equally among all pairs with the given sum $f+b$. In floating point put $U=A(Q-\tau I)^{-1}$, $S=AU^{\mathsf T}$. To reduce the largest eigenvalue, take steps along the negative gradient of a high trace power, proportional to $(S/\lambda_{\max}(S))^pU$, projecting by subtracting each fibre mean for fixed $l,f+b$. The 28 steps in **split** are only a search heuristic. Round $4096A$ to integers and repair each fibre sum by adjusting its first entry. The program verifies (3) by exact independent summation and bounds all integer entries. Different numerical proposals are acceptable if they pass both exact checks.

**Checking (4).** Form $W$ exactly at scale $2^{20}$. A floating Cholesky factor of $W-I/16$ gives a candidate lower triangular integer matrix $L$ after scaling by $2^{22}$ and rounding. Direct signed-integer contractions in row blocks check that
$$
 E=2^{44}(W-I/16)-LL^{\mathsf T},\qquad
 \max_i\sum_j |E_{ij}|<2^{40}.
$$
The symmetric error therefore has operator norm below $2^{40}$, which proves (4). Only overlapping columns in the lower triangle are needed. For each row block the entries strictly to its left contribute to both sets of row sums by symmetry.

**Integer range.** Scaling by 4096, the absolute coefficient budget for (2) is bounded by $3139^2\cdot2^{25}+27\cdot18\cdot14075\cdot2^{29}+21<2^{53}$. In (3) there are $27\cdot3139$ terms per multiplier and the program checks integer entry bounds before and after the repair. For $L$, the entry bound $2^{28}$ permits checking the squared row norms of $L$ divided entrywise by $1024$ with floor rounding. These coarse squared norms are below $2^{36}$, so the original squared norms are below $2^{21}(2^{36}+3490)<2^{58}$. Exact summation then checks the sharper bound $2^{57}$. Absolute partial dot products obey the same bound by Cauchy–Schwarz. The scaled target entries are below $2^{55}$ in magnitude. The error entries are checked below $2^{44}$ before row summation. Thus the signed 64-bit arithmetic in the verification stays within range. All tests use explicit exceptions and run independently of assertion settings.
