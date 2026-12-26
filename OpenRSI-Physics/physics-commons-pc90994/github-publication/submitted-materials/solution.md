# A one-sided exclusion for half-turn symmetric capillary cascades

**Yohtaro Soga** (Independent researcher)

## Result

This is a partial result for [Physics Commons PC-90994 (PC-090994)](https://github.com/OpenRSI-Foundation/physics-commons/issues/8933), proposed by Xinglang Zhang and Zhiqing Cui. Use the normalization and angular equation in the question. Write $m=\min F$ and $e=|\langle F(\phi)e^{-2i\phi}\rangle|$.

**Theorem.** Every nonconstant stationary half-turn symmetric profile of mean one in the question satisfies

$$
 1 < \frac{519}{239}(1-m+2e)+\frac{53}{20}e .
 \tag{1}
$$

Consequently

* $\min F<0.891$.
* If the second harmonic vanishes, $\min F<0.54$. This includes every profile also invariant under a quarter-turn.

There is no restriction on the peak height, reflection parity or flux. In fact the proof works for continuous profiles. The conclusion is necessary only. Existence with a deeper trough and positive flux remains open here.

The [pinned research note](https://github.com/DelicateNorman/capillary-lobe/blob/b89daa1432619808dc60649cb269888f5d6256ec/proof.md) of Zhang and Cui gives a two-sided exclusion for $\|F-1\|_\infty\le 0.04$ in Section 14. We use their geometry, strong form and Fourier polarization from Sections 2, 4 and 6. The one-sided improvement comes from testing with a modified second harmonic and writing the cubic term as three weighted squared differences. The one weight with the wrong sign can be handled by an angular density bound and the mass above the minimum. The estimates in this proof have their own [interval check](check.py) and [recorded output](check-output.txt).

## 1. Geometry and polarization

Use the angles $A,B,C=A+B$ of the question and $x=t^4$, $0<t\le T=2^{-1/6}$. Put $v=1-t^6$, $r=v^{1/3}$, $y=r^2$, $a=t^{23}$, $b=v^{23/6}$. The stable formulas for $\cos C$ and $d\mu=W\,dt$ are

$$
 g=\frac{1+v/(1+r+y)-t^2}{2y},\qquad c=t^2g=\cos C,\qquad
 W=\frac{r^{-9/2}}{\sin C}
 \left(\frac{t^2-t^4}{y}+(1+r)g-\frac{r(1-c^2)}{1+y+t^4c}\right)^2.
$$

In particular $W$ is bounded. Let $Q$ be the angular output paired with the test in the question. Translating each of the three tests to zero and averaging the orientations gives

$$
 Q(f)=\int W\,\mathbb E_\pm\left\{
 f[A]f[-B]+a f[-A]f[-C]+b f[B]f[C]
 -f[0](b f[A]+a f[B]+f[C])\right\}dt .
 \tag{2}
$$

Here $f[D]=f(\phi+D)$. All integrations in $t$ use $[0,T]$. A continuous weak zero can be paired with any continuous test by uniform approximation.

Use $\pi$-periodic Fourier indices, so index $j$ denotes $e^{2ij\phi}$. Define real symmetric coefficients $L_{j,k}$ by

$$
 Q(f)_n=\tfrac12\sum_{j+k=n} L_{j,k} f_j f_k .
$$

These are obtained from (2) by taking both orders of the input modes and replacing each exponential by its real part under orientation averaging. Thus $L_{j,k}=L_{-j,-k}$. Write

$$
 \lambda_n=-L_{0,n},\quad
 s=-\frac{L_{1,1}}{2L_{1,-2}},\quad
 U_n=L_{1,n}+L_{1,-n-1}+sL_{n,-n-1}\quad(n\ge2),\quad U_1=0.
$$

Our sign convention makes $\lambda_n$ positive on the nonzero modes. The quantitative estimates needed below are

$$
 \lambda_1>0.0043,\quad 4<s<5,\qquad
 \lambda_n>0.239,\quad |U_n|+|U_{n-1}|<2(2.65)\lambda_n\quad(n\ge2),
 \tag{3}
$$

and, for $0<t\le T$,

$$
 -A'>0,\qquad B'>0,\qquad
 \frac{\pi W(1-a-b)}{4|D'|}<0.14
 \quad(D=A,B).
 \tag{4}
$$

Section 4 proves these estimates by interval arithmetic, including the unbounded range of $n$.

## 2. A signed sum of squares

Write $f_0,f_1,f_2$ **in this section only** for the values at $0,A,-B$ relative to a common base angle. Let

$$
 \alpha_0=(a+b-1)/2,\qquad
 \alpha_1=(1+b-a)/2,\qquad
 \alpha_2=(1+a-b)/2 .
$$

With normalized angular measure and orientation averaging, define

$$
 D(h;z)=\int W\left\langle
 \sum_{\rm cyclic}\alpha_i h_i(z_j-z_k)^2\right\rangle dt.
$$

For real $f$ we have

$$
 -\langle f Q(f)\rangle=D(f;f).
 \tag{5}
$$

Indeed the three gain terms after multiplication by $f$ all integrate to the same triple product up to their weights. Its coefficient on the right is $-2\sum_i\alpha_i=-(1+a+b)$. By reflection and translation the averaged products $f_i f_j^2$ and $f_i^2 f_j$ agree. Their combined coefficients for the edges $12,02,01$ are $1,a,b$, precisely the loss weights in (2). Substitution of $1+\epsilon z$ in (5), using $\langle Q(f)\rangle=0$ for every $f$, gives

$$
 D(1;z)=E(z):=\sum_{n\ne0}\lambda_{|n|}|z_n|^2
$$

with Fourier subscripts again on the right.

Suppose $z$ has mean zero and $z\ge -d$ for some $d\ge0$. In $D(z+d;z)$ only $\alpha_0$ is negative. The bound $(z_1-z_2)^2\le2(z_1^2+z_2^2)$ gives

$$
 -D(z;z)\le d E(z)+2\int W|\alpha_0|
 \langle(z_0+d)(z_1^2+z_2^2)\rangle dt
 \le d E(z)+0.28\,d\|z\|_2^2.
 \tag{6}
$$

To verify the last step, fix the base angle. Push $W|\alpha_0|dt$ to the shifts $\pm A$ and $\pm B$ with weight $1/2$ on each sign. On the circle of length $\pi$ the four image intervals have disjoint interiors, since $B$ increases from zero, $A$ decreases from $\pi/2$, and $A(T)=B(T)$. The density of their sum relative to normalized angular measure is bounded by $0.14$ by (4). Integrating $z_0+d$ over the base angle yields $d$. This is the step that allows profiles of arbitrarily large maximum.

## 3. Removing the interaction with two copies of the second harmonic

Rotate so that $F_1=e\ge0$ in our Fourier indexing. Put $p=2e\cos(2\phi)$ and $z=F-1-p$. Then $z_0=z_1=z_{-1}=0$ in Fourier space. Test stationarity with $sp+z$. The terms quadratic in $p,z$ are $-2s\lambda_1 e^2-E(z)$. The cubic term with three copies of $p$ vanishes by frequency selection. The term containing two copies of $p$ is

$$
 2 e^2\Re(z_2)\,(L_{1,1}/2+sL_{1,-2})=0 .
$$

The remaining terms give the exact identity

$$
 2s\lambda_1e^2+E(z)=
 2e\sum_{n\ge2} U_n\Re(z_n\overline{z_{n+1}})-D(z;z).
 \tag{7}
$$

Each adjacent pair comes from the three choices of tested mode in the triple $(1,n,-n-1)$ and its conjugate. One may first expand trigonometric polynomials and pass to uniform Fejér approximation of $z$ keeping $p$ fixed. Equation (2) is continuous in this limit and the adjacent sums converge by Cauchy–Schwarz and boundedness of the coefficients.

By $2|z_n z_{n+1}|\le |z_n|^2+|z_{n+1}|^2$ and (3), the adjacent sum including its prefactor is at most $2.65e E(z)$. Apply (6) with $d=1-m+2e$ and $\|z\|_2^2\le E(z)/0.239$. This proves (1) whenever $e>0$ and $z\ne0$. If $z=0$, (7) forces $e=0$. When $e=0$ and $z\ne0$ the spectral inequality for $\|z\|_2^2$ is strict and $d>0$, so (1) remains strict.

Finally $e\le1-m$ because $F-m$ is nonnegative with mass $1-m$. Thus $1-m>(3\cdot519/239+53/20)^{-1}>0.109$. For $e=0$ the bound is $1-m>239/519>0.46$.

## 4. Reproducible interval estimates

Run the accompanying script with Python and python-flint 0.9.0, using assertions. The script uses 96-bit ball arithmetic throughout. The only inputs are the formulas below. It does not import the proposers' certificate or profile.

### Fourier integrands

Put $X=\exp(2iA)$, $Y=\exp(2iB)$, $Z=\exp(2iC)=XY$ and $P=(X,Y,Z)$. For amplitude vector $V$ use

$$
 J_n(V)=\Re\int\sum_{j=1}^3 V_j P_j^n\,dt.
$$

The symbol $P$ here denotes phases. Define

$$
\begin{aligned}
 d_0&=\int W(1+a+b)\,dt,\qquad
 q_0=-2\Re\int W(bX+aY+Z)\,dt,\\
 \ell/W&=(b-1-a,\ a-1-b,\ 1-a-b),\\
 R_A/W&=Y^{-1}+aZ-b+X(Y+a/Z-b),\\
 R_B/W&=X^{-1}+bZ-a+Y(X+b/Z-a),\\
 R_C/W&=aX+bY-1+Z(a/X+b/Y-1),\\
 H_A/W&=b(Z+1/Y-1-X),\\
 H_B/W&=a(Z+1/X-1-Y),\\
 H_C/W&=X+Y-1-Z .
\end{aligned}
$$

Polarizing (2) gives

$$
 \lambda_n=d_0+J_n(\ell),\qquad
 L_{1,n}+L_{1,-n-1}=q_0+J_n(R),\qquad
 L_{n,-n-1}=J_n(H).
$$

For example the first gain in $L_{n,-n-1}$ gives $Z^n(Y+X)$ under the real part. The two other gains give $aY^n(Z+1/X)$ and $bX^n(Z+1/Y)$. Subtraction of the two loss multipliers gives the three entries of $H$. At $n=1$ the latter two integrals determine $s$. For $n\ge2$, $U_n=q_0+J_n(R+sH)$.

### Finite frequencies

For $1\le n\le128$ use 32-point Gauss–Legendre integration on each of 256 equal cells. On a cell of half-width $h$ bound the analytic integrands on the disk of radius $4h$ about the midpoint by an enclosing complex square. The code checks $\Re v,\Re r>0$ and $|c|,|t^4\sqrt{1-c^2}|<1$ there. These checks and finite evaluations of all quotients ensure the analytic branches of the geometry formulas. The real part in $J_n$ is taken after integration of the holomorphic expression.

Let $D$ bound the derivatives of $2A,2B,2C$ on the square. Integrating from the real midpoint gives a bound $4hD$ on the imaginary parts of the three phases before exponentiation. For the expressions above, counting terms gives the common bound

$$
 M=32\sup|W|(1+\sup|a|+\sup|b|)\exp(4hD(128+2)).
$$

The degree-63 Taylor remainder on the cell is bounded by $M4^{-64}/(1-1/4)$. The quadrature is exact through degree 63 with positive weights, so its local error is bounded by $4h$ times this remainder. The summed error is below $10^{-32}$ for each integral. The script also encloses all rounding and propagation errors when forming (3). It gives $\lambda_1$ near $0.00431190578$ and $s$ near $4.18470113$.

### All larger frequencies

Set $c_*=2.65$. For $n\ge128$ check all five positive quantities

$$
 \lambda_n-0.239,\qquad c_*\lambda_{n+j}\pm U_n\quad(j=0,1).
$$

For each, separate the constant part and the three oscillatory terms. The amplitude vectors are $\ell$ and $c_*P^j\ell\pm(R+sH)$, with multiplication by $P^j$ componentwise. Use 2400 equal cells and integrate by parts on the middle interval $[640T/2400,2330T/2400]$. For any component $f$ with real phase $\theta=2A,2B$ or $2C$ the bound there is

$$
 \left|\int_l^r f e^{in\theta}\,dt\right|
 \le \frac{1}{128}\left(
 |f/\theta'|(l)+|f/\theta'|(r)+
 \int_l^r |(f/\theta')'|\,dt\right).
$$

Real interval Taylor coefficients through degree two enclose the derivatives over whole cells. Finite interval division checks the denominators on the middle interval. Elsewhere bound each component by its modulus times the cell width. The output records each constant part and both error terms. In each of the two conditions $c_*\lambda_{n+j}-U_n$ the constant part exceeds $0.817$ and the total error is below $0.778$. This establishes (3) for rows $n\ge129$ since both $|U_{n-1}|$ and $|U_n|$ are then strictly below $c_*\lambda_n$.

### Pushforward densities

The same cells enclose the derivatives in (4). With $S=\sin C$ the factored expressions used even at the left endpoint are

$$
 \frac{B'}{t^3}=\frac{4S+t S'}{\sqrt{1-t^8 S^2}},\qquad
 -\frac{A'}{t}=\frac{2g+t g'}{S}+t^2\frac{B'}{t^3}.
$$

On cells below $t=0.45$ use $1-a-b\le (23/6)t^6$ by convexity. On all other cells use the numerator directly. These checks prove (4) without interval division by a factor vanishing at zero.

## Scope

The isotropic solution is consistent with the test, for which both sides of (7) vanish. A solution with no upper bound on its peak but with a sufficiently high floor is ruled out. For deeper troughs the estimates allow contributions of either sign. Neither flux positivity nor the numerical observation of a factorized spectrum in [Kochurin and Korotkevich](https://arxiv.org/abs/2610.40090v1) decides the remaining question.
