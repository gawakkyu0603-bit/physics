# Exact optimal geometry at finite lengths, including the benchmark

This is a separate computer-assisted partial result for [PC-91571, issue 15733](https://github.com/OpenRSI-Foundation/physics-commons/issues/15733). It uses only the spectral representation in [the proposers' fixed proof, Section 2](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/proof.md) and [the Dirichlet thermal model](https://github.com/DelicateNorman/diffusive-arch-actuation/blob/fc35617b1c6598834aa960b95734f4aad4e425a4/thermal.md). It does not use the asymptotic conclusions in the accompanying note.

**Theorem.** For every thermal length in either closed interval below, the optimal mask among all balanced $0\le m\le1$ is unique up to reflection and null sets. It consists of $[0,a]\cup[1-c,1]$ with $0<a<c<1/2$.

| Thermal length | Shorter width $a$ | Longer width $c$ | Minimum drive |
|---|---|---|---|
| $[0.19997,0.20003]$ | $(0.1327,0.1338)$ | $(0.3205,0.3210)$ | $(105,107)$ |
| $[0.99999,1.00001]$ | $(0.01973,0.01976)$ | $(0.03823,0.03824)$ | $(481000,483000)$ |

The intervals include the example $\ell=1$ in the proposal, where the symmetric two-strip trial has drive above 643000. The theorem compares the optimum with all measurable masks. The two length intervals do not cover the whole finite range.

## 1. A global comparison test

Let $k=2\pi$. For $j=3,4,\ldots$ use parity $p=(-1)^j$, frequency $\nu=j\pi$ for even $j$ and the unique root of $\nu+2\arctan(2/\nu)=j\pi$ in $((j-1)\pi,j\pi)$ for odd $j$. Put
$$
 L_p(t)=\frac{e^{-t/\ell}+p e^{(t-1)/\ell}}{1+p e^{-1/\ell}},\qquad
 f(t)=L_1(t)-\cos(kt),
$$
$$
 G_j(t)=\frac{\nu}{(\nu^2-k^2)(1+\ell^2\nu^2)}
 \left(\cos(\nu t)+\frac{p-1}{\nu}\sin(\nu t)-L_p(t)\right).
$$
Balance is $\int fm=0$. The squared inverse drive is $\|Y\|^2$ for $Y=\int Gm$ in the real Hilbert space of square-summable coordinates. Indeed the homogeneous correction $L_p$ enforces the thermal endpoint data when applying the self-adjoint temperature operator to the normalized modal derivative. The prefactor includes its $\sqrt 2$ normalization and the square root of the spectral weight. Reflection acts diagonally by $p$ on these coordinates. All integrals without limits are over $[0,1]$.

For a balanced candidate $m_0$ set $U=\int Gm_0$, $J=\|U\|^2>0$, and let $U_e$ be its projection onto the even coordinates. For a multiplier $\lambda$ define
$$
 h=U\cdot G-\lambda f,\qquad
 z=\left\|G-U\frac{U\cdot G}{J}\right\|.
$$
Assume that $m_0=\mathbf1_{\{h>0\}}$ almost everywhere and $h$ has only finitely many zeros. For a competitor $m$, reflect it if needed so $U\cdot Y\ge U_e\cdot Y$. This is possible because the even part is unchanged while the odd part changes sign. Set $\delta=|m-m_0|$. By balance and the sign rule,
$$
 D=1-\frac{U\cdot Y}{J}=\frac1J\int |h|\delta,\qquad
 \int f\,\mathrm{sgn}(h)\delta=0.
$$
In particular $D\ge0$ and equality implies $m=m_0$ almost everywhere. The component of $Y$ orthogonal to $U$, divided by $\sqrt J$, has norm $E$ satisfying
$$
 E\le J^{-1/2}\int z\delta,\qquad
 \frac{\|Y\|^2}{J}=(1-D)^2+E^2. \tag{1}
$$
The inequality follows by projecting $Y-U$. It remains to show $E<\sqrt{2D-D^2}$ whenever $D>0$.

### Moderate and large losses

Write $[u]_+=\max(u,0)$. The following five strict bounds suffice for this part. Use $\eta=1/25$ on the first interval and $\eta=0$ on the second.
$$
 \frac1J\int[-U_e\cdot G-\eta\lambda f]_+<0.04,
 \tag{2}
$$
$$
 \frac1J\int
 [\sqrt J z-q|h|+\mathbf1_{\{q=1/2\}}\lambda f\mathrm{sgn}(h)/5]_+
 < b_q,\qquad
 (b_{1/2},b_1,b_2,b_5)=(0.46,0.23,0.12,0.05). \tag{3}
$$
Indeed (2) implies $D<1.04$ by orientation, balance and $0\le m\le1$. Equation (3) implies $E<qD+b_q$ by (1), balance and $0\le\delta\le1$. On the successive intervals with endpoints
$$
 0.002,\quad 0.04,\quad 0.2,\quad 0.5,\quad 1.04
$$
take $q=5,2,1,1/2$ respectively. In each case $(qD+b_q)^2<2D-D^2$ at both endpoints by rational arithmetic, hence throughout by convexity of the difference.

### Small losses

Around each internal cut $t_i$ use a neighborhood on which $|h'|\ge d_i>0$ with constant sign and $z\le Z_i$. The sufficient conditions are
$$
 \sum_i Z_i^2/d_i<0.30,\qquad
 \sqrt J z\le7|h|\quad\text{off the neighborhoods}. \tag{4}
$$
Take the neighborhoods disjoint. If the mass of $\delta$ in one is $m_i$, then $\int |t-t_i|\delta(t)\,dt$ there is at least $m_i^2/4$. This follows by filling the nearest points on the whole line first since $\delta\le1$. Consequently $\sum d_i m_i^2/4\le JD$. Applying Cauchy–Schwarz to $\sum Z_i m_i$ gives
$$
 E\le 2\sqrt{0.30D}+7D < \sqrt{2D-D^2}
 \quad (0<D\le0.002).
$$
For the final strict inequality divide by $\sqrt D$ and check the right endpoint. This establishes the comparison for arbitrary competitors once the candidate, its signs and (2)–(4) have been certified.

## 2. Locating the candidate by continuity

The verification uses [finite.py](finite.py) with [python-flint](https://python-flint.readthedocs.io/) 0.9.0 and its Arb ball arithmetic at 105 bits. From this directory run

```text
python -I -B finite.py
```

Use an environment where python-flint is installed. All numerical decisions use enclosures. The printed floating approximations to the integrals and the runtime are informational. The check at each parameter interval treats $\ell$ as one ball containing the entire interval.

Let $B(t)=\int_0^t f$, $I(t)=\int_0^t G$, and $R$ denote reflection on vectors. For tentative widths $x,y$, put $U=I(x)+RI(y)$ and
$$
 w(x,y)=(U\cdot G(x)) f(y)-(U\cdot R G(y))f(x).
$$
The two equations to solve are $B(x)+B(y)=0$ and $w(x,y)=0$. When $f(y)>0$, set $\lambda=U\cdot R G(y)/f(y)$. Then $h(x)=h(1-y)=0$.

The code specifies center widths $a_0,c_0$, radius $b$ and slope $r$ in each call to certify. For each $x=a_0\pm b$, the balance function has opposite signs at $y=c_0\pm br-b/8$ and $y=c_0\pm br+b/8$, using the same center sign as for $x$. The derivative $f(x)$ in the first argument is negative and $f(y)$ in the second is positive throughout the rectangle
$$
 |x-a_0|\le b,\qquad |y-c_0|\le b(r+1/8).
$$
Thus there is a continuous increasing balance curve spanning the rectangle in the $x$ direction. Along it the two end values of $w$ have opposite signs, checked by enclosing $w$ at the centers $c_0\pm br$ and adding the variation over the respective brackets. The derivative used is
$$
 w_y=(RG(y)\cdot G(x)) f(y)+(U\cdot G(x)) f'(y)
       -(\|G(y)\|^2+U\cdot RG'(y)) f(x).
$$
An exact candidate therefore exists within the reported widths. It need not be solved for numerically. All subsequent checks allow the full rectangle of uncertainty. The derivative sign tests near the cuts use the existence of these exact zeros.

## 3. Error bounds and coverage

In each finite sum the retained indices run from $3$ through $N$ inclusive. For odd indices an iteration only proposes the root center. The code checks the defining signs at both ends of its enclosure. In the tail $j>N\ge48$, $\nu>3(j-1)$, $\ell>0.14$, $|L_p|\le1$, $|L_p'|\le1/\ell+2$ and $L_p''=L_p/\ell^2$. The derivative bound follows from $\coth s\le 1+1/s$. The elementary formula in Section 1 then gives
$$
 |G_j^{(r)}|\le3\ell^{-2}\nu^{r-3},\qquad r=0,1,2.
$$
Indeed $\nu>144$ gives $(1-k^2/\nu^2)^{-1}<1.003$ and $\sqrt{1+4/\nu^2}<1.001$. Summing the squared majorants by the integral test yields tail norm bounds
$$
 T_r=\frac{3\ell^{-2}}
 {3^{3-r}\sqrt{(5-2r)(N-1)^{5-2r}}}.
$$
The tail of $U$ is bounded by $(x+y)T_0$. Inner product errors use products of the two tail bounds by Cauchy–Schwarz. In particular the bound for the error in a squared norm is the square of the tail bound.

The integrals use exact elementary primitives, including
$$
 \int_0^t L_p=\ell(1-e^{-t/\ell})(1+p e^{(t-1)/\ell})/(1+p e^{-1/\ell}).
$$
The code evaluates this expression at the thermal-length midpoint and adds the radius times an enclosure of its derivative in $\ell$ from direct differentiation. For $L_p$ itself the analogous derivative bound is $\ell^{-3}t(1-t)$, since differentiating the boundary problem gives $2\ell^{-3}(-\partial_t^2+\ell^{-2})^{-1}L_p$ with zero boundary values. The positive Dirichlet inverse is dominated by the zero-mass inverse, which sends one to $t(1-t)/2$. Integrals at uncertain widths are evaluated at the width midpoints with errors bounded by the radii times bounds on the integrands.

The grid covers each half of the arch, in the coordinate measured from its own clamp. The right half uses $RU$ in place of $U$. A cut neighborhood runs from $0.91$ to $1.09$ times the corresponding center width. The other intervals extend to the clamp and to the center of the arch, with a finer partition near the clamp. Every cell uses its full radius, including its endpoints. The code first bounds $\|G''\|$, $|(U\cdot G)''|$, $|f''|$ and $|h''|$ from the explicit modes and $T_2$. At a cell midpoint it encloses the functions and first derivatives using $T_0,T_1$. Over the entire cell it uses the first-order Taylor formula with these uniform second-derivative bounds. In particular, for cell radius $\Delta$ the midpoint upper bound on $z$ comes from
$$
 z^2=\|G\|^2-(U\cdot G)^2/J.
$$
The added variation is at most $\Delta(\|G'(\mathrm{midpoint})\|+\Delta\sup\|G''\|)$ because orthogonal projection contracts norm.

The cut neighborhoods have negative derivative of $h$ measured away from either clamp. Outside them the code checks the required signs and (4) directly. On the first cell at each clamp it instead checks $h'>0$ and $\sqrt J\sup\|G'\|<7\inf h'$, using $G=h=0$ at the clamp. This proves the signs throughout and rules out any further zeros. For (2)–(3), cell upper bounds on the positive parts are multiplied by cell lengths and summed. The uncertain sign in the correction term of (3) costs at most $|\lambda f|/5$ on any cell containing a possible zero.

For reference, the computed upper bounds, rounded upward, are as follows. The first numerical column is the sum in (4), the second is (2), and the last four are (3) in increasing order of $q$.

| Center | Small losses | Orientation | $1/2$ | $1$ | $2$ | $5$ |
|---|---:|---:|---:|---:|---:|---:|
| $0.2$ | 0.250 | 0.0084 | 0.343 | 0.181 | 0.094 | 0.046 |
| $1$ | 0.296 | 0.00035 | 0.453 | 0.200 | 0.093 | 0.042 |

This verifies (2)–(4) with strict slack and completes the finite-length proof.
